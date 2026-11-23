/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */

/*
 * ChebFD search-space streaming: the matrix is device-resident, the dense
 * blocks Y / AY live in pinned host memory and are pulled through the
 * device in column sub-blocks (matrix passes) or row chunks (dense passes),
 * double-buffered on copyStream against computeStream. See
 * cuda_vector_stream.h for the layout and cuda_kernels.h for the C API.
 *
 * When Y / AY fit in device memory (gpu_vstream_create with residency on)
 * they live on the device instead: row passes then read them in place and
 * column passes stage through device-to-device copies, with no host-link
 * traffic inside the solve. The dense m x m steps (Gram, eigensolve, rank
 * drop, Loewdin scaling, Ritz selection) run on the device in both modes;
 * the host only reads back the new rank, the eigenvalues and the residuals.
 *
 * Every entry point looks synchronous to its caller (both streams drained
 * on return) so the host-side section timers keep their meaning.
 */
#include <stdio.h>
#include <stdlib.h>

#include "cuda_dense_kernels.cuh"
#include "cuda_kernels.h"
#include "cuda_vector_stream.h"
#include "denseEigen.h"
#include "gpu_backend.h"
#include "nvtx_marker.h"

/* CUDA builds run the dense block products (Gram matrices, block update)
 * through cuBLAS; HIP keeps the hand-written kernels. */
#if defined(RUNTIME_BACKEND_IS_CUDA)
#define VS_CUBLAS 1
#include <cublas_v2.h>
#else
#define VS_CUBLAS 0
#endif

#define UPD_COLS 32
#define UPD_ROWS 8
#define RES_COLS 32
#define RES_ROWS 8
#define DEFAULT_CHUNK_BYTES ((size_t)128 << 20)
/* Device scratch per context: NSLOT input sub-blocks + U + W column
 * buffers, and (rA, rB, rO) x NSLOT row-chunk buffers. */
#define COL_BUFFERS (GPU_VSTREAM_NSLOT + 2)
#define ROW_BUFFERS (3 * GPU_VSTREAM_NSLOT)

/* ------------------------------------------------------------------ */
/*  Prefetch of the managed matrix                                     */
/* ------------------------------------------------------------------ */

/* cudaMemPrefetchAsync returns cudaErrorInvalidValue for memory that is
 * not managed (pinned or plain cudaMalloc); the buffer then already lives
 * where its allocator put it, so only genuine errors abort. */
static void prefetchRange(const void *p, size_t bytes, int dev, gpuStream_t stream)
{
  if (p == NULL || bytes == 0) {
    return;
  }
  gpuError_t rc = gpuMemPrefetch(p, bytes, dev, stream);
  if (rc == GCXX_RUNTIME_BACKEND(ErrorInvalidValue)) {
    (void)GCXX_RUNTIME_BACKEND(GetLastError)();
    return;
  }
  GPU_CHECK_CALL(rc);
}

extern "C" void gpu_matrix_prefetch(const Matrix *m)
{
  if (m == NULL) {
    return;
  }
  NVTX_RANGE_PUSH_C("gpu.matrixPrefetch", NVTX_C_STREAM);
  int dev = 0;
  GPU_CHECK_CALL(gpuGetDevice(&dev));
/* Synchronous prefetch: issue on the default stream, then sync below. */
#ifdef SCS
  prefetchRange(m->val, (size_t)m->nElems * sizeof(V_ELE), dev, 0);
  prefetchRange(m->colInd, (size_t)m->nElems * sizeof(CG_UINT), dev, 0);
  prefetchRange(m->chunkPtr, ((size_t)m->nChunks + 1) * sizeof(CG_UINT), dev, 0);
  prefetchRange(m->chunkLens, (size_t)m->nChunks * sizeof(CG_UINT), dev, 0);
#elif defined(CRS)
  prefetchRange(m->val, (size_t)m->nnz * sizeof(V_ELE), dev, 0);
  prefetchRange(m->colInd, (size_t)m->nnz * sizeof(CG_UINT), dev, 0);
  prefetchRange(m->rowPtr, ((size_t)m->nr + 1) * sizeof(CG_UINT), dev, 0);
#endif
  GPU_CHECK_CALL(gpuDeviceSynchronize());
  NVTX_RANGE_POP();
}

/* ------------------------------------------------------------------ */
/*  Kernels                                                           */
/* ------------------------------------------------------------------ */

/* w = a*x + b*y + c*z over n contiguous elements. */
__global__ void kernel_vs_axpby3(size_t n,
    V_ELE a,
    const V_ELE *x,
    V_ELE b,
    const V_ELE *y,
    V_ELE c,
    const V_ELE *z,
    V_ELE *w)
{
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) {
    w[i] = a * x[i] + b * y[i] + c * z[i];
  }
}

#if !VS_CUBLAS
/* Out[r, jo] = sum_i In[r, i] * B[i, jo]  (In: rows x m, ld ldIn; B: m x
 * mOut row-major; Out: rows x mOut, ld mOut). Threads run over output
 * columns so B reads coalesce and each In element is a warp broadcast. */
__global__ void kernel_vs_block_update(CG_UINT rows,
    int m,
    const V_ELE *In,
    CG_UINT ldIn,
    const V_ELE *B,
    int mOut,
    V_ELE *Out)
{
  CG_UINT r = (CG_UINT)blockIdx.x * blockDim.y + threadIdx.y;
  int jo    = blockIdx.y * blockDim.x + threadIdx.x;
  if (r >= rows || jo >= mOut)
    return;
  const V_ELE *in = In + (size_t)r * ldIn;
  V_ELE acc       = VCONST(0, 0);
  for (int i = 0; i < m; i++) {
    acc += in[i] * B[(size_t)i * (size_t)mOut + (size_t)jo];
  }
  Out[(size_t)r * (size_t)mOut + (size_t)jo] = acc;
}
#endif

/* Squared Ritz residual partials over one row chunk: for each selected
 * pair k = sel[t], v_r = sum_j (AY[r,j] - eval_k Y[r,j]) evec[j,k];
 * partial[block][t] = sum over the block's rows of |v_r|^2. */
__global__ void kernel_vs_ritz_chunk(CG_UINT rows,
    int m,
    const V_ELE *Y,
    const V_ELE *AY,
    const V_ELE *evec,
    const double *eval,
    const int *sel,
    int nsel,
    V_ELE *partial)
{
  __shared__ V_ELE sv[RES_ROWS][RES_COLS];
  CG_UINT r = (CG_UINT)blockIdx.x * RES_ROWS + threadIdx.y;
  int t     = blockIdx.y * RES_COLS + threadIdx.x;
  V_ELE v   = VCONST(0, 0);
  if (r < rows && t < nsel) {
    int k       = sel[t];
    double lam  = eval[k];
    size_t base = (size_t)r * (size_t)m;
    for (int j = 0; j < m; j++) {
      V_ELE e = evec[(size_t)j * (size_t)m + (size_t)k];
      v += (AY[base + j] - VCONST(lam, 0) * Y[base + j]) * e;
    }
  }
  sv[threadIdx.y][threadIdx.x] = VCONJ(v) * v;
  __syncthreads();
  if (threadIdx.y == 0 && t < nsel) {
    V_ELE s = VCONST(0, 0);
    for (int y = 0; y < RES_ROWS; y++) {
      s += sv[y][threadIdx.x];
    }
    partial[(size_t)blockIdx.x * (size_t)nsel + (size_t)t] = s;
  }
}

/* res2[t] += sum_block partial[block][t]. One block per selected pair;
 * the threads stride over the row blocks and a fixed-shape shared
 * reduction folds them, so the order is deterministic. */
__global__ void kernel_vs_ritz_accum(
    int nsel, CG_UINT nBlocks, const V_ELE *partial, double *res2)
{
  __shared__ double sh[LIN_THREADS];
  int t    = blockIdx.x;
  double s = 0.0;
  for (CG_UINT b = threadIdx.x; b < nBlocks; b += blockDim.x) {
    s += VREAL(partial[(size_t)b * (size_t)nsel + (size_t)t]);
  }
  sh[threadIdx.x] = s;
  __syncthreads();
  for (int w = LIN_THREADS / 2; w > 0; w >>= 1) {
    if (threadIdx.x < w) {
      sh[threadIdx.x] += sh[threadIdx.x + w];
    }
    __syncthreads();
  }
  if (threadIdx.x == 0) {
    res2[t] += sh[0];
  }
}

/* *cnt = length of the leading run of eval[j] < thresh (eval ascending):
 * the directions the rank-revealing Cholesky-QR drops. */
__global__ void kernel_vs_count_dropped(int m, const double *eval, double thresh, int *cnt)
{
  int j = 0;
  while (j < m && eval[j] < thresh) {
    j++;
  }
  *cnt = j;
}

/* Loewdin update matrix B (m x mOut row-major) from the conjugated-rows
 * eigenvectors V (V[k*m + i] = conj(v_k[i])):
 *   B[i, c] = v_{j0+c}[i] / sqrt(eval[j0+c]). */
__global__ void kernel_vs_loewdin(
    int m, int j0, int mOut, const V_ELE *V, const double *eval, V_ELE *B)
{
  int c = blockIdx.x * blockDim.x + threadIdx.x;
  int i = blockIdx.y * blockDim.y + threadIdx.y;
  if (c < mOut && i < m) {
    double inv = rsqrt(eval[j0 + c]);
    B[(size_t)i * mOut + c] = VCONJ(V[(size_t)(j0 + c) * m + i]) * VCONST(inv, 0);
  }
}

/* sel[0:*cnt] = { k : lo <= eval[k] <= hi } in ascending k. m is at most a
 * few thousand, so one thread keeps the order without a scan (<<<1, 1>>>). */
__global__ void kernel_vs_select(int m, const double *eval, double lo, double hi, int *sel, int *cnt)
{
  int n = 0;
  for (int k = 0; k < m; k++) {
    if (eval[k] >= lo && eval[k] <= hi) {
      sel[n++] = k;
    }
  }
  *cnt = n;
}

#if VS_CUBLAS
/* ------------------------------------------------------------------ */
/*  cuBLAS                                                             */
/* ------------------------------------------------------------------ */
/* The blocks are row-major; cuBLAS reads a row-major r x c block with
 * leading dimension ld as its column-major transpose (c x r, ld). With
 * Ac = A^T, Bc = B^T (m x rows):
 *   G = A^H B (row-major m x m) is, read column-major, Gc = Bc Ac^H: one
 *     gemm NC per row chunk, accumulated with beta = 1. herk / herkx would
 *     form only one triangle, but for these tall-skinny shapes (m in the
 *     hundreds, rows in the 10^4..10^5) they measured slower than the full
 *     gemm (herkx up to ~7x). kernel_vs_mirror_upper then copies the
 *     row-major upper triangle over the lower one, so G is exactly
 *     Hermitian like the hand-written Gram kernels made it;
 *   Out = In B (row-major rows x mOut) is Outc = Bc Inc: gemm NN. */
#if defined(USE_COMPLEX)
#if PRECISION == 1
typedef cuComplex blasT;
#define BLAS_GEMM cublasCgemm
#define BLAS_OP_H CUBLAS_OP_C
#else
typedef cuDoubleComplex blasT;
#define BLAS_GEMM cublasZgemm
#define BLAS_OP_H CUBLAS_OP_C
#endif
#else
#if PRECISION == 1
typedef float blasT;
#define BLAS_GEMM cublasSgemm
#define BLAS_OP_H CUBLAS_OP_T
#else
typedef double blasT;
#define BLAS_GEMM cublasDgemm
#define BLAS_OP_H CUBLAS_OP_T
#endif
#endif

#define VS_BLAS(s) ((cublasHandle_t)(s)->blas)

/* G[j][i] = conj(G[i][j]) for i < j (row-major m x m). */
__global__ void kernel_vs_mirror_upper(int m, V_ELE *G)
{
  int j = blockIdx.x * blockDim.x + threadIdx.x;
  int i = blockIdx.y * blockDim.y + threadIdx.y;
  if (i < m && j < m && i < j) {
    G[(size_t)j * m + i] = VCONJ(G[(size_t)i * m + j]);
  }
}
#endif /* VS_CUBLAS */

/* ------------------------------------------------------------------ */
/*  Context                                                           */
/* ------------------------------------------------------------------ */

/* Partial-sum scratch shared by the Gram and residual passes. Sized before a
 * pipeline starts, never inside one: a reallocation would free a buffer
 * that queued kernels still read. */
static void ensurePartial(GpuVectorStream *s, size_t elems)
{
  gpuGrowBuffer((void **)&s->partial, &s->partialCap, elems, sizeof(V_ELE));
}

/* Row-chunk staging buffers (chunkRows x NS each). Allocated up front for
 * streamed contexts; a resident one allocates them only if a host block
 * that is not its attached search space reaches a row pass. */
static void ensureStaging(GpuVectorStream *s)
{
  if (s->rA[0] != NULL) {
    return;
  }
  size_t rowChunk = (size_t)s->chunkRows * (size_t)s->NS * sizeof(V_ELE);
  for (int k = 0; k < GPU_VSTREAM_NSLOT; k++) {
    GPU_CHECK_CALL(gpuMalloc((void **)&s->rA[k], rowChunk));
    GPU_CHECK_CALL(gpuMalloc((void **)&s->rB[k], rowChunk));
    GPU_CHECK_CALL(gpuMalloc((void **)&s->rO[k], rowChunk));
  }
}

extern "C" GpuVectorStream *gpu_vstream_create(
    const Matrix *A, int NS, int nb, size_t chunkBytes, int verbose, int residency)
{
  if (A == NULL || NS < 1) {
    return NULL;
  }
  GpuVectorStream *s = (GpuVectorStream *)calloc(1, sizeof(GpuVectorStream));
  if (s == NULL) {
    return NULL;
  }
  s->A       = A;
  s->nr      = A->nr;
  s->vecRows = matrixVecRows(A);
  s->NS      = NS;
  if (nb <= 0 || nb > NS) {
    nb = NS;
  }
  s->nb = nb;

  if (chunkBytes == 0) {
    chunkBytes = DEFAULT_CHUNK_BYTES;
  }
  size_t rowBytes = (size_t)NS * sizeof(V_ELE);
  CG_UINT rows    = (CG_UINT)(chunkBytes / rowBytes);
  rows            = (rows / GRAM_TILE) * GRAM_TILE;
  if (rows < GRAM_TILE) {
    rows = GRAM_TILE;
  }
  if (rows > s->vecRows) {
    rows = ((s->vecRows + GRAM_TILE - 1) / GRAM_TILE) * GRAM_TILE;
  }
  s->chunkRows = rows;

  NVTX_RANGE_PUSH_C("gpu.vstreamInit", NVTX_C_STREAM);
  GPU_CHECK_CALL(gpuStreamCreate(&s->computeStream));
  GPU_CHECK_CALL(gpuStreamCreate(&s->copyStream));

  size_t colBytes = (size_t)s->vecRows * (size_t)nb * sizeof(V_ELE);
  size_t rowChunk = (size_t)s->chunkRows * (size_t)NS * sizeof(V_ELE);
  for (int k = 0; k < GPU_VSTREAM_NSLOT; k++) {
    GPU_CHECK_CALL(gpuEventCreate(&s->computeDone[k]));
    GPU_CHECK_CALL(gpuEventCreate(&s->copyDone[k]));
    GPU_CHECK_CALL(gpuEventRecord(s->computeDone[k], s->computeStream));
    GPU_CHECK_CALL(gpuEventRecord(s->copyDone[k], s->copyStream));

    GPU_CHECK_CALL(gpuMalloc((void **)&s->X[k], colBytes));
    /* Columns beyond a partial last sub-block are never written by the
     * kernels; zeroed once so the full-width axpby stays finite. */
    GPU_CHECK_CALL(gpuMemset(s->X[k], 0, colBytes));
  }
  GPU_CHECK_CALL(gpuMalloc((void **)&s->U, colBytes));
  GPU_CHECK_CALL(gpuMalloc((void **)&s->W, colBytes));
  GPU_CHECK_CALL(gpuMemset(s->U, 0, colBytes));
  GPU_CHECK_CALL(gpuMemset(s->W, 0, colBytes));
  size_t nn = (size_t)NS * (size_t)NS;
  GPU_CHECK_CALL(gpuMalloc((void **)&s->G, nn * sizeof(V_ELE)));
  GPU_CHECK_CALL(gpuMalloc((void **)&s->B, nn * sizeof(V_ELE)));
  GPU_CHECK_CALL(gpuMalloc((void **)&s->eval, (size_t)NS * sizeof(double)));
  GPU_CHECK_CALL(gpuMalloc((void **)&s->sel, (size_t)NS * sizeof(int)));
  GPU_CHECK_CALL(gpuMalloc((void **)&s->res2, (size_t)NS * sizeof(double)));
  GPU_CHECK_CALL(gpuMalloc((void **)&s->cnt, sizeof(int)));
#if VS_CUBLAS
  {
    cublasHandle_t h;
    GPU_LIB_CHECK(cublasCreate(&h), CUBLAS_STATUS_SUCCESS, "cuBLAS");
    GPU_LIB_CHECK(cublasSetStream(h, s->computeStream), CUBLAS_STATUS_SUCCESS, "cuBLAS");
    s->blas = (void *)h;
  }
#else
  ensurePartial(s, (size_t)gramSubs(NS) * nn);
#endif
  GPU_CHECK_CALL(gpuDeviceSynchronize());

  /* Device-resident Y / AY when both fit next to the scratch above (and the
   * already-prefetched matrix) with 5 % of the device left as headroom.
   * Zeroed so the SCS padding rows start (and, as every pass is row-local,
   * stay) zero. Decided before the row-chunk staging buffers, which only a
   * streamed context needs (ensureStaging). */
  size_t blockB = (size_t)s->vecRows * (size_t)NS * sizeof(V_ELE);
  size_t freeB = 0, totalB = 0;
  GPU_CHECK_CALL(GCXX_RUNTIME_BACKEND(MemGetInfo)(&freeB, &totalB));
  if (residency && 2 * blockB + totalB / 20 <= freeB) {
    GPU_CHECK_CALL(gpuMalloc((void **)&s->Yd, blockB));
    GPU_CHECK_CALL(gpuMalloc((void **)&s->AYd, blockB));
    GPU_CHECK_CALL(gpuMemset(s->Yd, 0, blockB));
    GPU_CHECK_CALL(gpuMemset(s->AYd, 0, blockB));
    s->resident = 1;
  } else {
    ensureStaging(s);
  }

  double mib = 1.0 / (1024.0 * 1024.0);
  if (verbose) {
    printf("Search space: %s (2 x %.1f MiB)\n",
        s->resident ? "device-resident" : "streamed from pinned host memory",
        (double)blockB * mib);
    printf("Search-space streaming: %d columns/sub-block (%d sub-blocks at NS=%d), "
           "%u rows/chunk; device scratch %.1f MiB sub-blocks + %.1f MiB chunks\n",
        nb,
        (NS + nb - 1) / nb,
        NS,
        (unsigned)s->chunkRows,
        (double)(COL_BUFFERS * colBytes) * mib,
        s->resident ? 0.0 : (double)(ROW_BUFFERS * rowChunk) * mib);
  }

  /* Oversubscription is silent: the managed matrix still "fits" once the
   * scratch has taken the device, but its pages then thrash between host
   * and device and the filter runs ~6x slower per row. Warn while there
   * is still a knob to turn (a smaller cheb_nb halves the scratch). */
  size_t matrixB = 0;
#ifdef SCS
  matrixB = (size_t)A->nElems * (sizeof(V_ELE) + sizeof(CG_UINT)) +
            ((size_t)A->nChunks * 2 + 1) * sizeof(CG_UINT);
#else
  matrixB = (size_t)A->nnz * (sizeof(V_ELE) + sizeof(CG_UINT)) +
            ((size_t)A->nr + 1) * sizeof(CG_UINT);
#endif
  /* The matrix may or may not have been prefetched yet (managed), so
   * compare against the total budget rather than the free memory. */
  size_t scratchB = COL_BUFFERS * colBytes +
                    (s->resident ? 2 * blockB : ROW_BUFFERS * rowChunk);
  if (matrixB + scratchB > (size_t)(0.92 * (double)totalB)) {
    fprintf(stderr,
        "Warning: ChebFD device footprint %.1f GiB (matrix %.1f + streaming scratch "
        "%.1f) is at/over the %.1f GiB device memory; the managed matrix will "
        "thrash. Reduce cheb_nb (%d -> %d halves the scratch) or the problem size.\n",
        (double)(matrixB + scratchB) * mib / 1024.0,
        (double)matrixB * mib / 1024.0,
        (double)scratchB * mib / 1024.0,
        (double)totalB * mib / 1024.0,
        nb,
        nb > 1 ? nb / 2 : 1);
  }
  NVTX_RANGE_POP();
  return s;
}

extern "C" GpuVectorStream *gpu_vstream_init(
    const Matrix *A, int NS, int nb, size_t chunkBytes, int verbose)
{
  return gpu_vstream_create(A, NS, nb, chunkBytes, verbose, 0);
}

extern "C" int gpu_vstream_is_resident(const GpuVectorStream *s)
{
  return s->resident;
}

/* Host block -> the buffer that holds it: Yd / AYd for the attached host
 * blocks of a resident context, the pointer itself otherwise. */
static const V_ELE *resolve(const GpuVectorStream *s, const V_ELE *p)
{
  if (s->resident && p != NULL) {
    if (p == s->Yh) {
      return s->Yd;
    }
    if (p == s->AYh) {
      return s->AYd;
    }
  }
  return p;
}

static int onDevice(const GpuVectorStream *s, const V_ELE *p)
{
  return p != NULL && (p == s->Yd || p == s->AYd);
}

extern "C" void gpu_vstream_attach(GpuVectorStream *s, const V_ELE *Yh, const V_ELE *AYh, int nc)
{
  s->Yh  = Yh;
  s->AYh = AYh;
  if (s->resident) {
    NVTX_RANGE_PUSH_C("gpu.vstream.attach", NVTX_C_STREAM);
    GPU_CHECK_CALL(gpuMemcpy(s->Yd,
        Yh,
        (size_t)s->vecRows * (size_t)nc * sizeof(V_ELE),
        gpuMemcpyHostToDevice));
    NVTX_RANGE_POP();
  }
}

extern "C" void gpu_vstream_free(GpuVectorStream *s)
{
  if (s == NULL) {
    return;
  }
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  GPU_CHECK_CALL(gpuStreamSynchronize(s->copyStream));
  for (int k = 0; k < GPU_VSTREAM_NSLOT; k++) {
    GPU_CHECK_CALL(gpuFree(s->X[k]));
    GPU_CHECK_CALL(gpuFree(s->rA[k]));
    GPU_CHECK_CALL(gpuFree(s->rB[k]));
    GPU_CHECK_CALL(gpuFree(s->rO[k]));
    GPU_CHECK_CALL(gpuEventDestroy(s->computeDone[k]));
    GPU_CHECK_CALL(gpuEventDestroy(s->copyDone[k]));
  }
  GPU_CHECK_CALL(gpuFree(s->U));
  GPU_CHECK_CALL(gpuFree(s->W));
  if (s->partial != NULL) {
    GPU_CHECK_CALL(gpuFree(s->partial));
  }
  GPU_CHECK_CALL(gpuFree(s->G));
  GPU_CHECK_CALL(gpuFree(s->B));
  GPU_CHECK_CALL(gpuFree(s->eval));
  GPU_CHECK_CALL(gpuFree(s->sel));
  GPU_CHECK_CALL(gpuFree(s->res2));
  GPU_CHECK_CALL(gpuFree(s->cnt));
#if VS_CUBLAS
  GPU_LIB_CHECK(cublasDestroy(VS_BLAS(s)), CUBLAS_STATUS_SUCCESS, "cuBLAS");
#endif
  if (s->Yd != NULL) {
    GPU_CHECK_CALL(gpuFree(s->Yd));
    GPU_CHECK_CALL(gpuFree(s->AYd));
  }
  GPU_CHECK_CALL(gpuStreamDestroy(s->computeStream));
  GPU_CHECK_CALL(gpuStreamDestroy(s->copyStream));
  free(s);
}

extern "C" void gpu_vstream_stats(const GpuVectorStream *s,
    size_t *h2dBytes,
    size_t *d2hBytes,
    unsigned long long *colPasses,
    unsigned long long *rowPasses)
{
  if (h2dBytes)
    *h2dBytes = s->h2dBytes;
  if (d2hBytes)
    *d2hBytes = s->d2hBytes;
  if (colPasses)
    *colPasses = s->colPasses;
  if (rowPasses)
    *rowPasses = s->rowPasses;
}

/* ------------------------------------------------------------------ */
/*  Column sub-block pipeline                                          */
/* ------------------------------------------------------------------ */

/* Compute callback: slot k holds columns [v0, v0+w) of the block in X[k]
 * (ld = nb); the result to write back must end up in out[k]. */
typedef void (*ColBlockFn)(GpuVectorStream *s, int k, CG_UINT w, void *ctx);

/* Queue the D2H write-back of sub-block i (columns [i*nb, +w)) from its
 * slot's device buffer, once that slot's compute has finished. */
static void drainColBlock(
    GpuVectorStream *s, int i, CG_UINT ncols, V_ELE *outH, V_ELE **outBuf)
{
  const CG_UINT nb = (CG_UINT)s->nb;
  int k            = i % GPU_VSTREAM_NSLOT;
  CG_UINT v0       = (CG_UINT)i * nb;
  CG_UINT w        = MIN(nb, ncols - v0);
  size_t bytes     = (size_t)w * sizeof(V_ELE);
  GPU_CHECK_CALL(gpuStreamWaitEvent(s->copyStream, s->computeDone[k], 0));
  GPU_CHECK_CALL(gpuMemcpy2DAsync(outH + v0,
      (size_t)ncols * sizeof(V_ELE),
      outBuf[k],
      (size_t)nb * sizeof(V_ELE),
      bytes,
      (size_t)s->vecRows,
      gpuMemcpyDefault,
      s->copyStream));
  if (!onDevice(s, outH)) {
    s->d2hBytes += bytes * (size_t)s->vecRows;
  }
}

static void colBlockPipeline(GpuVectorStream *s,
    const V_ELE *inH,
    CG_UINT ncols,
    V_ELE *outH,
    V_ELE **outBuf, /* per-slot device buffer holding the result */
    ColBlockFn fn,
    void *ctx)
{
  const size_t hostPitch = (size_t)ncols * sizeof(V_ELE);
  const size_t devPitch  = (size_t)s->nb * sizeof(V_ELE);
  const CG_UINT nb       = (CG_UINT)s->nb;
  const int nBlocks      = (int)((ncols + nb - 1) / nb);

  for (int i = 0; i < nBlocks; i++) {
    int k      = i % GPU_VSTREAM_NSLOT;
    CG_UINT v0 = (CG_UINT)i * nb;
    CG_UINT w  = MIN(nb, ncols - v0);
    size_t wB  = (size_t)w * sizeof(V_ELE);

    /* Slot k is free once its previous compute finished; first drain its
     * previous result to the host, then load the next input. */
    GPU_CHECK_CALL(gpuStreamWaitEvent(s->copyStream, s->computeDone[k], 0));
    if (outH != NULL && i >= GPU_VSTREAM_NSLOT) {
      drainColBlock(s, i - GPU_VSTREAM_NSLOT, ncols, outH, outBuf);
    }
    GPU_CHECK_CALL(gpuMemcpy2DAsync(s->X[k],
        devPitch,
        inH + v0,
        hostPitch,
        wB,
        (size_t)s->vecRows,
        gpuMemcpyDefault,
        s->copyStream));
    if (!onDevice(s, inH)) {
      s->h2dBytes += wB * (size_t)s->vecRows;
    }
    GPU_CHECK_CALL(gpuEventRecord(s->copyDone[k], s->copyStream));

    GPU_CHECK_CALL(gpuStreamWaitEvent(s->computeStream, s->copyDone[k], 0));
    fn(s, k, w, ctx);
    GPU_CHECK_CALL(gpuEventRecord(s->computeDone[k], s->computeStream));
  }

  /* Drain the last NSLOT results. */
  if (outH != NULL) {
    int first = MAX(nBlocks - GPU_VSTREAM_NSLOT, 0);
    for (int i = first; i < nBlocks; i++) {
      drainColBlock(s, i, ncols, outH, outBuf);
    }
  }
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  GPU_CHECK_CALL(gpuStreamSynchronize(s->copyStream));
  s->colPasses++;
}

/* --- filter: X_sub <- p(A) X_sub over all degrees ------------------- */
typedef struct {
  V_ELE alpha, beta;
  const double *gc;
  int Np;
} FilterCtx;

/* Clenshaw form of p(A') x = sum_n gc_n T_n(A') x with A' = alpha A + beta:
 *   b_{Np+1} = b_{Np+2} = 0,
 *   b_k      = gc_k x + 2 A' b_{k+1} - b_{k+2}        (k = Np .. 1),
 *   p(A') x  = gc_0 x + A' b_1 - b_2.
 * Same Np matrix applications as the forward T_n recurrence, but every
 * step streams 3 operands in (gather b_{k+1}, b_{k+2}, x) and 1 out (b_k,
 * written over b_{k+2}: row-local) instead of the forward form's 3 in and
 * 2 out (T_n plus the read-modify-write of the accumulator). ncu shows
 * this kernel at ~64 % of DRAM peak with ~12 GB compulsory per launch, so
 * bytes are the cost: -20 % block traffic per step, and the smaller
 * per-row working set keeps more z-neighbour gathers in L2. */
static void filterSubBlock(GpuVectorStream *s, int k, CG_UINT w, void *vctx)
{
  const FilterCtx *c = (const FilterCtx *)vctx;
  gpuStream_t st     = s->computeStream;
  const Matrix *A    = s->A;
  CG_UINT ld         = (CG_UINT)s->nb;
  V_ELE *X           = s->X[k]; /* constant input x, finally overwritten by p(A') x */
  V_ELE *B1          = s->U;    /* b_{k+1} */
  V_ELE *B2          = s->W;    /* b_{k+2}, becomes b_k */
  V_ELE two = VCONST(2.0, 0), mone = VCONST(-1.0, 0), zero = VCONST(0, 0);
  int Np = c->Np;

  /* k = Np: b = gc_Np x  (no matvec; b_{Np+1} = b_{Np+2} = 0) */
  size_t n   = (size_t)s->vecRows * (size_t)ld;
  int blocks = (int)((n + LIN_THREADS - 1) / LIN_THREADS);
  kernel_vs_axpby3<<<blocks, LIN_THREADS, 0, st>>>(
      n, VCONST(c->gc[Np], 0), X, zero, X, zero, X, B1);
  GPU_CHECK_LAUNCH();
  /* k = Np-1: b = gc_k x + 2 A' b_{k+1}   (b_{k+2} = 0) */
  gpu_launch_chebfd(A,
      st,
      B1,
      two * c->alpha,
      B1,
      two * c->beta,
      NULL,
      zero,
      B2,
      zero,
      NULL,
      X,
      VCONST(c->gc[Np - 1], 0),
      w,
      ld);
  /* Now B2 = b_{Np-1}, B1 = b_Np: swap so B1 = b_{k+1}, B2 = b_{k+2}. */
  V_ELE *t = B1;
  B1       = B2;
  B2       = t;
  /* k = Np-2 .. 1: b_k = gc_k x + 2 A' b_{k+1} - b_{k+2}, written over b_{k+2}. */
  for (int kk = Np - 2; kk >= 1; kk--) {
    gpu_launch_chebfd(A,
        st,
        B1,
        two * c->alpha,
        B1,
        two * c->beta,
        B2,
        mone,
        B2,
        zero,
        NULL,
        X,
        VCONST(c->gc[kk], 0),
        w,
        ld);
    t  = B1;
    B1 = B2;
    B2 = t;
  }
  /* Result: x <- gc_0 x + A' b_1 - b_2  (y aliases r: row-local). */
  gpu_launch_chebfd(A,
      st,
      B1,
      c->alpha,
      B1,
      c->beta,
      B2,
      mone,
      X,
      zero,
      NULL,
      X,
      VCONST(c->gc[0], 0),
      w,
      ld);
}

extern "C" void gpu_vstream_filter(GpuVectorStream *s,
    V_ELE *Yh,
    int nc,
    double alpha,
    double beta,
    const double *gc,
    int Np)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.filter", NVTX_C_FILTER);
  FilterCtx c;
  c.alpha = VCONST(alpha, 0);
  c.beta  = VCONST(beta, 0);
  c.gc    = gc;
  c.Np    = Np;
  V_ELE *Y = (V_ELE *)resolve(s, Yh);
  colBlockPipeline(s, Y, (CG_UINT)nc, Y, s->X, filterSubBlock, &c);
  NVTX_RANGE_POP();
}

/* --- AY = A * Y ----------------------------------------------------- */
/* Output alternates between U and W per slot: slot k's result must survive
 * until its D2H copy has run, which happens while slot k^1 computes. */
static void spmmvSubBlock(GpuVectorStream *s, int k, CG_UINT w, void *ctx)
{
  V_ELE **out = (V_ELE **)ctx;
  gpu_launch_spmmv(s->A, s->computeStream, s->X[k], out[k], w, (CG_UINT)s->nb);
}

extern "C" void gpu_vstream_spmmv(GpuVectorStream *s, const V_ELE *Yh, V_ELE *AYh, int nc)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.spmmv", NVTX_C_MATVEC);
  const V_ELE *Y = resolve(s, Yh);
  V_ELE *AY      = (V_ELE *)resolve(s, AYh);
  if (onDevice(s, Y) && onDevice(s, AY)) {
    /* Both blocks resident at stride nc: the sub-block kernels read and
     * write them in place (same widths as the staged path, ld = nc). */
    for (int v0 = 0; v0 < nc; v0 += s->nb) {
      gpu_launch_spmmv(
          s->A, s->computeStream, Y + v0, AY + v0, (CG_UINT)MIN(s->nb, nc - v0), (CG_UINT)nc);
    }
    GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
    s->colPasses++;
  } else {
    V_ELE *out[GPU_VSTREAM_NSLOT] = { s->U, s->W };
    colBlockPipeline(s, Y, (CG_UINT)nc, AY, out, spmmvSubBlock, out);
  }
  NVTX_RANGE_POP();
}

/* ------------------------------------------------------------------ */
/*  Row-chunk pipeline                                                 */
/* ------------------------------------------------------------------ */

/* Compute callback: rows [r0, r0+rows) of A (and B if given) are at
 * cA[k] / cB[k] with leading dimension ld; results go to cO[k] with
 * leading dimension ldOut. Device-resident operands are used in place
 * (cA = A + r0*ld, cO = out + r0*ldOut); host operands are staged through
 * rA / rB / rO. */
typedef void (*RowChunkFn)(
    GpuVectorStream *s, int k, CG_UINT r0, CG_UINT rows, void *ctx);

/* Queue the D2H write-back of row chunk i from its slot's output buffer,
 * once that slot's compute has finished. */
static void drainRowChunk(GpuVectorStream *s, int i, V_ELE *outH, CG_UINT ldOut)
{
  const CG_UINT cr = s->chunkRows;
  int k            = i % GPU_VSTREAM_NSLOT;
  CG_UINT r0       = (CG_UINT)i * cr;
  CG_UINT rows     = MIN(cr, s->vecRows - r0);
  size_t bytes     = (size_t)rows * (size_t)ldOut * sizeof(V_ELE);
  GPU_CHECK_CALL(gpuStreamWaitEvent(s->copyStream, s->computeDone[k], 0));
  GPU_CHECK_CALL(gpuMemcpyAsync(
      outH + (size_t)r0 * ldOut, s->rO[k], bytes, gpuMemcpyDeviceToHost, s->copyStream));
  s->d2hBytes += bytes;
}

static void rowChunkPipeline(GpuVectorStream *s,
    const V_ELE *Ah,
    const V_ELE *Bh,
    CG_UINT ld,
    V_ELE *outH,
    CG_UINT ldOut,
    RowChunkFn fn,
    void *ctx)
{
  const CG_UINT total = s->vecRows;
  const CG_UINT cr    = s->chunkRows;
  const int nChunks   = (int)((total + cr - 1) / cr);
  const int devA      = onDevice(s, Ah);
  const int devB      = onDevice(s, Bh);
  const int devOut    = onDevice(s, outH);
  const int stageOut  = outH != NULL && !devOut;
  if (!devA || (Bh != NULL && !devB) || stageOut) {
    ensureStaging(s);
  }

  for (int i = 0; i < nChunks; i++) {
    int k        = i % GPU_VSTREAM_NSLOT;
    CG_UINT r0   = (CG_UINT)i * cr;
    CG_UINT rows = MIN(cr, total - r0);

    GPU_CHECK_CALL(gpuStreamWaitEvent(s->copyStream, s->computeDone[k], 0));
    if (stageOut && i >= GPU_VSTREAM_NSLOT) {
      drainRowChunk(s, i - GPU_VSTREAM_NSLOT, outH, ldOut);
    }
    size_t inBytes = (size_t)rows * (size_t)ld * sizeof(V_ELE);
    if (devA) {
      s->cA[k] = Ah + (size_t)r0 * ld;
    } else {
      GPU_CHECK_CALL(gpuMemcpyAsync(
          s->rA[k], Ah + (size_t)r0 * ld, inBytes, gpuMemcpyHostToDevice, s->copyStream));
      s->h2dBytes += inBytes;
      s->cA[k] = s->rA[k];
    }
    s->cB[k] = NULL;
    if (Bh != NULL) {
      if (devB) {
        s->cB[k] = Bh + (size_t)r0 * ld;
      } else {
        GPU_CHECK_CALL(gpuMemcpyAsync(
            s->rB[k], Bh + (size_t)r0 * ld, inBytes, gpuMemcpyHostToDevice, s->copyStream));
        s->h2dBytes += inBytes;
        s->cB[k] = s->rB[k];
      }
    }
    s->cO[k] = devOut ? outH + (size_t)r0 * ldOut : s->rO[k];
    GPU_CHECK_CALL(gpuEventRecord(s->copyDone[k], s->copyStream));

    GPU_CHECK_CALL(gpuStreamWaitEvent(s->computeStream, s->copyDone[k], 0));
    fn(s, k, r0, rows, ctx);
    GPU_CHECK_CALL(gpuEventRecord(s->computeDone[k], s->computeStream));
  }

  if (stageOut) {
    int first = MAX(nChunks - GPU_VSTREAM_NSLOT, 0);
    for (int i = first; i < nChunks; i++) {
      drainRowChunk(s, i, outH, ldOut);
    }
  }
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  GPU_CHECK_CALL(gpuStreamSynchronize(s->copyStream));
  s->rowPasses++;
}

/* --- Gram: G = A^T B (B == A for Y^T Y) ----------------------------- */
typedef struct {
  int m;
  int useB;
} GramCtx;

static void gramChunk(GpuVectorStream *s, int k, CG_UINT r0, CG_UINT rows, void *vctx)
{
  (void)r0;
  const GramCtx *c = (const GramCtx *)vctx;
  const V_ELE *Bp  = c->useB ? s->cB[k] : s->cA[k];
#if VS_CUBLAS
  /* Gc += Bc Ac^H over this chunk's rows (see above). */
  const V_ELE one = VCONST(1, 0);
  GPU_LIB_CHECK(BLAS_GEMM(VS_BLAS(s),
      CUBLAS_OP_N,
      BLAS_OP_H,
      c->m,
      c->m,
      (int)rows,
      (const blasT *)&one,
      (const blasT *)Bp,
      c->m,
      (const blasT *)s->cA[k],
      c->m,
      (const blasT *)&one,
      (blasT *)s->G,
      c->m),
      CUBLAS_STATUS_SUCCESS,
      "cuBLAS");
#else
  launchGram(rows,
      c->m,
      s->cA[k],
      (CG_UINT)c->m,
      Bp,
      (CG_UINT)c->m,
      s->partial,
      s->G,
      1,
      s->computeStream);
#endif
}

/* s->G = A^H B (B == A or NULL: A^H A), left on the device. */
static void gramDevice(GpuVectorStream *s, const V_ELE *Ah, const V_ELE *Bh, int m)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.gram", NVTX_C_RR);
  size_t mm = (size_t)m * (size_t)m;
#if !VS_CUBLAS
  ensurePartial(s, (size_t)gramSubs(m) * mm);
#endif
  GPU_CHECK_CALL(gpuMemsetAsync(s->G, 0, mm * sizeof(V_ELE), s->computeStream));
  GramCtx c;
  c.m    = m;
  c.useB = (Bh != NULL && Bh != Ah);
  rowChunkPipeline(s,
      resolve(s, Ah),
      c.useB ? resolve(s, Bh) : NULL,
      (CG_UINT)m,
      NULL,
      0,
      gramChunk,
      &c);
#if VS_CUBLAS
  dim3 tb(UPD_COLS, UPD_ROWS);
  dim3 grid((m + UPD_COLS - 1) / UPD_COLS, (m + UPD_ROWS - 1) / UPD_ROWS);
  kernel_vs_mirror_upper<<<grid, tb, 0, s->computeStream>>>(m, s->G);
  GPU_CHECK_LAUNCH();
#endif
  NVTX_RANGE_POP();
}

extern "C" void gpu_vstream_gram(
    GpuVectorStream *s, const V_ELE *Ah, const V_ELE *Bh, int m, V_ELE *Gh)
{
  gramDevice(s, Ah, Bh, m);
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  GPU_CHECK_CALL(gpuMemcpy(
      Gh, s->G, (size_t)m * (size_t)m * sizeof(V_ELE), gpuMemcpyDeviceToHost));
}

/* --- block update: Y (stride m) <- Y B (m x mOut), written at stride mOut */
typedef struct {
  int m, mOut;
} UpdCtx;

static void updateChunk(GpuVectorStream *s, int k, CG_UINT r0, CG_UINT rows, void *vctx)
{
  (void)r0;
  const UpdCtx *c = (const UpdCtx *)vctx;
#if VS_CUBLAS
  /* Outc (mOut x rows) = Bc (mOut x m) Inc (m x rows); see above. */
  const V_ELE one = VCONST(1, 0), zero = VCONST(0, 0);
  GPU_LIB_CHECK(BLAS_GEMM(VS_BLAS(s),
      CUBLAS_OP_N,
      CUBLAS_OP_N,
      c->mOut,
      (int)rows,
      c->m,
      (const blasT *)&one,
      (const blasT *)s->B,
      c->mOut,
      (const blasT *)s->cA[k],
      c->m,
      (const blasT *)&zero,
      (blasT *)s->cO[k],
      c->mOut),
      CUBLAS_STATUS_SUCCESS,
      "cuBLAS");
#else
  dim3 grid((rows + UPD_ROWS - 1) / UPD_ROWS, (c->mOut + UPD_COLS - 1) / UPD_COLS);
  kernel_vs_block_update<<<grid, dim3(UPD_COLS, UPD_ROWS), 0, s->computeStream>>>(
      rows, c->m, s->cA[k], (CG_UINT)c->m, s->B, c->mOut, s->cO[k]);
  GPU_CHECK_LAUNCH();
#endif
}

/* Y (stride m) <- Y s->B (B already on the device), at stride mOut. */
static void updateDevice(GpuVectorStream *s, V_ELE *Yh, int m, int mOut)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.update", NVTX_C_ORTHO);
  UpdCtx c;
  c.m    = m;
  c.mOut = mOut;
  V_ELE *Y = (V_ELE *)resolve(s, Yh);
  if (s->resident && Y == s->Yd) {
    /* In place on the device would race (a row's outputs overwrite inputs
     * other threads still read), so write into AYd -- scratch until the
     * next A*Y -- and swap the two buffers. */
    rowChunkPipeline(s, s->Yd, NULL, (CG_UINT)m, s->AYd, (CG_UINT)mOut, updateChunk, &c);
    V_ELE *t = s->Yd;
    s->Yd    = s->AYd;
    s->AYd   = t;
  } else {
    /* Streamed, in place: chunk i is fully on the device before its rows
     * are overwritten, and the write region [r0*mOut, r1*mOut) never reaches
     * the unread rows >= r1 since mOut <= m. Chunks are issued in ascending
     * row order on one copy stream, which keeps that argument valid with
     * the NSLOT-deep prefetch. */
    rowChunkPipeline(s, Y, NULL, (CG_UINT)m, Y, (CG_UINT)mOut, updateChunk, &c);
  }
  NVTX_RANGE_POP();
}

extern "C" void gpu_vstream_update(
    GpuVectorStream *s, V_ELE *Yh, int m, const V_ELE *Bh, int mOut)
{
  GPU_CHECK_CALL(gpuMemcpy(
      s->B, Bh, (size_t)m * (size_t)mOut * sizeof(V_ELE), gpuMemcpyHostToDevice));
  updateDevice(s, Yh, m, mOut);
}

/* --- Ritz residual norms for the selected pairs ---------------------- */
typedef struct {
  int m, nsel;
} ResCtx;

static void ritzChunk(GpuVectorStream *s, int k, CG_UINT r0, CG_UINT rows, void *vctx)
{
  (void)r0;
  const ResCtx *c = (const ResCtx *)vctx;
  CG_UINT nBlocks = (rows + RES_ROWS - 1) / RES_ROWS;
  dim3 grid(nBlocks, (c->nsel + RES_COLS - 1) / RES_COLS);
  kernel_vs_ritz_chunk<<<grid, dim3(RES_COLS, RES_ROWS), 0, s->computeStream>>>(
      rows, c->m, s->cA[k], s->cB[k], s->B, s->eval, s->sel, c->nsel, s->partial);
  GPU_CHECK_LAUNCH();
  kernel_vs_ritz_accum<<<c->nsel, LIN_THREADS, 0, s->computeStream>>>(
      c->nsel, nBlocks, s->partial, s->res2);
  GPU_CHECK_LAUNCH();
}

/* s->res2[t] = residual^2 of pair s->sel[t], t < nsel, from s->B (evec,
 * row-major) and s->eval, all already on the device. */
static void residualsDevice(
    GpuVectorStream *s, const V_ELE *Yh, const V_ELE *AYh, int m, int nsel)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.ritzResiduals", NVTX_C_RESID);
  /* Sized for the largest chunk so no reallocation happens mid-pipeline. */
  CG_UINT maxBlocks = (s->chunkRows + RES_ROWS - 1) / RES_ROWS;
  ensurePartial(s, (size_t)maxBlocks * (size_t)nsel);
  GPU_CHECK_CALL(gpuMemsetAsync(s->res2, 0, (size_t)nsel * sizeof(double), s->computeStream));
  ResCtx c;
  c.m    = m;
  c.nsel = nsel;
  rowChunkPipeline(
      s, resolve(s, Yh), resolve(s, AYh), (CG_UINT)m, NULL, 0, ritzChunk, &c);
  NVTX_RANGE_POP();
}

extern "C" void gpu_vstream_ritzResiduals(GpuVectorStream *s,
    const V_ELE *Yh,
    const V_ELE *AYh,
    int m,
    const double *eval,
    const V_ELE *evec,
    const int *sel,
    int nsel,
    double *res2)
{
  if (nsel < 1) {
    return;
  }
  GPU_CHECK_CALL(gpuMemcpy(
      s->B, evec, (size_t)m * (size_t)m * sizeof(V_ELE), gpuMemcpyHostToDevice));
  GPU_CHECK_CALL(
      gpuMemcpy(s->eval, eval, (size_t)m * sizeof(double), gpuMemcpyHostToDevice));
  GPU_CHECK_CALL(
      gpuMemcpy(s->sel, sel, (size_t)nsel * sizeof(int), gpuMemcpyHostToDevice));
  residualsDevice(s, Yh, AYh, m, nsel);
  GPU_CHECK_CALL(
      gpuMemcpy(res2, s->res2, (size_t)nsel * sizeof(double), gpuMemcpyDeviceToHost));
}

/* ------------------------------------------------------------------ */
/*  Device-side ChebFD steps                                           */
/* ------------------------------------------------------------------ */

/* Synchronous read of the device scalar s->cnt. */
static int readCount(GpuVectorStream *s)
{
  int n = 0;
  GPU_CHECK_CALL(gpuMemcpyAsync(&n, s->cnt, sizeof(int), gpuMemcpyDeviceToHost, s->computeStream));
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  return n;
}

extern "C" int gpu_vstream_orthoCholQR2(
    GpuVectorStream *s, V_ELE *Yh, int nc, double tol, int passes)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.cholQR2", NVTX_C_ORTHO);
  int m = nc;
  for (int pass = 0; pass < passes && m > 0; pass++) {
    gramDevice(s, Yh, NULL, m);
    gpuDenseEigenDevice(s->G, m, s->eval, s->computeStream);
    /* Ascending eigenvalues: the dependent directions sqrt(lambda) < tol
     * (lambda < tol^2, negatives included) are a leading prefix. The new
     * rank sizes every following launch, so it is read back. */
    kernel_vs_count_dropped<<<1, 1, 0, s->computeStream>>>(m, s->eval, tol * tol, s->cnt);
    GPU_CHECK_LAUNCH();
    int j0 = readCount(s);
    gpuDenseEigenCheck();
    int mNew = m - j0;
    if (mNew == 0) {
      m = 0;
      break;
    }
    dim3 tb(UPD_COLS, UPD_ROWS);
    dim3 grid((mNew + UPD_COLS - 1) / UPD_COLS, (m + UPD_ROWS - 1) / UPD_ROWS);
    kernel_vs_loewdin<<<grid, tb, 0, s->computeStream>>>(m, j0, mNew, s->G, s->eval, s->B);
    GPU_CHECK_LAUNCH();
    updateDevice(s, Yh, m, mNew);
    m = mNew;
  }
  NVTX_RANGE_POP();
  return m;
}

extern "C" void gpu_vstream_rayleighRitz(GpuVectorStream *s, const V_ELE *Yh, V_ELE *AYh, int m)
{
  gpu_vstream_spmmv(s, Yh, AYh, m);
  gramDevice(s, Yh, AYh, m);
  NVTX_RANGE_PUSH_C("gpu.vstream.ritzEigen", NVTX_C_RR);
  gpuDenseEigenDevice(s->G, m, s->eval, s->computeStream);
  launchEigRowsToEvec(m, s->G, s->B, s->computeStream); /* evec for the residuals */
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  NVTX_RANGE_POP();
}

extern "C" int gpu_vstream_ritzResults(GpuVectorStream *s,
    const V_ELE *Yh,
    const V_ELE *AYh,
    int m,
    double lo,
    double hi,
    double *eval,
    int *sel,
    double *res2)
{
  NVTX_RANGE_PUSH_C("gpu.vstream.ritzResults", NVTX_C_RESID);
  kernel_vs_select<<<1, 1, 0, s->computeStream>>>(m, s->eval, lo, hi, s->sel, s->cnt);
  GPU_CHECK_LAUNCH();
  int nsel = readCount(s);
  gpuDenseEigenCheck();
  if (nsel > 0) {
    residualsDevice(s, Yh, AYh, m, nsel);
    GPU_CHECK_CALL(gpuMemcpyAsync(
        sel, s->sel, (size_t)nsel * sizeof(int), gpuMemcpyDeviceToHost, s->computeStream));
    GPU_CHECK_CALL(gpuMemcpyAsync(res2,
        s->res2,
        (size_t)nsel * sizeof(double),
        gpuMemcpyDeviceToHost,
        s->computeStream));
  }
  GPU_CHECK_CALL(gpuMemcpyAsync(
      eval, s->eval, (size_t)m * sizeof(double), gpuMemcpyDeviceToHost, s->computeStream));
  GPU_CHECK_CALL(gpuStreamSynchronize(s->computeStream));
  NVTX_RANGE_POP();
  return nsel;
}

/* ------------------------------------------------------------------ */
/*  Pinned host blocks                                                 */
/* ------------------------------------------------------------------ */
extern "C" void *gpu_allocate_host(size_t bytes)
{
  void *p = NULL;
  GPU_CHECK_CALL(gpuMallocHost(&p, bytes));
  return p;
}

extern "C" void gpu_free_host(void *p)
{
  if (p != NULL) {
    GPU_CHECK_CALL(gpuFreeHost(p));
  }
}
