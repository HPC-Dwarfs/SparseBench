/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */

/*
 * GPU SpMV / SpMMV / fused-ChebFD kernels for the Sell-C-sigma (SCS) format.
 *
 * Launch shape for the block-vector (SpMMV) kernels
 * -------------------------------------------------
 * The block vectors are row-major with stride numVecs, so the *vector* index
 * is the contiguous one. Hence threadIdx.x indexes vectors, not rows:
 *
 *   grid  = (nChunks, ceil(numVecs / VEC_TILE))
 *   block = (VEC_TILE, ROW_TILE)          VEC_TILE = 32 (one warp)
 *
 * A warp then covers 32 consecutive vector components of one row, so the
 * gather x[col * numVecs + vec] is a single coalesced transaction, while
 * colInd/val are read once per warp and broadcast. Rows within a chunk are
 * walked by a strided loop over threadIdx.y, which decouples the block size
 * from C entirely.
 *
 * The obvious alternative — threadIdx.x = row-in-chunk, threadIdx.y = vec, as
 * this file used to do — caps numVecs at 1024/C (16 for the default C=64) and
 * makes every gather a scattered 8-byte access. ChebFD runs with numVecs in
 * the hundreds, so that shape both fails to launch and mis-uses the bus.
 *
 * Part views and leading dimensions
 * --------------------------------
 * Every kernel takes its matrix through a GpuPartView (cuda_vector_stream.h):
 * chunkPtr keeps ABSOLUTE element ids and the kernels rebase with
 * `chunkPtr[pc] - elemBase`; colInd stays global, so the vector gather
 * xin[colInd * ld + vec] reaches any row — a streamed column sub-block must
 * always carry all rows (cuda_vector_stream.cu). Today the only view in use
 * is the identity view of the whole resident matrix (wholeMatrixView).
 *
 * The block vectors are addressed with a separate leading dimension ld >=
 * numVecs, so a launch may cover a device sub-block buffer with ld = nb.
 * The plain wrappers pass ld = numVecs; gpu_launch_* is the stream-aware
 * entry the vector streaming uses.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <algorithm>
#include <vector>

#include "cuda_kernels.h"
#include "gpu_backend.h"

#include "cuda_vector_stream.h"
#include "nvtx_marker.h"

#define VEC_TILE 32
#define ROW_TILE 8

/* ------------------------------------------------------------------ */
/*  SCS SpMV:  y = A * x                                             */
/*                                                                    */
/*  Flat thread -> row mapping; chunk/lane are derived. Block size is */
/*  independent of C, unlike a one-block-per-chunk mapping which for  */
/*  the default C = 64 would run 2-warp blocks.                       */
/* ------------------------------------------------------------------ */
__global__ void kernel_spmv_scs(CG_UINT nChunks,
    CG_UINT C,
    CG_UINT elemBase,
    CG_UINT rowBase,
    const CG_UINT *chunkPtr,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *x,
    V_ELE *y)
{
  CG_UINT row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= nChunks * C)
    return;

  CG_UINT chunk  = row / C;
  CG_UINT lane   = row % C;
  CG_UINT offset = chunkPtr[chunk] - elemBase;
  CG_UINT len    = chunkLens[chunk];

  V_ELE tmp      = VCONST(0, 0);
  for (CG_UINT j = 0; j < len; j++) {
    CG_UINT idx = offset + j * C + lane;
    tmp += val[idx] * x[colInd[idx]];
  }

  y[rowBase + row] = tmp;
}

extern "C" void gpu_spmv_scs(CG_UINT nChunks,
    CG_UINT C,
    const CG_UINT *chunkPtr,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *x,
    V_ELE *y)
{
  int threads = 256;
  int blocks  = (int)((nChunks * C + threads - 1) / threads);
  kernel_spmv_scs<<<blocks, threads>>>(
      nChunks, C, 0, 0, chunkPtr, chunkLens, colInd, val, x, y);
  GPU_CHECK_LAUNCH();
}

/* ------------------------------------------------------------------ */
/*  SCS SpMMV:  Y = A * X   (block-vector, numVecs columns)          */
/* ------------------------------------------------------------------ */
__global__ void kernel_spmmv_scs(CG_UINT nPartChunks,
    CG_UINT C,
    CG_UINT numVecs,
    CG_UINT ld,
    const CG_UINT *chunkPtr,
    CG_UINT elemBase,
    CG_UINT rowBase,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *x,
    V_ELE *y)
{
  CG_UINT vec = blockIdx.y * blockDim.x + threadIdx.x;
  /* Early return is safe: no shared memory and no __syncthreads below, so a
   * partially-populated block needs no participation from the idle lanes. */
  if (vec >= numVecs)
    return;

  CG_UINT pc     = blockIdx.x;
  CG_UINT offset = chunkPtr[pc] - elemBase;
  CG_UINT len    = chunkLens[pc];

  for (CG_UINT lane = threadIdx.y; lane < C; lane += blockDim.y) {
    V_ELE tmp = VCONST(0, 0);
    for (CG_UINT j = 0; j < len; j++) {
      CG_UINT idx = offset + j * C + lane;
      tmp += val[idx] * x[(size_t)colInd[idx] * ld + vec];
    }
    y[(size_t)(rowBase + pc * C + lane) * ld + vec] = tmp;
  }
}

/* ------------------------------------------------------------------ */
/*  Fused ChebFD kernel                                               */
/*                                                                    */
/*    y   = cA*(A*xin) + cP*p + cQ*q + cR*r   (q, r optional)         */
/*    acc = acc + gc*y                        (acc optional)          */
/*                                                                    */
/*  Covers every host entry point with one kernel:                    */
/*    spMMVMFused -> acc = NULL (no accumulate)                       */
/*    chebfdOp    -> p = xin, acc = the polynomial accumulator        */
/*    Clenshaw    -> r = the constant input x (cuda_vector_stream.cu) */
/*  All terms are row-local, so y may alias q or r, p may alias xin.  */
/* ------------------------------------------------------------------ */
__global__ void kernel_chebfd_scs(CG_UINT nPartChunks,
    CG_UINT C,
    CG_UINT numVecs,
    CG_UINT ld,
    const CG_UINT *chunkPtr,
    CG_UINT elemBase,
    CG_UINT rowBase,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *xin,
    V_ELE cA,
    const V_ELE *p,
    V_ELE cP,
    const V_ELE *q,
    V_ELE cQ,
    V_ELE *y,
    V_ELE gc,
    V_ELE *acc,
    const V_ELE *r,
    V_ELE cR,
    const CG_UINT *sched)
{
  CG_UINT vec = blockIdx.y * blockDim.x + threadIdx.x;
  if (vec >= numVecs)
    return;

  CG_UINT pc     = (sched != NULL) ? sched[blockIdx.x] : blockIdx.x;
  CG_UINT offset = chunkPtr[pc] - elemBase;
  CG_UINT len    = chunkLens[pc];

  for (CG_UINT lane = threadIdx.y; lane < C; lane += blockDim.y) {
    V_ELE tmp = VCONST(0, 0);
    for (CG_UINT j = 0; j < len; j++) {
      CG_UINT idx = offset + j * C + lane;
      tmp += val[idx] * xin[(size_t)colInd[idx] * ld + vec];
    }

    size_t e = (size_t)(rowBase + pc * C + lane) * ld + vec;
    V_ELE t  = cA * tmp + cP * p[e];
    if (q != NULL) {
      t += cQ * q[e];
    }
    if (r != NULL) {
      t += cR * r[e];
    }
    y[e] = t;
    if (acc != NULL) {
      acc[e] += gc * t;
    }
  }
}

/* Two adjacent block columns per thread (V_ELE2 = double2 / float2): same
 * bytes as kernel_chebfd_scs, half the L1/L2 requests. ncu on the scalar
 * kernel: L2 throughput 70 % > DRAM 62 %, gathers are 60 % of the L2
 * traffic — the request count, not the byte count, is the limiter.
 * Requires even numVecs / ld and 16-byte aligned column offsets (the
 * launcher checks); the per-element arithmetic order is unchanged. */
#ifndef USE_COMPLEX
#if PRECISION == 1
typedef float2 V_ELE2;
#else
typedef double2 V_ELE2;
#endif
__global__ void kernel_chebfd_scs_v2(CG_UINT nPartChunks,
    CG_UINT C,
    CG_UINT numVecs,
    CG_UINT ld,
    const CG_UINT *chunkPtr,
    CG_UINT elemBase,
    CG_UINT rowBase,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *xin,
    V_ELE cA,
    const V_ELE *p,
    V_ELE cP,
    const V_ELE *q,
    V_ELE cQ,
    V_ELE *y,
    V_ELE gc,
    V_ELE *acc,
    const V_ELE *r,
    V_ELE cR,
    const CG_UINT *sched)
{
  CG_UINT vec = 2u * (blockIdx.y * blockDim.x + threadIdx.x);
  if (vec >= numVecs)
    return;

  CG_UINT pc     = (sched != NULL) ? sched[blockIdx.x] : blockIdx.x;
  CG_UINT offset = chunkPtr[pc] - elemBase;
  CG_UINT len    = chunkLens[pc];

  for (CG_UINT lane = threadIdx.y; lane < C; lane += blockDim.y) {
    V_ELE t0 = VCONST(0, 0), t1 = VCONST(0, 0);
    for (CG_UINT j = 0; j < len; j++) {
      CG_UINT idx = offset + j * C + lane;
      V_ELE v     = val[idx];
      V_ELE2 xv = *reinterpret_cast<const V_ELE2 *>(&xin[(size_t)colInd[idx] * ld + vec]);
      t0 += v * xv.x;
      t1 += v * xv.y;
    }

    size_t e  = (size_t)(rowBase + pc * C + lane) * ld + vec;
    V_ELE2 pv = *reinterpret_cast<const V_ELE2 *>(&p[e]);
    t0        = cA * t0 + cP * pv.x;
    t1        = cA * t1 + cP * pv.y;
    if (q != NULL) {
      V_ELE2 qv = *reinterpret_cast<const V_ELE2 *>(&q[e]);
      t0 += cQ * qv.x;
      t1 += cQ * qv.y;
    }
    if (r != NULL) {
      V_ELE2 rv = *reinterpret_cast<const V_ELE2 *>(&r[e]);
      t0 += cR * rv.x;
      t1 += cR * rv.y;
    }
    V_ELE2 yv;
    yv.x                               = t0;
    yv.y                               = t1;
    *reinterpret_cast<V_ELE2 *>(&y[e]) = yv;
    if (acc != NULL) {
      V_ELE2 av = *reinterpret_cast<V_ELE2 *>(&acc[e]);
      av.x += gc * t0;
      av.y += gc * t1;
      *reinterpret_cast<V_ELE2 *>(&acc[e]) = av;
    }
  }
}
#endif /* !USE_COMPLEX */

/* Four adjacent block columns per thread (V_ELE4 = double4 / float4; two
 * 16 B loads per operand). ~3 % faster than the column-pair kernel at the
 * same ~90 % L2 throughput; needs 32 B aligned operands and a launch shape
 * down to 4 vector lanes (vecTile) for 16-column sub-blocks. */
#ifndef USE_COMPLEX
#if PRECISION == 1
typedef float4 V_ELE4;
#else
typedef double4 V_ELE4;
#endif
__global__ void kernel_chebfd_scs_v4(CG_UINT nPartChunks,
    CG_UINT C,
    CG_UINT numVecs,
    CG_UINT ld,
    const CG_UINT *chunkPtr,
    CG_UINT elemBase,
    CG_UINT rowBase,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *xin,
    V_ELE cA,
    const V_ELE *p,
    V_ELE cP,
    const V_ELE *q,
    V_ELE cQ,
    V_ELE *y,
    V_ELE gc,
    V_ELE *acc,
    const V_ELE *r,
    V_ELE cR,
    const CG_UINT *sched)
{
  CG_UINT vec = 4u * (blockIdx.y * blockDim.x + threadIdx.x);
  if (vec >= numVecs)
    return;

  CG_UINT pc     = (sched != NULL) ? sched[blockIdx.x] : blockIdx.x;
  CG_UINT offset = chunkPtr[pc] - elemBase;
  CG_UINT len    = chunkLens[pc];

  for (CG_UINT lane = threadIdx.y; lane < C; lane += blockDim.y) {
    V_ELE t0 = VCONST(0, 0), t1 = VCONST(0, 0), t2 = VCONST(0, 0), t3 = VCONST(0, 0);
    for (CG_UINT j = 0; j < len; j++) {
      CG_UINT idx = offset + j * C + lane;
      V_ELE v     = val[idx];
      V_ELE4 xv = *reinterpret_cast<const V_ELE4 *>(&xin[(size_t)colInd[idx] * ld + vec]);
      t0 += v * xv.x;
      t1 += v * xv.y;
      t2 += v * xv.z;
      t3 += v * xv.w;
    }

    size_t e  = (size_t)(rowBase + pc * C + lane) * ld + vec;
    V_ELE4 pv = *reinterpret_cast<const V_ELE4 *>(&p[e]);
    t0        = cA * t0 + cP * pv.x;
    t1        = cA * t1 + cP * pv.y;
    t2        = cA * t2 + cP * pv.z;
    t3        = cA * t3 + cP * pv.w;
    if (q != NULL) {
      V_ELE4 qv = *reinterpret_cast<const V_ELE4 *>(&q[e]);
      t0 += cQ * qv.x;
      t1 += cQ * qv.y;
      t2 += cQ * qv.z;
      t3 += cQ * qv.w;
    }
    if (r != NULL) {
      V_ELE4 rv = *reinterpret_cast<const V_ELE4 *>(&r[e]);
      t0 += cR * rv.x;
      t1 += cR * rv.y;
      t2 += cR * rv.z;
      t3 += cR * rv.w;
    }
    V_ELE4 yv;
    yv.x                               = t0;
    yv.y                               = t1;
    yv.z                               = t2;
    yv.w                               = t3;
    *reinterpret_cast<V_ELE4 *>(&y[e]) = yv;
    if (acc != NULL) {
      V_ELE4 av = *reinterpret_cast<V_ELE4 *>(&acc[e]);
      av.x += gc * t0;
      av.y += gc * t1;
      av.z += gc * t2;
      av.w += gc * t3;
      *reinterpret_cast<V_ELE4 *>(&acc[e]) = av;
    }
  }
}
#endif /* !USE_COMPLEX */

/* Complex multi-column kernel: NV adjacent block columns per thread.
 * Unlike the real v2/v4 kernels this cannot widen the loads (one complex
 * double is already a 16 B load); it amortises the val/colInd loads over
 * NV columns and keeps NV independent gathers in flight per nonzero. ncu
 * on the scalar complex kernel (TopIns, GH200) showed it drawing only
 * 48-59 % of HBM bandwidth with 74 % warp occupancy, i.e. latency-bound.
 * NV = 2 is the default (1.42-1.55x on the GH200 filter for nb >= 8).
 * The row-local operands p/q/r are all loaded before y/acc are stored
 * (y may alias q or r, element by element), and per-element arithmetic
 * order matches kernel_chebfd_scs, so results are bitwise identical.
 * Needs numVecs % NV == 0 (the launcher checks). */
#ifdef USE_COMPLEX
template <int NV>
__global__ void kernel_chebfd_scs_cplx(CG_UINT nPartChunks,
    CG_UINT C,
    CG_UINT numVecs,
    CG_UINT ld,
    const CG_UINT *chunkPtr,
    CG_UINT elemBase,
    CG_UINT rowBase,
    const CG_UINT *chunkLens,
    const CG_UINT *colInd,
    const V_ELE *val,
    const V_ELE *xin,
    V_ELE cA,
    const V_ELE *p,
    V_ELE cP,
    const V_ELE *q,
    V_ELE cQ,
    V_ELE *y,
    V_ELE gc,
    V_ELE *acc,
    const V_ELE *r,
    V_ELE cR,
    const CG_UINT *sched)
{
  CG_UINT vec = (CG_UINT)NV * (blockIdx.y * blockDim.x + threadIdx.x);
  if (vec >= numVecs)
    return;

  CG_UINT pc     = (sched != NULL) ? sched[blockIdx.x] : blockIdx.x;
  CG_UINT offset = chunkPtr[pc] - elemBase;
  CG_UINT len    = chunkLens[pc];

  for (CG_UINT lane = threadIdx.y; lane < C; lane += blockDim.y) {
    V_ELE t[NV];
#pragma unroll
    for (int c = 0; c < NV; c++)
      t[c] = VCONST(0, 0);
    for (CG_UINT j = 0; j < len; j++) {
      CG_UINT idx     = offset + j * C + lane;
      V_ELE v         = val[idx];
      const V_ELE *xr = &xin[(size_t)colInd[idx] * ld + vec];
#pragma unroll
      for (int c = 0; c < NV; c++)
        t[c] += v * xr[c];
    }

    size_t e = (size_t)(rowBase + pc * C + lane) * ld + vec;
    V_ELE pv[NV], qv[NV], rv[NV];
#pragma unroll
    for (int c = 0; c < NV; c++) {
      pv[c] = p[e + c];
      qv[c] = (q != NULL) ? q[e + c] : VCONST(0, 0);
      rv[c] = (r != NULL) ? r[e + c] : VCONST(0, 0);
    }
#pragma unroll
    for (int c = 0; c < NV; c++) {
      V_ELE s = cA * t[c] + cP * pv[c];
      if (q != NULL)
        s += cQ * qv[c];
      if (r != NULL)
        s += cR * rv[c];
      y[e + c] = s;
      if (acc != NULL)
        acc[e + c] += gc * s;
    }
  }
}
#endif /* USE_COMPLEX */

/* ------------------------------------------------------------------ */
/*  High-level wrappers matching the CPU interface in solver.h.        */
/*  Expect managed/device pointers (see allocate.c).                   */
/* ------------------------------------------------------------------ */

#ifdef SCS
static inline dim3 blockGrid(const Matrix *m, CG_UINT numVecs)
{
  return dim3((unsigned)m->nChunks, (unsigned)((numVecs + VEC_TILE - 1) / VEC_TILE));
}

/* Column-slice bases of one fused launch: +v0 offsets into the row-major
 * block, NULL passes through untouched (device-side NULL test). */
typedef struct {
  const V_ELE *x, *p, *q, *r;
  V_ELE *y, *acc;
  V_ELE cA, cP, cQ, gc, cR;
  CG_UINT width, ld;
  CG_UINT C;
  const CG_UINT *sched; /* chunk processing order, NULL = natural */
} ChebfdArgs;

/* Vector lanes per block row for a launch over w columns: a full warp when
 * the slice is wide enough, otherwise 16 or 8 lanes so a warp spans 2 or 4
 * rows instead of idling half its threads (narrow streamed sub-blocks).
 * The block keeps LAUNCH_THREADS threads; the kernels derive everything
 * from blockDim, so only the launch shape changes. */
#define LAUNCH_THREADS (VEC_TILE * ROW_TILE)
static inline unsigned vecTile(CG_UINT w)
{
  return (w <= 4) ? 4u : (w <= 8) ? 8u : (w <= 16) ? 16u : (unsigned)VEC_TILE;
}

/* Fused kernel on one part (or an identity view of the whole matrix) over
 * `width` columns. stream 0 = legacy default stream. */

/* Column-vector width of the fused kernel: 4 (default, kernel_chebfd_scs_v4),
 * 2 (kernel_chebfd_scs_v2) or 1 (scalar); the launcher falls back to the
 * next narrower kernel when the alignment conditions fail. Measured on
 * GH200 at 256^3 / nb 16: 5.65 ms (scalar) / 3.54 ms (2) / 3.44 ms (4) per
 * launch — both vector kernels sit at ~90 % L2 throughput, so the width is
 * a request-count lever with a small remaining margin. Complex builds use
 * kernel_chebfd_scs_cplx<NV> instead: default 2 (column pair). GH200, TopIns
 * 128x64x64 (13 nnz/row), NS 128, Np 200, filter s/iter for nb 8/16/64:
 * scalar 3.14/3.00/2.77, pair 2.04/1.94/1.95, quad 2.74/1.97/2.03; DRAM
 * 41 -> 57 % of peak, L2 throughput 75 % (now the limiter). Env CHEBFD_VEC
 * overrides for experiments. */
static int g_chebfdVec = -1;
static void initChebfdVec(void)
{
  if (g_chebfdVec < 0) {
    const char *e = getenv("CHEBFD_VEC");
#ifdef USE_COMPLEX
    g_chebfdVec = (e != NULL) ? atoi(e) : 2;
#else
    g_chebfdVec = (e != NULL) ? atoi(e) : 4;
#endif
  }
}
#ifdef USE_COMPLEX
template <int NV>
static void launchChebfdCplx(const GpuPartView *v, gpuStream_t stream, const ChebfdArgs *a)
{
  CG_UINT wn  = a->width / NV;
  unsigned vt = vecTile(wn);
  dim3 grid((unsigned)v->count, (unsigned)((wn + vt - 1) / vt));
  kernel_chebfd_scs_cplx<NV><<<grid, dim3(vt, LAUNCH_THREADS / vt), 0, stream>>>(v->count,
      a->C,
      a->width,
      a->ld,
      v->ptr,
      v->elemBase,
      v->rowBase,
      v->lens,
      v->colInd,
      v->val,
      a->x,
      a->cA,
      a->p,
      a->cP,
      a->q,
      a->cQ,
      a->y,
      a->gc,
      a->acc,
      a->r,
      a->cR,
      a->sched);
  GPU_CHECK_LAUNCH();
}
#endif

static void launchChebfdPart(const GpuPartView *v, gpuStream_t stream, void *ua)
{
  initChebfdVec();
  ChebfdArgs *a = (ChebfdArgs *)ua;
  CG_UINT w     = a->width;
#ifdef USE_COMPLEX
  /* Complex multi-column kernels: only need the width and ld to be
   * multiples of NV (each complex element stays a 16 B load). Below 8
   * columns the pair kernel leaves too few threads per row (GH200 TopIns,
   * nb 4: 3.51 s vs 3.42 s scalar), so narrow slices stay scalar. */
  if (g_chebfdVec >= 4 && w % 4 == 0 && a->ld % 4 == 0 && w >= 16) {
    launchChebfdCplx<4>(v, stream, a);
    return;
  }
  if (g_chebfdVec >= 2 && w % 2 == 0 && a->ld % 2 == 0 && w >= 8) {
    launchChebfdCplx<2>(v, stream, a);
    return;
  }
#endif
#ifndef USE_COMPLEX
  /* Column-pair kernel when every operand is 16-byte aligned: even width
   * and ld, and 16 B aligned base pointers. */
  uintptr_t ptrs = (uintptr_t)a->x | (uintptr_t)a->p | (uintptr_t)a->y |
                   (uintptr_t)(a->q ? a->q : a->x) | (uintptr_t)(a->r ? a->r : a->x) |
                   (uintptr_t)(a->acc ? a->acc : a->x);
  int pairOk     = (w % 2 == 0) && (a->ld % 2 == 0) && (ptrs % 16 == 0);
  int quadOk     = pairOk && (w % 4 == 0) && (a->ld % 4 == 0) && (ptrs % 32 == 0);
  if (quadOk && g_chebfdVec == 4) {
    CG_UINT wq  = w / 4;
    unsigned vt = vecTile(wq);
    dim3 grid((unsigned)v->count, (unsigned)((wq + vt - 1) / vt));
    kernel_chebfd_scs_v4<<<grid, dim3(vt, LAUNCH_THREADS / vt), 0, stream>>>(v->count,
        a->C,
        w,
        a->ld,
        v->ptr,
        v->elemBase,
        v->rowBase,
        v->lens,
        v->colInd,
        v->val,
        a->x,
        a->cA,
        a->p,
        a->cP,
        a->q,
        a->cQ,
        a->y,
        a->gc,
        a->acc,
        a->r,
        a->cR,
        a->sched);
    GPU_CHECK_LAUNCH();
    return;
  }
  if (pairOk && g_chebfdVec >= 2) {
    CG_UINT wp  = w / 2;
    unsigned vt = vecTile(wp);
    dim3 grid((unsigned)v->count, (unsigned)((wp + vt - 1) / vt));
    kernel_chebfd_scs_v2<<<grid, dim3(vt, LAUNCH_THREADS / vt), 0, stream>>>(v->count,
        a->C,
        w,
        a->ld,
        v->ptr,
        v->elemBase,
        v->rowBase,
        v->lens,
        v->colInd,
        v->val,
        a->x,
        a->cA,
        a->p,
        a->cP,
        a->q,
        a->cQ,
        a->y,
        a->gc,
        a->acc,
        a->r,
        a->cR,
        a->sched);
    GPU_CHECK_LAUNCH();
    return;
  }
#endif
  unsigned vt = vecTile(w);
  dim3 grid((unsigned)v->count, (unsigned)((w + vt - 1) / vt));
  kernel_chebfd_scs<<<grid, dim3(vt, LAUNCH_THREADS / vt), 0, stream>>>(v->count,
      a->C,
      w,
      a->ld,
      v->ptr,
      v->elemBase,
      v->rowBase,
      v->lens,
      v->colInd,
      v->val,
      a->x,
      a->cA,
      a->p,
      a->cP,
      a->q,
      a->cQ,
      a->y,
      a->gc,
      a->acc,
      a->r,
      a->cR,
      a->sched);
  GPU_CHECK_LAUNCH();
}

/* Plain SpMMV on one part. */
typedef struct {
  const V_ELE *x;
  V_ELE *y;
  CG_UINT width, ld;
  CG_UINT C;
} SpmmvArgs;

static void launchSpmmvPart(const GpuPartView *v, gpuStream_t stream, void *ua)
{
  SpmmvArgs *a = (SpmmvArgs *)ua;
  CG_UINT w    = a->width;
  unsigned vt  = vecTile(w);
  dim3 grid((unsigned)v->count, (unsigned)((w + vt - 1) / vt));
  kernel_spmmv_scs<<<grid, dim3(vt, LAUNCH_THREADS / vt), 0, stream>>>(v->count,
      a->C,
      w,
      a->ld,
      v->ptr,
      v->elemBase,
      v->rowBase,
      v->lens,
      v->colInd,
      v->val,
      a->x,
      a->y);
  GPU_CHECK_LAUNCH();
}

/* Identity part view of the whole matrix (resident mode: the kernels read
 * the matrix through the pointers allocate() handed out). */
static void wholeMatrixView(const Matrix *m, GpuPartView *v)
{
  v->val      = m->val;
  v->colInd   = m->colInd;
  v->lens     = m->chunkLens;
  v->ptr      = m->chunkPtr;
  v->elemBase = 0;
  v->rowBase  = 0;
  v->count    = m->nChunks;
}

/* ------------------------------------------------------------------ */
/*  Gather-locality chunk schedule for the fused ChebFD kernels        */
/* ------------------------------------------------------------------ */
/* Each row gathers its neighbours' input rows; on a lattice matrix the
 * farthest ones sit one "plane" away (Sz rows: 4*Lx*Ly on TopIns, nx*ny on
 * the 7-point stencil). In natural chunk order an input row is first read
 * by the row Sz before it and last by the row Sz after it, so ~2*Sz rows *
 * width * sizeof(V_ELE) must stay in L2 for perfect reuse. Past half the
 * L2 that misses (GH200 TopIns 160^3 nb 16: 2*102400 rows * 256 B = 52 MB,
 * DRAM reads 1.5x the compulsory minimum).
 *
 * The fix only reorders blocks: chunks are processed tile by tile, a tile
 * being T consecutive rows of every plane (T a multiple of the
 * second-largest stride Sy, i.e. whole lattice lines), planes in order
 * inside a tile. The z reuse distance drops from Sz to T rows; only the
 * y-neighbours on a tile edge (2*Sy of every T rows) leave the tile. Every
 * chunk is still processed exactly once by one block with the same
 * arithmetic, so results are bitwise identical to natural order.
 *
 * Sz and Sy come from a sample of the matrix (median over rows of the
 * largest |col - row|, and of the largest one below half of that), so
 * periodic wrap-around entries and boundary rows do not disturb them and no
 * geometry needs to be passed in. T = largest multiple of Sy with
 * T*width*sizeof(V_ELE) <= L2/12 (>= 2*Sy); no schedule when the natural
 * live set 2*Sz*width*sizeof(V_ELE) is <= L2/4 or T >= Sz. The L2/12 tile
 * comes from a GH200 sweep (L2 ~60 MB; TopIns 128x64x64 nb 64/128, 160^3
 * nb 16/64, 200^3 nb 16, 7-point 256^3 nb 32): every case was best at a
 * 4-6 MB tile and within 1 % of its best at L2/12, while L2/6 tiles lost
 * 2-7 %. Streams that are not reused (q, r, y, the matrix) pass through L2
 * too, so the reusable set has to be far below the L2 size.
 * Env: CHEBFD_SCHED=0 disables, CHEBFD_TILE_ROWS=n forces T = n. */
typedef struct {
  const Matrix *m;
  const CG_UINT *colInd;
  CG_UINT nChunks, width;
  CG_UINT *dsched; /* NULL: natural order chosen */
} ChebfdSchedEntry;
#define CHEBFD_SCHED_CACHE 8
static ChebfdSchedEntry g_schedCache[CHEBFD_SCHED_CACHE];
static int g_schedNext = 0;
static int g_schedMode = -1;

static CG_UINT medianOf(std::vector<CG_UINT> &v)
{
  if (v.empty())
    return 0;
  std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
  return v[v.size() / 2];
}

static void chebfdStrides(const Matrix *m, CG_UINT *Sz, CG_UINT *Sy)
{
  const CG_UINT C   = m->C;
  const CG_UINT nCh = m->nChunks;
  const CG_UINT ns  = nCh < 256 ? nCh : 256;
  std::vector<CG_UINT> zmax, ymax, col;
  for (CG_UINT s = 0; s < ns; s++) {
    CG_UINT pc = (CG_UINT)(((unsigned long long)s * nCh + nCh / 2) / ns);
    if (pc >= nCh)
      pc = nCh - 1;
    CG_UINT ptr, len;
    GPU_CHECK_CALL(gpuMemcpy(&ptr, m->chunkPtr + pc, sizeof(CG_UINT), gpuMemcpyDeviceToHost));
    GPU_CHECK_CALL(gpuMemcpy(&len, m->chunkLens + pc, sizeof(CG_UINT), gpuMemcpyDeviceToHost));
    if (len == 0)
      continue;
    col.resize((size_t)len * C);
    GPU_CHECK_CALL(gpuMemcpy(col.data(), m->colInd + ptr, col.size() * sizeof(CG_UINT),
        gpuMemcpyDeviceToHost));
    for (CG_UINT lane = 0; lane < C; lane++) {
      long long row = (long long)pc * C + lane;
      if (row >= (long long)m->nr)
        break;
      CG_UINT d1 = 0;
      for (CG_UINT j = 0; j < len; j++) {
        long long d = (long long)col[(size_t)j * C + lane] - row;
        CG_UINT ad  = (CG_UINT)(d < 0 ? -d : d);
        if (ad > d1)
          d1 = ad;
      }
      CG_UINT d2 = 0;
      for (CG_UINT j = 0; j < len; j++) {
        long long d = (long long)col[(size_t)j * C + lane] - row;
        CG_UINT ad  = (CG_UINT)(d < 0 ? -d : d);
        if (ad > d2 && 2 * (unsigned long long)ad < d1)
          d2 = ad;
      }
      zmax.push_back(d1);
      ymax.push_back(d2);
    }
  }
  *Sz = medianOf(zmax);
  *Sy = medianOf(ymax);
}

static size_t deviceL2Bytes(void)
{
  int dev = 0, l2 = 0;
  GPU_CHECK_CALL(gpuGetDevice(&dev));
#if defined(RUNTIME_BACKEND_IS_HIP)
  GPU_CHECK_CALL(hipDeviceGetAttribute(&l2, hipDeviceAttributeL2CacheSize, dev));
#else
  GPU_CHECK_CALL(cudaDeviceGetAttribute(&l2, cudaDevAttrL2CacheSize, dev));
#endif
  return (l2 > 0) ? (size_t)l2 : (size_t)32 << 20;
}

static const CG_UINT *chebfdSchedule(const Matrix *m, CG_UINT width)
{
  if (g_schedMode < 0) {
    const char *e = getenv("CHEBFD_SCHED");
    g_schedMode   = (e != NULL) ? atoi(e) : 1;
  }
  if (g_schedMode == 0 || m->nChunks < 2)
    return NULL;
  for (int i = 0; i < CHEBFD_SCHED_CACHE; i++) {
    const ChebfdSchedEntry *c = &g_schedCache[i];
    if (c->m == m && c->colInd == m->colInd && c->nChunks == m->nChunks && c->width == width)
      return c->dsched;
  }

  static const Matrix *sm = NULL;
  static const CG_UINT *sc = NULL;
  static CG_UINT Sz = 0, Sy = 0;
  if (sm != m || sc != m->colInd) {
    chebfdStrides(m, &Sz, &Sy);
    sm = m;
    sc = m->colInd;
  }
  const CG_UINT C       = m->C;
  const size_t rowBytes = (size_t)width * sizeof(V_ELE);
  const size_t l2       = deviceL2Bytes();
  unsigned long long T  = 0;
  const char *te        = getenv("CHEBFD_TILE_ROWS");
  if (te != NULL && atoll(te) > 0) {
    T = (unsigned long long)atoll(te);
  } else if (Sz >= 4 * C && 2ull * Sz * rowBytes > l2 / 4) {
    T = (l2 / 12) / rowBytes;
    if (Sy > 0) {
      T = (T / Sy) * Sy;
      if (T < 2ull * Sy)
        T = 2ull * Sy;
    }
    if (T < C)
      T = C;
  }

  CG_UINT *dsched = NULL;
  if (T > 0 && T < Sz) {
    const CG_UINT nCh = m->nChunks;
    std::vector<CG_UINT> order(nCh);
    for (CG_UINT i = 0; i < nCh; i++)
      order[i] = i;
    const unsigned long long sz = Sz, t = T;
    std::stable_sort(order.begin(), order.end(), [=](CG_UINT a, CG_UINT b) {
      unsigned long long ra = (unsigned long long)a * C, rb = (unsigned long long)b * C;
      unsigned long long ta = (ra % sz) / t, tb = (rb % sz) / t;
      if (ta != tb)
        return ta < tb;
      return ra < rb; /* plane-major, then rows, inside a tile */
    });
    GPU_CHECK_CALL(gpuMalloc((void **)&dsched, (size_t)nCh * sizeof(CG_UINT)));
    GPU_CHECK_CALL(gpuMemcpy(dsched, order.data(), (size_t)nCh * sizeof(CG_UINT), gpuMemcpyHostToDevice));
    printf("ChebFD: gather-locality chunk schedule for %u-column launches: plane stride %u rows, "
           "line stride %u, tile %llu rows (%llu tiles/plane, %.1f MB of %.0f MB L2)\n",
        (unsigned)width,
        (unsigned)Sz,
        (unsigned)Sy,
        T,
        (sz + t - 1) / t,
        1e-6 * (double)(T * rowBytes),
        1e-6 * (double)l2);
  }

  ChebfdSchedEntry *c = &g_schedCache[g_schedNext];
  g_schedNext         = (g_schedNext + 1) % CHEBFD_SCHED_CACHE;
  if (c->dsched != NULL)
    GPU_CHECK_CALL(gpuFree(c->dsched)); /* synchronising: no launch still reads it */
  c->m       = m;
  c->colInd  = m->colInd;
  c->nChunks = m->nChunks;
  c->width   = width;
  c->dsched  = dsched;
  return dsched;
}

extern "C" void gpu_spMVM_nosync(Matrix *m, const V_ELE *x, V_ELE *y)
{
  gpu_spmv_scs(m->nChunks, m->C, m->chunkPtr, m->chunkLens, m->colInd, m->val, x, y);
}

extern "C" void gpu_spMMVM_nosync(Matrix *m, const DMatrix *x, DMatrix *y)
{
  kernel_spmmv_scs<<<blockGrid(m, x->nc), dim3(VEC_TILE, ROW_TILE)>>>(m->nChunks,
      m->C,
      x->nc,
      x->nc,
      m->chunkPtr,
      0,
      0,
      m->chunkLens,
      m->colInd,
      m->val,
      x->entries,
      y->entries);
  GPU_CHECK_LAUNCH();
}

extern "C" void gpu_spMMVMFused_nosync(Matrix *m,
    const DMatrix *x,
    V_ELE cA,
    const DMatrix *p,
    V_ELE cP,
    const DMatrix *q,
    V_ELE cQ,
    DMatrix *y)
{
  kernel_chebfd_scs<<<blockGrid(m, x->nc), dim3(VEC_TILE, ROW_TILE)>>>(m->nChunks,
      m->C,
      x->nc,
      x->nc,
      m->chunkPtr,
      0,
      0,
      m->chunkLens,
      m->colInd,
      m->val,
      x->entries,
      cA,
      p->entries,
      cP,
      (q != NULL) ? q->entries : NULL,
      cQ,
      y->entries,
      VCONST(0, 0),
      NULL,
      NULL,
      VCONST(0, 0),
      NULL);
  GPU_CHECK_LAUNCH();
}

extern "C" void gpu_chebfdOp_nosync(Matrix *m,
    const DMatrix *w,
    V_ELE cA,
    V_ELE cP,
    const DMatrix *q,
    V_ELE cQ,
    DMatrix *y,
    V_ELE gc,
    DMatrix *x)
{
  kernel_chebfd_scs<<<blockGrid(m, w->nc), dim3(VEC_TILE, ROW_TILE)>>>(m->nChunks,
      m->C,
      w->nc,
      w->nc,
      m->chunkPtr,
      0,
      0,
      m->chunkLens,
      m->colInd,
      m->val,
      w->entries,
      cA,
      w->entries, /* chebfdOp's cP term is the matvec operand itself */
      cP,
      (q != NULL) ? q->entries : NULL,
      cQ,
      y->entries,
      gc,
      x->entries,
      NULL,
      VCONST(0, 0),
      NULL);
  GPU_CHECK_LAUNCH();
}

extern "C" void gpu_spMVM(Matrix *m, const V_ELE *x, V_ELE *y)
{
  NVTX_RANGE_PUSH_C("gpu.spMVM", NVTX_C_MATVEC);
  gpu_spMVM_nosync(m, x, y);
  GPU_CHECK_CALL(gpuDeviceSynchronize());
  NVTX_RANGE_POP();
}

extern "C" void gpu_spMMVM(Matrix *m, const DMatrix *x, DMatrix *y)
{
  NVTX_RANGE_PUSH_C("gpu.spMMVM", NVTX_C_MATVEC);
  gpu_spMMVM_nosync(m, x, y);
  GPU_CHECK_CALL(gpuDeviceSynchronize());
  NVTX_RANGE_POP();
}

extern "C" void gpu_spMMVMFused(Matrix *m,
    const DMatrix *x,
    V_ELE cA,
    const DMatrix *p,
    V_ELE cP,
    const DMatrix *q,
    V_ELE cQ,
    DMatrix *y)
{
  NVTX_RANGE_PUSH_C("gpu.spMMVMFused", NVTX_C_MATVEC);
  gpu_spMMVMFused_nosync(m, x, cA, p, cP, q, cQ, y);
  GPU_CHECK_CALL(gpuDeviceSynchronize());
  NVTX_RANGE_POP();
}

extern "C" void gpu_chebfdOp(Matrix *m,
    const DMatrix *w,
    V_ELE cA,
    V_ELE cP,
    const DMatrix *q,
    V_ELE cQ,
    DMatrix *y,
    V_ELE gc,
    DMatrix *x)
{
  gpu_chebfdOp_nosync(m, w, cA, cP, q, cQ, y, gc, x);
  GPU_CHECK_CALL(gpuDeviceSynchronize());
}

/* ------------------------------------------------------------------ */
/*  Stream-aware launchers for the search-space streaming              */
/*  (cuda_vector_stream.cu): whole resident matrix, `width` columns of  */
/*  blocks with leading dimension `ld`, no sync.                        */
/* ------------------------------------------------------------------ */
extern "C" void gpu_launch_chebfd(const Matrix *m,
    gpuStream_t stream,
    const V_ELE *x,
    V_ELE cA,
    const V_ELE *p,
    V_ELE cP,
    const V_ELE *q,
    V_ELE cQ,
    V_ELE *y,
    V_ELE gc,
    V_ELE *acc,
    const V_ELE *r,
    V_ELE cR,
    CG_UINT width,
    CG_UINT ld)
{
  GpuPartView v;
  wholeMatrixView(m, &v);
  ChebfdArgs a;
  a.x     = x;
  a.p     = p;
  a.q     = q;
  a.r     = r;
  a.y     = y;
  a.acc   = acc;
  a.cR    = cR;
  a.cA    = cA;
  a.cP    = cP;
  a.cQ    = cQ;
  a.gc    = gc;
  a.width = width;
  a.ld    = ld;
  a.C     = m->C;
  a.sched = chebfdSchedule(m, width);
  launchChebfdPart(&v, stream, &a);
}

extern "C" void gpu_launch_spmmv(const Matrix *m,
    gpuStream_t stream,
    const V_ELE *x,
    V_ELE *y,
    CG_UINT width,
    CG_UINT ld)
{
  GpuPartView v;
  wholeMatrixView(m, &v);
  SpmmvArgs a;
  a.x     = x;
  a.y     = y;
  a.width = width;
  a.ld    = ld;
  a.C     = m->C;
  launchSpmmvPart(&v, stream, &a);
}
#endif /* SCS */
