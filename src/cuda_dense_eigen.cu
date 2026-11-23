/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */

/*
 * Dense Hermitian eigensolver for the ChebFD GPU path (see denseEigen.h):
 * the m x m Gram matrix of the Cholesky-QR orthogonalization and the
 * Rayleigh-Ritz matrix, both already on the device.
 *
 * Layout: the input is row-major Hermitian. Read column-major it is
 * A^T = conj(A), with the same eigenvalues and eigenvectors conj(v). syevd
 * returns those column-major, which read row-major is dA[k*n + i] =
 * conj(v_k[i]): row k is the conjugated k-th eigenvector. The consumers
 * (Loewdin scaling, evec transpose) read that layout directly, so the
 * cuSOLVER path needs no reshuffle; the Jacobi fallback writes the same.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "denseEigen.h"
#include "denseJacobi.h"
#include "gpu_backend.h"
#include "nvtx_marker.h"

#if defined(CHEB_EIGEN_CUSOLVER) && defined(RUNTIME_BACKEND_IS_CUDA)
#define EIG_HAVE_CUSOLVER 1
#include <cusolverDn.h>
#else
#define EIG_HAVE_CUSOLVER 0
#endif

#define EIG_TILE 32
#define EIG_TILE_ROWS 8

/* out[i*n + k] = conj(in[k*n + i]): conjugated rows -> row-major evec. */
__global__ void kernel_eig_rows_to_evec(int n, const V_ELE *__restrict__ in, V_ELE *__restrict__ out)
{
  __shared__ V_ELE tile[EIG_TILE][EIG_TILE + 1];
  int x = blockIdx.x * EIG_TILE + threadIdx.x;
  int y = blockIdx.y * EIG_TILE + threadIdx.y;
  for (int j = 0; j < EIG_TILE; j += EIG_TILE_ROWS) {
    if (x < n && y + j < n) {
      tile[threadIdx.y + j][threadIdx.x] = in[(size_t)(y + j) * n + x];
    }
  }
  __syncthreads();
  x = blockIdx.y * EIG_TILE + threadIdx.x;
  y = blockIdx.x * EIG_TILE + threadIdx.y;
  for (int j = 0; j < EIG_TILE; j += EIG_TILE_ROWS) {
    if (x < n && y + j < n) {
      out[(size_t)(y + j) * n + x] = VCONJ(tile[threadIdx.x][threadIdx.y + j]);
    }
  }
}

void launchEigRowsToEvec(int n, const V_ELE *in, V_ELE *out, gpuStream_t stream)
{
  dim3 tb(EIG_TILE, EIG_TILE_ROWS);
  dim3 grid((n + EIG_TILE - 1) / EIG_TILE, (n + EIG_TILE - 1) / EIG_TILE);
  kernel_eig_rows_to_evec<<<grid, tb, 0, stream>>>(n, in, out);
  GPU_CHECK_LAUNCH();
}

/* ------------------------------------------------------------------ */
/*  Backend selection                                                  */
/* ------------------------------------------------------------------ */

static int g_backend = -1; /* 0 jacobi, 1 cusolver; resolved once */

static int useCusolver(void)
{
  if (g_backend < 0) {
    const char *e = getenv("SPARSEBENCH_EIGEN");
    g_backend     = EIG_HAVE_CUSOLVER && !(e != NULL && strcmp(e, "jacobi") == 0);
  }
  return g_backend;
}

extern "C" const char *gpuDenseEigenName(void)
{
  return useCusolver() ? "cusolver" : "jacobi";
}

/* ------------------------------------------------------------------ */
/*  cuSOLVER backend                                                   */
/* ------------------------------------------------------------------ */
#if EIG_HAVE_CUSOLVER

#if defined(USE_COMPLEX)
#if PRECISION == 1
#define EIG_TYPE_A CUDA_C_32F
#else
#define EIG_TYPE_A CUDA_C_64F
#endif
#else
#if PRECISION == 1
#define EIG_TYPE_A CUDA_R_32F
#else
#define EIG_TYPE_A CUDA_R_64F
#endif
#endif
#if PRECISION == 1
#define EIG_TYPE_W CUDA_R_32F
typedef float eigW_t;
#else
#define EIG_TYPE_W CUDA_R_64F
typedef double eigW_t;
#endif

#define CUSOLVER_CHECK(call)                                                             \
  do {                                                                                   \
    cusolverStatus_t st_ = (call);                                                       \
    if (st_ != CUSOLVER_STATUS_SUCCESS) {                                                \
      fprintf(stderr, "cuSOLVER error %d at %s:%d\n", (int)st_, __FILE__, __LINE__);    \
      exit(EXIT_FAILURE);                                                                \
    }                                                                                    \
  } while (0)

static cusolverDnHandle_t g_handle = NULL;
static cusolverDnParams_t g_params = NULL;
static int *g_dInfo                = NULL; /* syevd status of the last call */
static int *g_dBad                 = NULL; /* first nonzero status since the last check */
static void *g_dWork               = NULL;
static size_t g_dWorkCap           = 0;
static void *g_hWork               = NULL;
static size_t g_hWorkCap           = 0;
#if PRECISION == 1
static float *g_dW    = NULL; /* float eigenvalues, widened into dEval */
static size_t g_dWCap = 0;
#endif

__global__ void kernel_eig_note_info(const int *info, int *bad)
{
  if (*info != 0 && *bad == 0) {
    *bad = *info;
  }
}

#if PRECISION == 1
__global__ void kernel_eig_widen(int n, const float *w, double *e)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) {
    e[i] = (double)w[i];
  }
}
#endif

static void cusolverEigen(V_ELE *dA, int n, double *dEval, gpuStream_t stream)
{
  if (g_handle == NULL) {
    CUSOLVER_CHECK(cusolverDnCreate(&g_handle));
    CUSOLVER_CHECK(cusolverDnCreateParams(&g_params));
    GPU_CHECK_CALL(gpuMalloc((void **)&g_dInfo, sizeof(int)));
    GPU_CHECK_CALL(gpuMalloc((void **)&g_dBad, sizeof(int)));
    GPU_CHECK_CALL(gpuMemset(g_dBad, 0, sizeof(int)));
  }
  CUSOLVER_CHECK(cusolverDnSetStream(g_handle, stream));

  eigW_t *W;
#if PRECISION == 1
  if ((size_t)n > g_dWCap) {
    GPU_CHECK_CALL(gpuStreamSynchronize(stream));
    if (g_dW) {
      GPU_CHECK_CALL(gpuFree(g_dW));
    }
    GPU_CHECK_CALL(gpuMalloc((void **)&g_dW, (size_t)n * sizeof(float)));
    g_dWCap = (size_t)n;
  }
  W = g_dW;
#else
  W = dEval;
#endif

  size_t dWork = 0, hWork = 0;
  CUSOLVER_CHECK(cusolverDnXsyevd_bufferSize(g_handle,
      g_params,
      CUSOLVER_EIG_MODE_VECTOR,
      CUBLAS_FILL_MODE_LOWER,
      (int64_t)n,
      EIG_TYPE_A,
      dA,
      (int64_t)n,
      EIG_TYPE_W,
      W,
      EIG_TYPE_A,
      &dWork,
      &hWork));
  if (dWork > g_dWorkCap) {
    /* The old workspace may still be read by queued work on `stream`. */
    GPU_CHECK_CALL(gpuStreamSynchronize(stream));
    if (g_dWork) {
      GPU_CHECK_CALL(gpuFree(g_dWork));
    }
    GPU_CHECK_CALL(gpuMalloc(&g_dWork, dWork));
    g_dWorkCap = dWork;
  }
  if (hWork > g_hWorkCap) {
    free(g_hWork);
    g_hWork    = malloc(hWork);
    g_hWorkCap = hWork;
  }
  CUSOLVER_CHECK(cusolverDnXsyevd(g_handle,
      g_params,
      CUSOLVER_EIG_MODE_VECTOR,
      CUBLAS_FILL_MODE_LOWER,
      (int64_t)n,
      EIG_TYPE_A,
      dA,
      (int64_t)n,
      EIG_TYPE_W,
      W,
      EIG_TYPE_A,
      g_dWork,
      dWork,
      g_hWork,
      hWork,
      g_dInfo));
  kernel_eig_note_info<<<1, 1, 0, stream>>>(g_dInfo, g_dBad);
  GPU_CHECK_LAUNCH();
#if PRECISION == 1
  kernel_eig_widen<<<(n + 255) / 256, 256, 0, stream>>>(n, g_dW, dEval);
  GPU_CHECK_LAUNCH();
#endif
}

static void cusolverFree(void)
{
  if (g_handle == NULL) {
    return;
  }
  GPU_CHECK_CALL(gpuFree(g_dInfo));
  GPU_CHECK_CALL(gpuFree(g_dBad));
  if (g_dWork) {
    GPU_CHECK_CALL(gpuFree(g_dWork));
  }
#if PRECISION == 1
  if (g_dW) {
    GPU_CHECK_CALL(gpuFree(g_dW));
  }
  g_dW    = NULL;
  g_dWCap = 0;
#endif
  free(g_hWork);
  cusolverDnDestroyParams(g_params);
  cusolverDnDestroy(g_handle);
  g_handle   = NULL;
  g_params   = NULL;
  g_dInfo    = NULL;
  g_dBad     = NULL;
  g_dWork    = NULL;
  g_dWorkCap = 0;
  g_hWork    = NULL;
  g_hWorkCap = 0;
}
#endif /* EIG_HAVE_CUSOLVER */

/* ------------------------------------------------------------------ */
/*  Jacobi fallback: stage through the host                            */
/* ------------------------------------------------------------------ */

static V_ELE *g_jA     = NULL, *g_jV = NULL;
static double *g_jEval = NULL;
static size_t g_jCap   = 0;

static void jacobiStaged(V_ELE *dA, int n, double *dEval, gpuStream_t stream)
{
  size_t nn = (size_t)n * (size_t)n;
  if (nn > g_jCap) {
    free(g_jA);
    free(g_jV);
    free(g_jEval);
    g_jA    = (V_ELE *)malloc(nn * sizeof(V_ELE));
    g_jV    = (V_ELE *)malloc(nn * sizeof(V_ELE));
    g_jEval = (double *)malloc(nn * sizeof(double)); /* >= n */
    g_jCap  = nn;
  }
  GPU_CHECK_CALL(gpuMemcpyAsync(g_jA, dA, nn * sizeof(V_ELE), gpuMemcpyDeviceToHost, stream));
  GPU_CHECK_CALL(gpuStreamSynchronize(stream));
  jacobiEigen(g_jA, n, g_jEval, g_jV);
  /* evec row-major -> conjugated rows, the cuSOLVER layout */
  for (int k = 0; k < n; k++) {
    for (int i = 0; i < n; i++) {
      g_jA[(size_t)k * n + i] = VCONJ(g_jV[(size_t)i * n + k]);
    }
  }
  GPU_CHECK_CALL(gpuMemcpyAsync(dA, g_jA, nn * sizeof(V_ELE), gpuMemcpyHostToDevice, stream));
  GPU_CHECK_CALL(gpuMemcpyAsync(
      dEval, g_jEval, (size_t)n * sizeof(double), gpuMemcpyHostToDevice, stream));
  /* g_jA / g_jEval are pageable and reused by the next call */
  GPU_CHECK_CALL(gpuStreamSynchronize(stream));
}

/* ------------------------------------------------------------------ */
/*  Entry points                                                       */
/* ------------------------------------------------------------------ */

void gpuDenseEigenDevice(V_ELE *dA, int n, double *dEval, gpuStream_t stream)
{
  if (n <= 0) {
    return;
  }
  NVTX_RANGE_PUSH_C("denseEigen", NVTX_C_RR);
#if EIG_HAVE_CUSOLVER
  if (useCusolver()) {
    cusolverEigen(dA, n, dEval, stream);
    NVTX_RANGE_POP();
    return;
  }
#endif
  jacobiStaged(dA, n, dEval, stream);
  NVTX_RANGE_POP();
}

void gpuDenseEigenCheck(void)
{
#if EIG_HAVE_CUSOLVER
  if (g_dBad == NULL) {
    return;
  }
  int bad = 0;
  GPU_CHECK_CALL(gpuMemcpy(&bad, g_dBad, sizeof(int), gpuMemcpyDeviceToHost));
  if (bad != 0) {
    fprintf(stderr, "cusolverDnXsyevd failed: info=%d\n", bad);
    exit(EXIT_FAILURE);
  }
#endif
}

/* Host wrapper state (micro-benchmark / tests only). */
static gpuStream_t g_hStream = NULL;
static V_ELE *g_hdA = NULL, *g_hdV = NULL;
static double *g_hdEval = NULL;
static int g_hCap       = 0;

extern "C" void gpuDenseEigen(V_ELE *a, int n, double *eval, V_ELE *evec)
{
  if (n <= 0) {
    return;
  }
  if (g_hStream == NULL) {
    GPU_CHECK_CALL(gpuStreamCreate(&g_hStream));
  }
  if (n > g_hCap) {
    if (g_hdA) {
      GPU_CHECK_CALL(gpuFree(g_hdA));
      GPU_CHECK_CALL(gpuFree(g_hdV));
      GPU_CHECK_CALL(gpuFree(g_hdEval));
    }
    size_t nn = (size_t)n * (size_t)n;
    GPU_CHECK_CALL(gpuMalloc((void **)&g_hdA, nn * sizeof(V_ELE)));
    GPU_CHECK_CALL(gpuMalloc((void **)&g_hdV, nn * sizeof(V_ELE)));
    GPU_CHECK_CALL(gpuMalloc((void **)&g_hdEval, (size_t)n * sizeof(double)));
    g_hCap = n;
  }
  size_t bytes = (size_t)n * (size_t)n * sizeof(V_ELE);
  GPU_CHECK_CALL(gpuMemcpyAsync(g_hdA, a, bytes, gpuMemcpyHostToDevice, g_hStream));
  gpuDenseEigenDevice(g_hdA, n, g_hdEval, g_hStream);
  launchEigRowsToEvec(n, g_hdA, g_hdV, g_hStream);
  GPU_CHECK_CALL(gpuMemcpyAsync(evec, g_hdV, bytes, gpuMemcpyDeviceToHost, g_hStream));
  GPU_CHECK_CALL(gpuMemcpyAsync(
      eval, g_hdEval, (size_t)n * sizeof(double), gpuMemcpyDeviceToHost, g_hStream));
  GPU_CHECK_CALL(gpuStreamSynchronize(g_hStream));
  gpuDenseEigenCheck();
}

extern "C" void gpuDenseEigenFree(void)
{
#if EIG_HAVE_CUSOLVER
  cusolverFree();
#endif
  if (g_hdA) {
    GPU_CHECK_CALL(gpuFree(g_hdA));
    GPU_CHECK_CALL(gpuFree(g_hdV));
    GPU_CHECK_CALL(gpuFree(g_hdEval));
  }
  g_hdA    = NULL;
  g_hdV    = NULL;
  g_hdEval = NULL;
  g_hCap   = 0;
  if (g_hStream) {
    GPU_CHECK_CALL(gpuStreamDestroy(g_hStream));
  }
  g_hStream = NULL;
  free(g_jA);
  free(g_jV);
  free(g_jEval);
  g_jA    = NULL;
  g_jV    = NULL;
  g_jEval = NULL;
  g_jCap  = 0;
}
