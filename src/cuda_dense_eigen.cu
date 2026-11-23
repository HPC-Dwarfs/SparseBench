/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */

/*
 * cuSOLVER replacement for jacobiEigen on the ChebFD GPU path (built only
 * with CHEB_EIGEN=CUSOLVER). Host in / host out so it drops into both call
 * sites unchanged: the m x m Gram matrix of chebOrthoCholQR2 and the
 * Rayleigh-Ritz matrix H.
 *
 * Layout: a is row-major Hermitian. Read column-major it is A^T = conj(A),
 * which has the same eigenvalues and eigenvectors conj(v). syevd returns
 * them column-major, Vc[i + k*n] = conj(v_k[i]); the row-major evec wants
 * evec[i*n + k] = v_k[i] = conj(Vc[k*n + i]): one transpose-conjugate
 * kernel on the device. For real types the conjugate is a no-op.
 */
#if defined(CHEB_EIGEN_CUSOLVER) && defined(RUNTIME_BACKEND_IS_CUDA)

#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <stdio.h>
#include <stdlib.h>

#include "denseEigen.h"
#include "gpu_backend.h"
#include "nvtx_marker.h"

#if defined(USE_COMPLEX)
#if PRECISION == 1
#define EIG_TYPE_A CUDA_C_32F
#define EIG_TYPE_W CUDA_R_32F
typedef float eigW_t;
#else
#define EIG_TYPE_A CUDA_C_64F
#define EIG_TYPE_W CUDA_R_64F
typedef double eigW_t;
#endif
__device__ __forceinline__ V_ELE eigConj(V_ELE x) { return thrust::conj(x); }
#else
#if PRECISION == 1
#define EIG_TYPE_A CUDA_R_32F
#define EIG_TYPE_W CUDA_R_32F
typedef float eigW_t;
#else
#define EIG_TYPE_A CUDA_R_64F
#define EIG_TYPE_W CUDA_R_64F
typedef double eigW_t;
#endif
__device__ __forceinline__ V_ELE eigConj(V_ELE x) { return x; }
#endif

#define CUSOLVER_CHECK(call)                                                   \
  do {                                                                         \
    cusolverStatus_t st_ = (call);                                             \
    if (st_ != CUSOLVER_STATUS_SUCCESS) {                                      \
      fprintf(stderr, "cuSOLVER error %d at %s:%d\n", (int)st_, __FILE__, __LINE__); \
      exit(EXIT_FAILURE);                                                      \
    }                                                                          \
  } while (0)

/* Persistent state, grown on demand: the solver is called twice per ChebFD
 * iteration with m <= NS, so after the first call nothing is reallocated. */
static cusolverDnHandle_t g_handle = NULL;
static cusolverDnParams_t g_params = NULL;
static cudaStream_t g_stream       = NULL;
static int g_cap                   = 0;    /* n the matrix buffers hold */
static V_ELE *g_dA                 = NULL; /* n x n, eigenvectors on exit */
static V_ELE *g_dV                 = NULL; /* n x n, row-major evec */
static eigW_t *g_dW                = NULL; /* n eigenvalues */
static eigW_t *g_hW                = NULL; /* pinned host copy */
static int *g_dInfo                = NULL;
static void *g_dWork               = NULL;
static size_t g_dWorkCap           = 0;
static void *g_hWork               = NULL;
static size_t g_hWorkCap           = 0;

__global__ void kernel_transpose_conj(int n, const V_ELE *__restrict__ in, V_ELE *__restrict__ out)
{
  __shared__ V_ELE tile[32][33];
  int x = blockIdx.x * 32 + threadIdx.x;
  int y = blockIdx.y * 32 + threadIdx.y;
  for (int j = 0; j < 32; j += 8) {
    if (x < n && y + j < n) {
      tile[threadIdx.y + j][threadIdx.x] = in[(size_t)(y + j) * n + x];
    }
  }
  __syncthreads();
  x = blockIdx.y * 32 + threadIdx.x;
  y = blockIdx.x * 32 + threadIdx.y;
  for (int j = 0; j < 32; j += 8) {
    if (x < n && y + j < n) {
      out[(size_t)(y + j) * n + x] = eigConj(tile[threadIdx.x][threadIdx.y + j]);
    }
  }
}

static void ensureCapacity(int n)
{
  if (g_handle == NULL) {
    CUSOLVER_CHECK(cusolverDnCreate(&g_handle));
    CUSOLVER_CHECK(cusolverDnCreateParams(&g_params));
    GPU_CHECK_CALL(cudaStreamCreateWithFlags(&g_stream, cudaStreamNonBlocking));
    CUSOLVER_CHECK(cusolverDnSetStream(g_handle, g_stream));
    GPU_CHECK_CALL(cudaMalloc((void **)&g_dInfo, sizeof(int)));
  }
  if (n > g_cap) {
    if (g_dA) {
      GPU_CHECK_CALL(cudaFree(g_dA));
      GPU_CHECK_CALL(cudaFree(g_dV));
      GPU_CHECK_CALL(cudaFree(g_dW));
      GPU_CHECK_CALL(cudaFreeHost(g_hW));
    }
    size_t nn = (size_t)n * n;
    GPU_CHECK_CALL(cudaMalloc((void **)&g_dA, nn * sizeof(V_ELE)));
    GPU_CHECK_CALL(cudaMalloc((void **)&g_dV, nn * sizeof(V_ELE)));
    GPU_CHECK_CALL(cudaMalloc((void **)&g_dW, (size_t)n * sizeof(eigW_t)));
    GPU_CHECK_CALL(cudaMallocHost((void **)&g_hW, (size_t)n * sizeof(eigW_t)));
    g_cap = n;
  }
}

extern "C" void gpuDenseEigen(V_ELE *a, int n, double *eval, V_ELE *evec)
{
  if (n <= 0) {
    return;
  }
  NVTX_RANGE_PUSH_C("denseEigen.cusolver", NVTX_C_RR);
  ensureCapacity(n);
  size_t bytes = (size_t)n * n * sizeof(V_ELE);

  GPU_CHECK_CALL(cudaMemcpyAsync(g_dA, a, bytes, cudaMemcpyHostToDevice, g_stream));

  size_t dWork = 0, hWork = 0;
  CUSOLVER_CHECK(cusolverDnXsyevd_bufferSize(g_handle,
      g_params,
      CUSOLVER_EIG_MODE_VECTOR,
      CUBLAS_FILL_MODE_LOWER,
      (int64_t)n,
      EIG_TYPE_A,
      g_dA,
      (int64_t)n,
      EIG_TYPE_W,
      g_dW,
      EIG_TYPE_A,
      &dWork,
      &hWork));
  if (dWork > g_dWorkCap) {
    if (g_dWork) {
      GPU_CHECK_CALL(cudaFree(g_dWork));
    }
    GPU_CHECK_CALL(cudaMalloc(&g_dWork, dWork));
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
      g_dA,
      (int64_t)n,
      EIG_TYPE_W,
      g_dW,
      EIG_TYPE_A,
      g_dWork,
      dWork,
      g_hWork,
      hWork,
      g_dInfo));

  dim3 tb(32, 8);
  dim3 grid((n + 31) / 32, (n + 31) / 32);
  kernel_transpose_conj<<<grid, tb, 0, g_stream>>>(n, g_dA, g_dV);
  GPU_CHECK_LAUNCH();

  int info = 0;
  GPU_CHECK_CALL(cudaMemcpyAsync(evec, g_dV, bytes, cudaMemcpyDeviceToHost, g_stream));
  GPU_CHECK_CALL(cudaMemcpyAsync(
      g_hW, g_dW, (size_t)n * sizeof(eigW_t), cudaMemcpyDeviceToHost, g_stream));
  GPU_CHECK_CALL(cudaMemcpyAsync(&info, g_dInfo, sizeof(int), cudaMemcpyDeviceToHost, g_stream));
  GPU_CHECK_CALL(cudaStreamSynchronize(g_stream));
  if (info != 0) {
    fprintf(stderr, "cusolverDnXsyevd failed: info=%d (n=%d)\n", info, n);
    exit(EXIT_FAILURE);
  }
  for (int k = 0; k < n; k++) {
    eval[k] = (double)g_hW[k];
  }
  NVTX_RANGE_POP();
}

extern "C" void gpuDenseEigenFree(void)
{
  if (g_handle == NULL) {
    return;
  }
  cudaFree(g_dA);
  cudaFree(g_dV);
  cudaFree(g_dW);
  cudaFreeHost(g_hW);
  cudaFree(g_dInfo);
  cudaFree(g_dWork);
  free(g_hWork);
  cusolverDnDestroyParams(g_params);
  cusolverDnDestroy(g_handle);
  cudaStreamDestroy(g_stream);
  g_handle = NULL;
  g_params = NULL;
  g_stream = NULL;
  g_cap    = 0;
  g_dA = g_dV = NULL;
  g_dW = g_hW = NULL;
  g_dInfo     = NULL;
  g_dWork     = NULL;
  g_dWorkCap  = 0;
  g_hWork     = NULL;
  g_hWorkCap  = 0;
}

#endif /* CHEB_EIGEN_CUSOLVER && RUNTIME_BACKEND_IS_CUDA */
