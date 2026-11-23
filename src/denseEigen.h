/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */
#ifndef __DENSEEIGEN_H_
#define __DENSEEIGEN_H_

/* Dense Hermitian eigensolver of the ChebFD GPU path (cuda_dense_eigen.cu).
 * GPU builds only.
 *
 * Backends: cusolverDnXsyevd on the device (CUDA builds with
 * CHEB_EIGEN=CUSOLVER, the NVCC default), or host cyclic Jacobi with the
 * matrix staged through the host (HIP, CHEB_EIGEN=JACOBI, or
 * SPARSEBENCH_EIGEN=jacobi at runtime, which lets one binary A/B both). */

#include "vtype.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Name of the active backend: "cusolver" or "jacobi". */
const char *gpuDenseEigenName(void);

/* Host in / host out with the jacobiEigen contract (a row-major n x n,
 * destroyed; eval ascending; evec row-major, evec[:,k] pairs with eval[k]).
 * Used by the micro-benchmark and tests; the solver stays on the device. */
void gpuDenseEigen(V_ELE *a, int n, double *eval, V_ELE *evec);

/* Releases the solver handle and workspaces. */
void gpuDenseEigenFree(void);

#ifdef __cplusplus
}

#include "gpu_backend.h"

/* Device in / device out, ordered on `stream`:
 *   dA   (in)  n x n row-major Hermitian (exactly Hermitian, as the Gram
 *              kernels write it);
 *   dA   (out) eigenvectors as conjugated rows: dA[k*n + i] = conj(v_k[i]),
 *              i.e. the column-major output of syevd on conj(A) read
 *              row-major (real types: plain v_k[i]);
 *   dEval(out) n eigenvalues, ascending.
 * The solver status is checked at the next gpuDenseEigenCheck(). */
void gpuDenseEigenDevice(V_ELE *dA, int n, double *dEval, gpuStream_t stream);

/* Aborts if a gpuDenseEigenDevice call since the last check failed. Call
 * only after `stream` has been synchronized. */
void gpuDenseEigenCheck(void);

/* out (n x n row-major evec, out[i*n + k] = v_k[i]) from the conjugated-rows
 * layout above. Async on `stream`. */
void launchEigRowsToEvec(int n, const V_ELE *in, V_ELE *out, gpuStream_t stream);
#endif

#endif // __DENSEEIGEN_H_
