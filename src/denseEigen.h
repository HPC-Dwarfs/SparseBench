/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */
#ifndef __DENSEEIGEN_H_
#define __DENSEEIGEN_H_

#include "vtype.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Dense Hermitian eigensolver behind the ChebFD GPU path, same contract as
 * jacobiEigen: a is n x n row-major (destroyed), eval ascending, evec n x n
 * row-major with evec[:,k] pairing with eval[k].
 *
 * Built with CHEB_EIGEN=CUSOLVER (defines CHEB_EIGEN_CUSOLVER) this runs
 * cusolverDnXsyevd on the device; the environment variable
 * SPARSEBENCH_EIGEN=jacobi falls back to jacobiEigen at runtime, so one
 * binary can A/B both solvers. Otherwise it is jacobiEigen. */
void denseEigen(V_ELE *a, int n, double *eval, V_ELE *evec);

/* Name of the solver denseEigen dispatches to ("jacobi" or "cusolver"). */
const char *denseEigenName(void);

/* Releases the cuSOLVER handle and device workspace (no-op otherwise). */
void denseEigenFree(void);

#ifdef CHEB_EIGEN_CUSOLVER
void gpuDenseEigen(V_ELE *a, int n, double *eval, V_ELE *evec);
void gpuDenseEigenFree(void);
#endif

#ifdef __cplusplus
}
#endif

#endif // __DENSEEIGEN_H_
