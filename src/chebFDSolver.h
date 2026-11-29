/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */
#ifndef __CHEBFDSOLVER_H_
#define __CHEBFDSOLVER_H_

#include "chebFilter.h"
#include "comm.h"
#include "matrix.h"
#include "parameter.h"

extern int solveChebFD(CommType *comm, Parameter *param, Matrix *A);

// Gershgorin estimate of the spectrum bounds [a,b] of A.
extern void gershgorinBounds(CommType *comm, Matrix *A, double *a_out, double *b_out);

// Internal ChebFD steps (Alg. 3.1 in the paper), exposed from chebFDSolver.c
// for unit tests only; not part of the stable API.

// Step 5 (Fig. 6): Y <- p(H)Y via the Chebyshev recurrence; U/W are scratch
// blocks shaped like Y on entry (see allocChebData).
extern void applyFilter(Matrix *A, ChebFilter *f, DMatrix *X, DMatrix *U, DMatrix *W);

#if defined(RUNTIME_BACKEND_IS_CUDA) || defined(RUNTIME_BACKEND_IS_HIP)
// GPU only, Step 6 on a streamed search space: rank-revealing SVQB
// (Y <- Y D V diag(lambda^-1/2) from the eigenpairs of the diagonally scaled
// Gram matrix D Y^H Y D, D = diag(Y^H Y)^-1/2; directions with relative
// singular value < tol dropped), `passes` times
// (2 = CGS2-level orthogonality). Y is the pinned host block at stride nc; on return it is
// repacked to stride m. G / eval / evec are nc*nc / nc / nc*nc host scratch.
struct GpuVectorStream;
extern int chebOrthoCholQR2(struct GpuVectorStream *vs,
    V_ELE *Y,
    int nc,
    double tol,
    V_ELE *G,
    double *eval,
    V_ELE *evec,
    int passes);
#endif

// Step 6: rank-revealing CGS2 of the nr x nc row-major block e; a column is
// kept when its norm after projection is >= tol times its norm before
// (relative). Returns the accepted rank m <= nc and compacts/repacks columns
// in place.
extern int orthoMGS(CG_UINT nr, V_ELE *e, int nc, double tol);

// Step 7 (inner): H = Y^H AY, written exactly Hermitian; shared by the
// host and device paths (see kernel_dispatch.h).
extern void gramYtAY(CG_UINT nr, int m, const V_ELE *Ye, const V_ELE *AYe, V_ELE *H);

// Step 7: Rayleigh-Ritz projection H = Y^H A Y (m x m) and its eigenpairs.
extern void rayleighRitz(Matrix *A,
    DMatrix *Y,
    DMatrix *AY,
    int m,
    CG_UINT nr,
    V_ELE *H,
    double *eval,
    V_ELE *evec);

// Step 8: residual avbuf = AY*evec[:,k] - evalk*(Y*evec[:,k]); evk is
// length-m scratch.
extern void computeRitzResidual(DMatrix *Y,
    DMatrix *AY,
    int m,
    CG_UINT nr,
    double evalk,
    V_ELE *evec,
    int k,
    V_ELE *evk,
    V_ELE *avbuf);

// Step 8: ghost test. rej / prevRej hold the sorted residual norms of the
// in-interval Ritz pairs rejected (> sqrt(eps)) in this and the previous
// iteration; returns 1 when the counts match and no residual fell below
// minRatio times its previous value (i.e. the rejected pairs are ghosts,
// not slowly converging targets).
extern int chebGhostsSettled(
    const double *rej, int nrej, const double *prevRej, int nprev, double minRatio);

// Step 8: 2-norm of a length-nr residual vector.
extern double residualNorm(CG_UINT nr, V_ELE *avbuf);

// Centralized work buffers so nothing is allocated during the iterations.
// Y and AY are pinned host blocks (allocateHost): on GPU builds they are
// streamed through the device (cuda_vector_stream.cu), the CPU build works
// on them directly. u / w / avbuf / evk serve the host recurrence and the
// unit tests only; the GPU solver keeps its recurrence scratch on the device.
typedef struct {
  DMatrix Y;    // search vectors block (vecRows x NS)
  DMatrix AY;   // A*Y block (vecRows x NS)
  DMatrix u;    // block scratch (host recurrence)
  DMatrix w;    // block scratch (host recurrence)
  V_ELE *avbuf; // residual of a single Ritz pair (nr)
  V_ELE *evk;   // contiguous gather of one eigenvector column of evec (NS)
  V_ELE *H;     // Rayleigh-Ritz projection (NS x NS, Hermitian)
  double *eval;
  V_ELE *evec;     // Ritz vectors (NS x NS, as produced by jacobiEigen)
  double *accEval; // accepted (converged) in-interval eigenvalues (NS)
  int *sel;        // in-interval Ritz pair indices of the current iteration (NS)
  double *res2;    // their squared residual norms (NS)
  double *rej;     // residuals of rejected in-interval pairs, sorted (NS)
  double *prevRej; // the same for the previous iteration (NS)
} ChebData;

extern void allocChebData(ChebData *d, Matrix *m, int NS);
extern void freeChebData(ChebData *d);

#endif // __CHEBFDSOLVER_H_
