/* Copyright (C) NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of SparseBench.
 * Use of this source code is governed by a MIT style
 * license that can be found in the LICENSE file. */
#include "denseEigen.h"

#include <stdlib.h>
#include <string.h>

#include "denseJacobi.h"

#ifdef CHEB_EIGEN_CUSOLVER
/* -1 unresolved, 0 jacobi, 1 cusolver. Resolved once from the environment. */
static int g_useCusolver = -1;

static int useCusolver(void)
{
  if (g_useCusolver < 0) {
    const char *s = getenv("SPARSEBENCH_EIGEN");
    g_useCusolver = !(s != NULL && strcmp(s, "jacobi") == 0);
  }
  return g_useCusolver;
}
#endif

void denseEigen(V_ELE *a, int n, double *eval, V_ELE *evec)
{
#ifdef CHEB_EIGEN_CUSOLVER
  if (useCusolver()) {
    gpuDenseEigen(a, n, eval, evec);
    return;
  }
#endif
  jacobiEigen(a, n, eval, evec);
}

const char *denseEigenName(void)
{
#ifdef CHEB_EIGEN_CUSOLVER
  if (useCusolver()) {
    return "cusolver";
  }
#endif
  return "jacobi";
}

void denseEigenFree(void)
{
#ifdef CHEB_EIGEN_CUSOLVER
  gpuDenseEigenFree();
#endif
}
