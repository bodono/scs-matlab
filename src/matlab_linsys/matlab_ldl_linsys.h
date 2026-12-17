#ifndef MATLAB_LDL_LINSYS_H_GUARD
#define MATLAB_LDL_LINSYS_H_GUARD

#ifdef __cplusplus
extern "C" {
#endif

#include "csparse.h"
#include "glbopts.h"
#include "linsys.h"
#include "scs_matrix.h"

#include "mex.h"
#include "matrix.h"

struct SCS_LIN_SYS_WORK {
  scs_int m, n;
  ScsMatrix *kkt;        /* KKT matrix in CSC format (upper triangular) */
  scs_int *diag_r_idxs;  /* indices of R diagonal entries in kkt->x */
  scs_float *diag_p;     /* diagonal of P (objective matrix) */

  /* Cached LDL factors from MATLAB's ldl() */
  ScsMatrix *L;          /* Lower triangular L factor (unit diagonal NOT stored) */
  scs_float *D_diag;     /* Main diagonal of D, length n+m */
  scs_float *D_sub;      /* Sub-diagonal of D, length n+m-1 (for 2x2 blocks) */
  scs_int *perm;         /* Fill-reducing permutation (0-indexed) */
  scs_float *bp;         /* Workspace for permuted RHS */

  scs_int factorizations;

  /* the warm start, refinement and residual of scs_solve_lin_sys (SCS 3.4.0
   * linsys.h), with SCS's products (scs/linsys/scs_matrix.h) */
  ScsLinSysShared sh;
};

#ifdef __cplusplus
}
#endif
#endif
