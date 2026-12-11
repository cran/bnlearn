#include "../../include/rcore.h"
#include "../../minimal/common.h"
#include "../../minimal/strings.h"

/* faster rbind() implementation for arc sets. */
SEXP arcs_rbind(SEXP matrix1, SEXP matrix2, SEXP reverse2) {

int i = 0, j = 0, m1 = length(matrix1)/2, m2 = length(matrix2)/2, n = m1 + m2;
bool rev = isTRUE(reverse2);
SEXP res;

  /* allocate the return value. */
  PROTECT(res = allocMatrix(STRSXP, n, 2));
  /* set the column names. */
  setDimNames(res, R_NilValue, mkStringVec(2, "from", "to"));

  /* copy the elements of the first matrix. */
  for (i = 0; i < m1; i++)
    for (j = 0; j < 2; j++)
      SET_STRING_ELT(res, CMC(i, j, n), STRING_ELT(matrix1, CMC(i, j, m1)));

  /* copy the second matrix, reversing its columns if needed. */
  for (i = 0; i < m2; i++)
    for (j = 0; j < 2; j++)
      SET_STRING_ELT(res, CMC(i + m1, j, n),
        STRING_ELT(matrix2, CMC(i, rev ? 1 - j : j, m2)));

  UNPROTECT(1);

  return res;

}/*ARCS_RBIND*/

