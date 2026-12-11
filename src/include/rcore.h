#ifndef RCORE_HEADER
#define RCORE_HEADER

#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Applic.h>
#include <R_ext/Lapack.h>
#include <R_ext/Linpack.h>
#include <stdbool.h>

/* whether an argument is literally TRUE, same as identical(x, TRUE). */
#define isTRUE(x) \
  ((TYPEOF(x) == LGLSXP) && (length(x) == 1) && (LOGICAL(x)[0] == TRUE))
#define INT(x) INTEGER(x)[0]
#define NUM(x) REAL(x)[0]
/* the label of the i-th node, from a character vector of node labels. */
#define LABEL(labels, i) CHAR(STRING_ELT(labels, i))
/* column-major (CMC) coordinates of the cell (i, j) of a matrix. */
#define CMC(i, j, nrow) ((i) + (j) * (nrow))

#endif
