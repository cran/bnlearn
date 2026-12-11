#include "../../include/rcore.h"
#include "../tests.h"

/* unconditional or conditional independence tests, depending on the
 * conditioning set. */
SEXP indep_test(SEXP x, SEXP y, SEXP sx, SEXP data, SEXP test, SEXP alpha,
    SEXP extra_args, SEXP learning, SEXP debug) {

  /* without both nodes, return a zero-length numeric vector. */
  if (length(x) == 0 || length(y) == 0)
    return allocVector(REALSXP, 0);

  /* an empty conditioning set means an unconditional test. */
  if (length(sx) == 0 || sx == R_NilValue)
    return utest(x, y, data, test, alpha, extra_args, learning, debug);
  else
    return ctest(x, y, sx, data, test, alpha, extra_args, learning, debug);

}/*INDEP_TEST*/
