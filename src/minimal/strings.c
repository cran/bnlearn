#include "../include/rcore.h"

/* setdiff() for two vectors of character strings. */
SEXP string_setdiff(SEXP large, SEXP small) {

int i = 0, k = 0, *t = NULL, nl = length(large), ndiff = 0;
SEXP try, diff;

  /* match the elements of the larger set against the smaller set. */
  PROTECT(try = match(small, large, 0));
  t = INTEGER(try);

  /* count the elements of the larger set that are not in the smaller one. */
  for (i = 0; i < nl; i++)
    if (t[i] == 0)
      ndiff++;

  /* allocate the return value and copy them. */
  PROTECT(diff = allocVector(STRSXP, ndiff));
  for (i = 0, k = 0; i < nl; i++)
    if (t[i] == 0)
      SET_STRING_ELT(diff, k++, STRING_ELT(large, i));

  UNPROTECT(2);

  return diff;

}/*STRING_SETDIFF*/

/* variadic version of mkString(). */
SEXP mkStringVec(int n, ...) {

va_list strings;
int i = 0;
SEXP vec;

  PROTECT(vec = allocVector(STRSXP, n));
  va_start(strings, n);
  for (i = 0; i < n; i++)
    SET_STRING_ELT(vec, i, mkChar(va_arg(strings, const char *)));
  va_end(strings);
  UNPROTECT(1);

  return vec;

}/*MKSTRINGVEC*/
