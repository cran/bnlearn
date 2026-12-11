#include "../include/rcore.h"
#include "../minimal/common.h"
#include "allocations.h"
#include "sets.h"

/* populate the first subset (in lexicographic order). */
void first_subset(int *work, int n, int offset) {

  for (int i = 0; i < n; i++)
    work[i] = i + offset;

}/*FIRST_SUBSET*/

/* get the next subset (in lexicographic order). */
int next_subset(int *work, int n, int max, int offset) {

int i = 0, j = 0;

  /* this is the last possible subset, nothing to do. */
  if (work[0] - offset == max - n)
    return FALSE;

  if (work[n - 1] - offset < max - 1) {

    /* increment the last element of the subset. */
    work[n - 1]++;

  }/*THEN*/
  else {

    for (i = n - 1; i >= 0; i--) {

      /* find the rightmost element that can be incremented... */
      if (work[i - 1] < work[i] - 1) {

        /* ... increment it... */
        work[i - 1]++;

        /* ... and reset the ones after it. */
        for (j = i - 1; j < n - 1; j++)
          work[j + 1] = work[j] + 1;

        break;

      }/*THEN*/

    }/*FOR*/

  }/*ELSE*/

  return TRUE;

}/*NEXT_SUBSET*/

/* enumerate all subsets of a certain size (R interface). */
SEXP subsets(SEXP elems, SEXP size) {

int i = 0, k = 0, n = length(elems), r = INT(size), *id = NULL;
double nsub = choose(n, r);
SEXP result;

  /* after this it is safe to cast nsub to an integer. */
  if (nsub * r > INT_MAX)
    error("too many subsets of size %d.", r);

  /* allocate the scratch space and the return value. */
  id = Calloc1D(r, sizeof(int));
  PROTECT(result = allocMatrix(STRSXP, (int)nsub, r));

  /* iterate over subsets. */
  first_subset(id, r, 0);

  for (k = 0; k < nsub; k++) {

    for (i = 0; i < r; i++)
      SET_STRING_ELT(result, CMC(k, i, (int)nsub), STRING_ELT(elems, id[i]));

    next_subset(id, r, n, 0);

  }/*FOR*/

  Free1D(id);
  UNPROTECT(1);

  return result;

}/*SUBSETS*/

/* wrapper around the c_configurations() function for use in .Call(). */
SEXP configurations(SEXP parents, SEXP factor, SEXP all) {

  return c_configurations(parents, isTRUE(factor), isTRUE(all));

}/*CONFIGURATIONS*/

/* assign unique integer codes to the configurations of the factors. */
SEXP c_configurations(SEXP parents, int factor, int all_levels) {

int i = 0, *res = NULL, nlevels = 0;
int **columns = NULL, *levels = NULL;
int ncol = length(parents), nrow = length(VECTOR_ELT(parents, 0));
double nl = 1;
SEXP col, temp, result;

  /* check that the configurations fit in an integer, before allocating. */
  for (i = 0; i < ncol; i++)
    nl *= NLEVELS(VECTOR_ELT(parents, i));
  if (nl >= INT_MAX)
    error("attempting to create a factor with more than INT_MAX levels.");

  /* dereference the columns of the data frame. */
  columns = (int **) Calloc1D(ncol, sizeof(int *));
  levels = Calloc1D(ncol, sizeof(int));
  for (i = 0; i < ncol; i++) {

    col = VECTOR_ELT(parents, i);
    columns[i] = INTEGER(col);
    levels[i] = NLEVELS(col);

  }/*FOR*/

  /* compute the configurations. */
  PROTECT(temp = allocVector(INTSXP, nrow));
  c_fast_config(columns, nrow, ncol, levels, INTEGER(temp), &nlevels, 0);

  Free1D(columns);
  Free1D(levels);

  if (factor) {

    /* convert the configurations from an integer array to a factor. */
    if (all_levels)
      result = int2fac(temp, &nlevels);
    else
      result = int2fac(temp, NULL);

  }/*THEN*/
  else {

    /* keep the configurations, adding 1 for 1-based indexing in R. */
    result = temp;
    res = INTEGER(result);

    for (i = 0; i < length(result); i++)
      if (res[i] != NA_INTEGER)
        res[i]++;

  }/*ELSE*/

  UNPROTECT(1);

  return result;

}/*C_CONFIGURATIONS*/

/* map the configurations of discrete variables to 0-based integer codes. */
void c_fast_config(int **columns, int nrow, int ncol, int *levels,
    int *configurations, int *nlevels, int offset) {

int i = 0, j = 0, cfgmap = 0;
long long *cumlevels = NULL, nl = 1;

  /* compute the number of possible configurations, checking at each step that
   * it fits in an integer to prevent overflows. */
  for (j = 0; j < ncol; j++) {

    nl *= levels[j];

    if (nl >= INT_MAX)
      error("attempting to create a factor with more than INT_MAX levels.");

  }/*FOR*/

  /* create the cumulative products of the number of levels. */
  cumlevels = Calloc1D(ncol, sizeof(long long));

  /* set the first one to 1 ... */
  cumlevels[0] = 1;

  /* ... then compute the following ones. */
  for (j = 1; j < ncol; j++)
    cumlevels[j] = cumlevels[j - 1] * levels[j - 1];

  /* save the number of possible configurations, if requested. */
  if (nlevels)
    *nlevels = (int)nl;

  for (i = 0; i < nrow; i++) {

    /* reset the configuration mapping of the new row. */
    cfgmap = 0;

    for (j = 0; j < ncol; j++) {

      if (columns[j][i] == NA_INTEGER) {

        cfgmap = NA_INTEGER;
        break;

      }/*THEN*/
      else {

        cfgmap += (columns[j][i] - 1) * cumlevels[j];

      }/*ELSE*/

    }/*FOR*/

    /* save the configuration, applying the offset to non-NA values. */
    configurations[i] = cfgmap + offset * (cfgmap != NA_INTEGER);

  }/*FOR*/

  Free1D(cumlevels);

}/*C_FAST_CONFIG*/

