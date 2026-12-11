#include "../include/rcore.h"
#include "../minimal/common.h"
#include "allocations.h"
#include "moments.h"

/* compute the sum of the squared errors. */
double c_sse(double *data, double mean, int nrow) {

int i = 0;
long double nvar = 0;

  for (i = 0; i < nrow; i++)
    nvar += (data[i] - mean) * (data[i] - mean);

  return (double)nvar;

}/*C_SSE*/

/* compute the mean. */
double c_mean(double *data, int nrow) {

int i = 0;
long double mean = 0;

  for (i = 0; i < nrow; i++)
    mean += data[i];
  mean /= nrow;

  return (double)mean;

}/*C_MEAN*/

/* compute a vector of means from a set of variables. */
void c_meanvec(double **data, double *mean, int nrow, int ncol, int first) {

int i = 0, j = 0;
long double sum = 0;

  for (i = first; i < ncol; i++) {

    for (j = 0, sum = 0; j < nrow; j++)
      sum += data[i][j];

    mean[i] = sum / nrow;

  }/*FOR*/

}/*C_MEANVEC*/

/* compute a vector of sums of squared errors from a set of variables. */
void c_ssevec(double **data, double *sse, double *means, int nrow, int ncol,
    int first) {

int i = 0, j = 0;
long double sum = 0;

  for (i = first; i < ncol; i++) {

    for (sum = 0, j = 0; j < nrow; j++)
      sum += (data[i][j] - means[i]) * (data[i][j] - means[i]);

    sse[i] = sum;

  }/*FOR*/

}/*C_SSEVEC*/

/* compute a single standard deviation. */
void c_sd(double *xx, int nobs, int p, double mean, double *sd) {

  if (nobs == 0)
    *sd = NA_REAL;
  else if (nobs <= p)
    *sd = 0;
  else
    *sd = sqrt(c_sse(xx, mean, nobs) / (nobs - p));

}/*C_SD*/

/* compute one standard deviation per stratum, skipping incomplete cases. */
void c_cgsd(double *xx, int *z, int *nz, int nobs, int nstrata, int p,
    long double *means, double *sd) {

int i = 0, s = 0, *nnz = NULL;
long double *ssr = NULL, *mm = NULL;

  /* allocate the accumulators. */
  ssr = Calloc1D(nstrata, sizeof(long double));

  /* use the per-stratum sample sizes and means if provided... */
  nnz = nz ? nz : Calloc1D(nstrata, sizeof(int));
  mm = means ? means : Calloc1D(nstrata, sizeof(long double));

  /* ... and compute those that are not, in a single pass. */
  if (!nz || !means) {

    for (i = 0; i < nobs; i++) {

      if ((z[i] == NA_INTEGER) || ISNAN(xx[i]))
        continue;

      s = z[i] - 1;
      if (!nz)
        nnz[s]++;
      if (!means)
        mm[s] += xx[i];

    }/*FOR*/

    if (!means)
      for (i = 0; i < nstrata; i++)
        if (nnz[i] != 0)
          mm[i] /= nnz[i];

  }/*THEN*/

  /* compute the per-stratum sum of the squared residuals. */
  for (i = 0; i < nobs; i++) {

    if ((z[i] == NA_INTEGER) || ISNAN(xx[i]))
      continue;

    s = z[i] - 1;
    ssr[s] += (xx[i] - mm[s]) * (xx[i] - mm[s]);

  }/*FOR*/

  /* compute the standard deviations appropriately. */
  for (i = 0; i < nstrata; i++) {

    if (nnz[i] == 0)
      sd[i] = NA_REAL;
    else if (nnz[i] <= p)
      sd[i] = 0;
    else
      sd[i] = sqrt(ssr[i] / (nnz[i] - p));

  }/*FOR*/

  if (!nz)
    Free1D(nnz);
  if (!means)
    Free1D(mm);
  Free1D(ssr);

}/*C_CGSD*/

/* compute one or more standard deviations, possibly with strata. */
SEXP cgsd(SEXP x, SEXP strata, SEXP nparams) {

int nstrata = 0, nobs = length(x), *z = NULL;
double mean = 0, *xx = REAL(x);
SEXP sd;

  if (strata == R_NilValue) {

    PROTECT(sd = allocVector(REALSXP, 1));
    mean = c_mean(xx, nobs);
    c_sd(xx, nobs, INT(nparams), mean, REAL(sd));

  }/*THEN*/
  else {

    nstrata = NLEVELS(strata);
    z = INTEGER(strata);
    PROTECT(sd = allocVector(REALSXP, nstrata));

    c_cgsd(xx, z, NULL, nobs, nstrata, INT(nparams), NULL, REAL(sd));

  }/*ELSE*/

  UNPROTECT(1);

  return sd;

}/*CGSD*/

