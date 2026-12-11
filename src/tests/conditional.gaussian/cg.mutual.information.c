#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/sets.h"
#include "../../scores/scores.h"
#include "../../tests/tests.h"

/* unconditional mutual information, optionally skipping incomplete cases. */
double c_micg(double *yy, int *xx, int llx, int num, double *df,
    int *ncomplete, bool missing) {

int i = 0, nc = 0, *ni = NULL;
double lognum = 0, logden = 0, res = 0, ym = 0, ysd = 0;
double *mu = NULL, *sd = NULL;
long double sum = 0, sse = 0;

  mu = Calloc1D(llx, sizeof(double));
  sd = Calloc1D(llx, sizeof(double));
  ni = Calloc1D(llx, sizeof(int));

  /* marginal and per-level means and counts. */
  for (i = 0; i < num; i++) {

    if (missing && (ISNAN(yy[i]) || (xx[i] == NA_INTEGER)))
      continue;

    sum += yy[i];
    mu[xx[i] - 1] += yy[i];
    ni[xx[i] - 1]++;
    nc++;

  }/*FOR*/

  /* with no complete data points, or just one, return independence. */
  if (nc <= 1)
    goto free_and_return;

  ym = (double)(sum / nc);
  for (i = 0; i < llx; i++)
    mu[i] /= ni[i];

  /* marginal and per-level variances (matching c_sse() on complete data). */
  for (i = 0; i < num; i++) {

    if (missing && (ISNAN(yy[i]) || (xx[i] == NA_INTEGER)))
      continue;

    sse += (yy[i] - ym) * (yy[i] - ym);
    sd[xx[i] - 1] += (yy[i] - mu[xx[i] - 1]) * (yy[i] - mu[xx[i] - 1]);

  }/*FOR*/

  ysd = sqrt((double)sse / (nc - 1));
  for (i = 0; i < llx; i++) {

    if (ni[i] == 0)
      sd[i] = NA_REAL;
    else if (ni[i] == 1)
      sd[i] = 0;
    else
      sd[i] = sqrt(sd[i] / (ni[i] - 1));

  }/*FOR*/

  /* the denominator (null) and numerator (alternative) log-likelihoods. */
  for (i = 0; i < num; i++) {

    if (missing && (ISNAN(yy[i]) || (xx[i] == NA_INTEGER)))
      continue;

    logden += dnorm(yy[i], ym, ysd, TRUE);
    lognum += dnorm(yy[i], mu[xx[i] - 1], sd[xx[i] - 1], TRUE);

  }/*FOR*/

  /* single-observation levels have zero variance: singular alternative. */
  res = (R_FINITE(logden) && R_FINITE(lognum)) ? (lognum - logden) / nc : 0;

free_and_return:
  if (ncomplete)
    *ncomplete = nc;

  /* one mean and one variance for each level, minus those under the null. */
  if (df)
    *df = 2 * (llx - 1);

  Free1D(mu);
  Free1D(sd);
  Free1D(ni);

  return res;

}/*C_MICG*/

/* conditional mutual information, to be used in C code. */
double c_cmicg(double *yy, double **xx, int nx, int **zz, int nz, int *z0,
    int nz0, int *nlvls, int num, double *df) {

double logden = 0, lognum = 0;
int *z1 = NULL, nz1 = 0;

  /* zz must contain z0 (zz[0] is the added variable), or the statistic is
   * wrong and asymmetric. */

  if (!zz) {

    /* compute the denominator (model under the null). */
    logden = c_fast_ccgloglik(yy, xx + 1, nx - 1, num, z0, nz0);

    /* compute the numerator (model under the alternative). */
    lognum = c_fast_ccgloglik(yy, xx, nx, num, z0, nz0);

    /* one regression coefficient for each conditioning level (just one if they
     * are all continuous); no new standard errors. */
    if (df)
      *df = (nz0 == 0) ? 1 : nz0;

  }/*THEN*/
  else {

    /* compute the denominator (model under the null). */
    logden = c_fast_ccgloglik(yy, xx, nx, num, z0, nz0);

    /* compute the numerator (model under the alternative). */
    z1 = Calloc1D(num, sizeof(int));
    c_fast_config(zz, num, nz, nlvls, z1, &nz1, 1);
    lognum = c_fast_ccgloglik(yy, xx, nx, num, z1, nz1);
    Free1D(z1);

    /* a full regression for each additional configuration: llz * (ngp + 2)
     * under H0, (lly * llz) * (ngp + 2) under H1. */
    if (df)
      *df = (nlvls[0] - 1) * ((nz0 == 0) ? 1 : nz0) * (nx + 2);

  }/*ELSE*/

  /* if the null model is singular, so is the alternative: reject it. */
  return (R_FINITE(logden) && R_FINITE(lognum)) ? (lognum - logden) / num : 0;

}/*C_CMICG*/

/* mutual information between two discrete variables, given mixed ones. */
double c_cmicg_unroll(int *xx, int llx, int *yy, int lly, int *zz, int llz,
    double **gp, int ngp, double *df, int num) {

int i = 0, llz2 = 0, tlvls[2] = {0, 0};
int *tt[2] = {NULL, NULL}, *zz2 = NULL;
int *dcols[2] = {NULL, NULL}, dlvls[2] = {0, 0};
double logden = 0, lognum = 0;

  if (!zz) {

    /* no discrete conditioning variables: the configurations of 'yy' alone
     * go in the numerator. */
    zz2 = yy;
    llz2 = lly;

    /* remainder term: the mutual information test of xx and yy. */
    lognum = c_chisqtest(xx, llx, yy, lly, num, df, MI, FALSE);

  }/*THEN*/
  else {

    /* combine zz and yy to get the configurations for the denominator. */
    zz2 = Calloc1D(num, sizeof(int));
    tt[0] = yy;
    tt[1] = zz;
    tlvls[0] = lly;
    tlvls[1] = llz;
    c_fast_config(tt, num, 2, tlvls, zz2, &llz2, 1);

    /* remainder term: the mutual information test of xx and yy given zz. */
    lognum = c_cchisqtest(xx, llx, yy, lly, zz, llz, num, df, MI, FALSE);

  }/*ELSE*/

  /* chain rule over the continuous variables: I(xx; gp | yy, zz) against
   * I(xx; gp | zz), which must be nested for the statistic to be symmetric. */
  dcols[0] = xx;
  dcols[1] = zz2;
  dlvls[0] = llx;
  dlvls[1] = llz2;
  for (i = 0; i < ngp; i++)
    lognum += c_cmicg(gp[i], gp + i + 1, ngp - i - 1, dcols, 2, zz2, llz2,
                dlvls, num, NULL);

  dcols[1] = zz;
  dlvls[1] = llz;
  for (i = 0; i < ngp; i++)
    logden += c_cmicg(gp[i], gp + i + 1, ngp - i - 1, dcols, zz ? 2 : 1, zz,
                zz ? llz : 0, dlvls, num, NULL);

  if (zz)
    Free1D(zz2);

  /* degrees of freedom: discrete interaction, per continuous variable. */
  if (df)
    *df += ((llz < 1) ? 1 : llz) * (ngp * (ngp + 3) / 2) *
             (llx - 1) * (lly - 1);

  /* lognum and logden are already per-observation, return them directly. */
  return (R_FINITE(logden) && R_FINITE(lognum)) ? (lognum - logden) : 0;

}/*C_CMICG_UNROLL*/

