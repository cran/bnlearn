#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/correlation.h"
#include "../../core/covariance.matrix.h"
#include "../../core/data.table.h"
#include "../../core/moments.h"
#include "../../core/sets.h"
#include "../patterns.h"
#include "../tests.h"

/* print the outcome of a test against a discrete or mixed conditioning set. */
static void rrd_disc_message(meta m, const char *x, int offset, const char *y,
    double p, double alpha) {

  debug_test_outcome(x, y, m.names + offset, m.ncols - offset, p, alpha);

}/*RRD_DISC_MESSAGE*/

/* print the outcome of a test against a Gaussian conditioning set. */
static void rrd_gauss_message(tabular dt, int i, double p, double alpha) {

const char **cond = Calloc1D(dt.m.ncols, sizeof(char *));
int nc = 0;

  /* the conditioning set is every node but the tested one at position i. */
  for (int j = 1; j < dt.m.ncols; j++)
    if (j != i)
      cond[nc++] = dt.m.names[j];

  debug_test_outcome(dt.m.names[0], dt.m.names[i], cond, nc, p, alpha);

  Free1D(cond);

}/*RRD_GAUSS_MESSAGE*/

/* parametric tests for discrete variables. */
void rrd_discrete(tabular dtx, tabular dtz, test_e test, double *pvalue,
    double alpha, bool debugging) {

int i = 0, cur = 0, valid = dtz.m.ncols, lly = 0, llz = 0;
int *yptr = NULL, *zptr = NULL;
double statistic = 0, df = 0;
tabular sub = { 0 };

  /* allocate a second data table to hold the conditioning variables. */
  sub = empty_tabular(dtz.m.nobs, dtz.m.ncols, 0);
  /* allocate the parents' configurations. */
  zptr = Calloc1D(dtz.m.nobs, sizeof(int));

  for (i = 0; i < dtz.m.ncols; i++) {

    /* nothing to do once no candidate is left to test. */
    if (valid < 1)
      break;
    /* do not test fixed variables. */
    if (dtz.m.flag[i].fixed)
      continue;

    /* extract the variable to test. */
    yptr = dtz.dcol[i];
    lly = dtz.nlvl[i];
    /* drop the variable to test from the conditioning set. */
    dtz.m.flag[i].drop = TRUE;
    tabular_drop_flagged(&dtz, &sub);

    /* latent variables make the table empty: independence. */
    if (dtx.m.flag[0].latent || dtz.m.flag[i].latent ||
        ((sub.m.ncols > 0) && tabular_has_latent(sub))) {

      pvalue[cur] = 1;
      goto end;

    }/*THEN*/

    /* configurations of the conditioning variables, if any. */
    if (sub.m.ncols > 0)
      c_fast_config(sub.dcol, sub.m.nobs, sub.m.ncols, sub.nlvl, zptr, &llz,
        1);

    if (test == MI || test == MI_ADF || test == X2 || test == X2_ADF) {

      /* mutual information and Pearson's X^2 asymptotic tests. */
      if (sub.m.ncols == 0)
        statistic = c_chisqtest(dtx.dcol[0], dtx.nlvl[0], yptr, lly,
                      sub.m.nobs, &df, test, (test == MI) || (test == MI_ADF));
      else
        statistic = c_cchisqtest(dtx.dcol[0], dtx.nlvl[0], yptr, lly, zptr,
                      llz, sub.m.nobs, &df, test,
                      (test == MI) || (test == MI_ADF));
      pvalue[cur] = pchisq(statistic, df, FALSE, FALSE);

    }/*THEN*/
    else if (test == MI_SH) {

      /* shrinkage mutual information test. */
      if (sub.m.ncols == 0) {

        statistic = c_shmi(dtx.dcol[0], dtx.nlvl[0], yptr, lly, sub.m.nobs,
                      TRUE);
        df = (double)(dtx.nlvl[0] - 1) * (double)(lly - 1);

      }/*THEN*/
      else
        statistic = c_shcmi(dtx.dcol[0], dtx.nlvl[0], yptr, lly, zptr, llz,
                      sub.m.nobs, &df, TRUE);
      pvalue[cur] = pchisq(statistic, df, FALSE, FALSE);

    }/*THEN*/
    else if (test == JT) {

      /* Jonckheere-Terpstra test. */
      if (sub.m.ncols == 0)
        statistic = c_jt(dtx.dcol[0], dtx.nlvl[0], yptr, lly, sub.m.nobs);
      else
        statistic = c_cjt(dtx.dcol[0], dtx.nlvl[0], yptr, lly, zptr, llz,
                      sub.m.nobs);
      pvalue[cur] = 2 * pnorm(fabs(statistic), 0, 1, FALSE, FALSE);

    }/*THEN*/

end:

    if (debugging)
      rrd_disc_message(sub.m, dtx.m.names[0], 0, dtz.m.names[i], pvalue[cur],
        alpha);

    /* do not drop the variable if the test is significant. */
    if (pvalue[cur++] > alpha)
      valid--;
    else
      dtz.m.flag[i].drop = FALSE;

  }/*FOR*/

  Free1D(zptr);
  FreeTAB(sub);

}/*RRD_DISCRETE*/

/* parametric tests for Gaussian variables. */
void rrd_gaustests(tabular dt, test_e test, double *pvalue, double alpha,
    bool debugging) {

int i = 1, cur = 0, valid = dt.m.ncols - 1, t = 0, n = 0, ncomplete = 0;
double statistic = 0, lambda = 0, df = 0, *mean = NULL;
bool complete = tabular_is_complete(dt), run_svd = TRUE;
bool *missing = NULL;
tabular sub = { 0 };
covariance cov = { 0 }, backup = { 0 };

  /* allocate the conditioning variables and their covariance. */
  sub = empty_tabular(dt.m.nobs, 0, dt.m.ncols);
  sub.m.names = Calloc1D(dt.m.ncols, sizeof(char *));
  cov = new_covariance(dt.m.ncols, TRUE);
  backup = new_covariance(dt.m.ncols, TRUE);

  if (complete) {

    /* cache the means and compute the covariance matrix from them. */
    tabular_cache_means(&dt, 0);
    sub.mean = Calloc1D(dt.m.ncols, sizeof(double));
    c_covmat(dt.ccol, dt.mean, dt.m.nobs, dt.m.ncols, cov, 0);

  }/*THEN*/
  else {

    /* compute the covariance matrix from the complete cases. */
    missing = Calloc1D(dt.m.nobs, sizeof(bool));
    mean = Calloc1D(dt.m.ncols, sizeof(double));
    c_covmat_with_missing(dt.ccol, dt.m.nobs, dt.m.ncols, NULL, missing, mean,
      cov.mat, &ncomplete);

  }/*ELSE*/

  /* skip the first column, the target variable. */
  for (i = 1; i < dt.m.ncols; i++) {

    /* nothing to do once no candidate is left to test. */
    if (valid < 1)
      break;
    /* do not test fixed variables. */
    if (dt.m.flag[i].fixed)
      continue;

    /* drop the variables that have already been found to be independent. */
    tabular_drop_flagged(&dt, &sub);
    t = i - (dt.m.ncols - sub.m.ncols);

    /* the effective sample size and the degrees of freedom. */
    n = complete ? sub.m.nobs : ncomplete;
    df = gaussian_cdf(test, n, sub.m.ncols - 2);

    /* latent variables leave no complete cases: independence. */
    if (tabular_has_latent(sub)) {

      pvalue[cur++] = 1;

      if (debugging)
        rrd_gauss_message(sub, t, 1, alpha);

      continue;

    }/*THEN*/

    if ((n == 0) || (df < 1)) {

      /* if there are not enough degrees of freedom, return independence. */
      warning("trying to do a conditional independence test with zero degrees of freedom.");

      pvalue[cur++] = 1;

      if (debugging)
        rrd_gauss_message(sub, t, 1, alpha);

      continue;

    }/*THEN*/

    /* backup a copy of the covariance matrix before messing with it. */
    copy_covariance(&cov, &backup);

    if (test == COR) {

      statistic = c_fast_pcor(cov, 0, t, NULL, run_svd);
      statistic = cor_t_trans(statistic, df);
      pvalue[cur] = 2 * pt(fabs(statistic), df, FALSE, FALSE);

    }/*THEN*/
    else if (test == MI_G) {

      statistic = c_fast_pcor(cov, 0, t, NULL, run_svd);
      statistic = 2 * n * cor_mi_trans(statistic);
      pvalue[cur] = pchisq(statistic, df, FALSE, FALSE);

    }/*THEN*/
    else if (test == MI_G_SH) {

      lambda = covmat_lambda(sub.ccol, complete ? sub.mean : mean, cov,
                 sub.m.nobs, complete ? NULL : missing, n);
      covmat_shrink(cov, lambda);
      statistic = c_fast_pcor(cov, 0, t, NULL, run_svd);
      statistic = 2 * n * cor_mi_trans(statistic);
      pvalue[cur] = pchisq(statistic, df, FALSE, FALSE);

    }/*THEN*/
    else if (test == ZF) {

      statistic = c_fast_pcor(cov, 0, t, NULL, run_svd);
      statistic = cor_zf_trans(statistic, df);
      pvalue[cur] = 2 * pnorm(fabs(statistic), 0, 1, FALSE, FALSE);

    }/*THEN*/

    if (debugging)
      rrd_gauss_message(sub, t, pvalue[cur], alpha);

    /* restore the covariance matrix before subsetting it. */
    copy_covariance(&backup, &cov);

    /* remove i from the covariance matrix and make sure to recompute SVD. */
    if (pvalue[cur++] > alpha) {

      valid--;
      dt.m.flag[i].drop = TRUE;

      if (complete) {

        covariance_drop_variable(&cov, &cov, t);

      }/*THEN*/
      else {

        /* recompute the covariance matrix at the reduced size. */
        tabular_drop_flagged(&dt, &sub);
        c_covmat_with_missing(sub.ccol, sub.m.nobs, sub.m.ncols, NULL, missing,
          mean, cov.mat, &ncomplete);
        cov.dim = sub.m.ncols;

      }/*ELSE*/

      run_svd = TRUE;

    }/*THEN*/
    else {

      run_svd = FALSE;

    }/*ELSE*/

  }/*FOR*/

  FreeTAB(sub);
  FreeCOV(backup);
  FreeCOV(cov);

  if (complete) {

    /* the means were cached on the local copy of the table, free them here. */
    Free1D(dt.mean);

  }/*THEN*/
  else {

    Free1D(missing);
    Free1D(mean);

  }/*ELSE*/

}/*RRD_GAUSTESTS*/

/* conditional linear Gaussian test statistic. */
static double rrd_micg_chisq(tabular dtx, tabular dty, tabular sub, int *zptr,
    int llz, double *df, bool copy) {

double statistic = 0, xm = 0, ym = 0, xsse = 0, ysse = 0;

  /* with no conditioning variables, use the unconditional tests. */
  if ((llz == 0) && (sub.nccols <= 1)) {

    if (dtx.m.flag[0].discrete && dty.m.flag[0].discrete)
      statistic = c_chisqtest(dtx.dcol[0], dtx.nlvl[0], dty.dcol[0],
                    dty.nlvl[0], dtx.m.nobs, df, MI, TRUE);
    else if (dtx.m.flag[0].continuous && dty.m.flag[0].continuous) {

      xm = c_mean(dtx.ccol[0], dtx.m.nobs);
      ym = c_mean(dty.ccol[0], dtx.m.nobs);
      xsse = c_sse(dtx.ccol[0], xm, dtx.m.nobs);
      ysse = c_sse(dty.ccol[0], ym, dtx.m.nobs);
      statistic = c_fast_cor(dtx.ccol[0], dty.ccol[0], dtx.m.nobs, xm, ym,
                    xsse, ysse);
      statistic = 2 * dtx.m.nobs * cor_mi_trans(statistic);
      *df = 1;

    }/*THEN*/
    else if (dtx.m.flag[0].continuous && dty.m.flag[0].discrete)
      statistic = 2 * dtx.m.nobs *
                    c_micg(dtx.ccol[0], dty.dcol[0], dty.nlvl[0], dtx.m.nobs,
                      df, NULL, FALSE);
    else
      statistic = 2 * dtx.m.nobs *
                    c_micg(dty.ccol[0], dtx.dcol[0], dtx.nlvl[0], dtx.m.nobs,
                      df, NULL, FALSE);

    return statistic;

  }/*THEN*/

  if (dtx.m.flag[0].discrete && dty.m.flag[0].discrete) {

    /* check whether the conditioning set is valid. */
    if (sub.nccols > 1) {

      /* need to reverse conditioning to actually compute the test. */
      statistic = 2 * sub.m.nobs *
                    c_cmicg_unroll(dtx.dcol[0], dtx.nlvl[0], dty.dcol[0],
                      dty.nlvl[0], zptr, llz, sub.ccol + 1, sub.nccols - 1, df,
                      sub.m.nobs);

    }/*THEN*/
    else {

      /* if both nodes are discrete, use a discrete test. */
      statistic = c_cchisqtest(dtx.dcol[0], dtx.nlvl[0], dty.dcol[0],
                    dty.nlvl[0], zptr, llz, sub.m.nobs, df, MI, TRUE);

    }/*ELSE*/

  }/*THEN*/
  else if (dtx.m.flag[0].continuous && dty.m.flag[0].continuous) {

    if (copy)
      memcpy(sub.ccol[0], dtx.ccol[0], sub.m.nobs * sizeof(double));
    else
      sub.ccol[0] = dtx.ccol[0];
    statistic = 2 * sub.m.nobs *
                  c_cmicg(dty.ccol[0], sub.ccol, sub.nccols, NULL, 0, zptr,
                    llz, 0, sub.m.nobs, df);

  }/*THEN*/
  else if (dtx.m.flag[0].continuous && dty.m.flag[0].discrete) {

    if (copy)
      memcpy(sub.dcol[0], dty.dcol[0], sub.m.nobs * sizeof(int));
    else
      sub.dcol[0] = dty.dcol[0];
    sub.nlvl[0] = dty.nlvl[0];
    statistic = 2 * sub.m.nobs *
                  c_cmicg(dtx.ccol[0], sub.ccol + 1, sub.nccols - 1, sub.dcol,
                           sub.ndcols, zptr, llz, sub.nlvl, sub.m.nobs, df);

  }/*THEN*/
  else if (dtx.m.flag[0].discrete && dty.m.flag[0].continuous) {

    if (copy)
      memcpy(sub.dcol[0], dtx.dcol[0], sub.m.nobs * sizeof(int));
    else
      sub.dcol[0] = dtx.dcol[0];
    sub.nlvl[0] = dtx.nlvl[0];
    statistic = 2 * sub.m.nobs *
                  c_cmicg(dty.ccol[0], sub.ccol + 1, sub.nccols - 1, sub.dcol,
                    sub.ndcols, zptr, llz, sub.nlvl, sub.m.nobs, df);

  }/*THEN*/

  return statistic;

}/*RRD_MICG_CHISQ*/

/* conditional linear Gaussian test (for complete data). */
static void rrd_micg_complete(tabular dtx, tabular dtz, test_e test,
    double *pvalue, double alpha, bool debugging) {

int i = 0;
int cur = 0, valid = dtz.m.ncols - 2, llz = 0;
int *configurations = NULL, *zptr = NULL;
double statistic = 0, df = 0;
tabular sub = { 0 }, dty = { 0 };

  /* allocate a second data table to hold the conditioning variables. */
  sub = empty_tabular(dtz.m.nobs, dtz.ndcols, dtz.nccols);
  configurations = Calloc1D(dtz.m.nobs, sizeof(int));
  dty = empty_tabular(dtz.m.nobs, 1, 1);

  for (i = 2; i < dtz.m.ncols; i++) {

    /* nothing to do once no candidate is left to test. */
    if (valid < 1)
      break;
    /* do not test fixed variables. */
    if (dtz.m.flag[i].fixed)
      continue;

    /* drop the variable and those found independent. */
    dtz.m.flag[i].drop = TRUE;
    tabular_drop_flagged(&dtz, &sub);
    /* extract the variable to test. */
    tabular_subset_columns(&dtz, &dty, &i, 1);

    /* configurations of the discrete conditioning variables. */
    if (sub.ndcols > 1) {

      zptr = configurations;
      c_fast_config(sub.dcol + 1, sub.m.nobs, sub.ndcols - 1, sub.nlvl + 1,
        zptr, &llz, 1);

    }/*THEN*/
    else {

      zptr = NULL;
      llz = 0;

    }/*ELSE*/

    statistic = rrd_micg_chisq(dtx, dty, sub, zptr, llz, &df, FALSE);

    pvalue[cur] = pchisq(statistic, df, FALSE, FALSE);

    if (debugging)
      rrd_disc_message(sub.m, dtx.m.names[0], 2, dtz.m.names[i], pvalue[cur],
        alpha);

    /* do not drop the variable if the test is significant. */
    if (pvalue[cur++] > alpha)
      valid--;
    else
      dtz.m.flag[i].drop = FALSE;

  }/*FOR*/

  Free1D(configurations);
  FreeTAB(sub);
  FreeTAB(dty);

}/*RRD_MICG_COMPLETE*/

/* conditional linear Gaussian test (for incomplete data). */
static void rrd_micg_with_missing(tabular dtx, tabular dtz, test_e test,
    double *pvalue, double alpha, bool debugging) {

int i = 0;
int cur = 0, valid = dtz.m.ncols - 2, llz = 0;
int *configurations = NULL, *zptr = NULL;
double statistic = 0, df = 0;
bool *missing_x = NULL, *missing_all = NULL;
tabular dtx_complete = { 0 }, dty = { 0 }, dty_complete = { 0 };
tabular sub = { 0 }, sub_complete = { 0 };
meta sub_meta = { 0 }, dty_meta = { 0 }, dtx_complete_meta = { 0 };
meta dty_complete_meta = { 0 }, sub_complete_meta = { 0 };
int *sub_map = NULL, *dty_map = NULL, *dtx_complete_map = NULL;
int *dty_complete_map = NULL, *sub_complete_map = NULL;

  /* allocate the conditioning variables, back up their metadata. */
  dty = empty_tabular(dtz.m.nobs, 1, 1);
  dty_meta.flag = Calloc1D(dty.m.ncols, sizeof(flags));
  meta_copy(&(dty.m), &dty_meta);
  dty_map = Calloc1D(dty.m.ncols, sizeof(int));
  memcpy(dty_map, dty.map, dty.m.ncols * sizeof(int));

  sub = empty_tabular(dtz.m.nobs, dtz.ndcols, dtz.nccols);
  sub_meta.flag = Calloc1D(sub.m.ncols, sizeof(flags));
  meta_copy(&(sub.m), &sub_meta);
  sub_map = Calloc1D(sub.m.ncols, sizeof(int));
  memcpy(sub_map, sub.map, sub.m.ncols * sizeof(int));

  sub_complete = new_tabular(dtz.m.nobs, dtz.ndcols, dtz.nccols);
  sub_complete_meta.flag = Calloc1D(sub_complete.m.ncols, sizeof(flags));
  meta_copy(&(sub_complete.m), &sub_complete_meta);
  sub_complete_map = Calloc1D(sub_complete.m.ncols, sizeof(int));
  memcpy(sub_complete_map, sub_complete.map,
    sub_complete.m.ncols * sizeof(int));

  dtx_complete = new_tabular(dtx.m.nobs, dtx.ndcols, dtx.nccols);
  dtx_complete_meta.flag = Calloc1D(dtx_complete.m.ncols, sizeof(flags));
  meta_copy(&(dtx_complete.m), &dtx_complete_meta);
  dtx_complete_map = Calloc1D(dtx_complete.m.ncols, sizeof(int));
  memcpy(dtx_complete_map, dtx_complete.map,
    dtx_complete.m.ncols * sizeof(int));

  dty_complete = new_tabular(dty.m.nobs, dty.ndcols, dty.nccols);
  dty_complete_meta.flag = Calloc1D(dty_complete.m.ncols, sizeof(flags));
  meta_copy(&(dty_complete.m), &dty_complete_meta);
  dty_complete_map = Calloc1D(dty_complete.m.ncols, sizeof(int));
  memcpy(dty_complete_map, dty_complete.map,
    dty_complete.m.ncols * sizeof(int));

  configurations = Calloc1D(dtz.m.nobs, sizeof(int));

  /* allocate the missingness indicators. */
  missing_x = Calloc1D(dtz.m.nobs, sizeof(bool));
  missing_all = Calloc1D(dtz.m.nobs, sizeof(bool));
  tabular_incomplete_cases(&dtx, missing_x, 0, 0);

  for (i = 2; i < dtz.m.ncols; i++) {

    /* nothing to do once no candidate is left to test. */
    if (valid < 1)
      break;
    /* do not test fixed variables. */
    if (dtz.m.flag[i].fixed)
      continue;

    /* drop the variable and those found independent. */
    dtz.m.flag[i].drop = TRUE;
    tabular_drop_flagged(&dtz, &sub);

    /* extract the variable to test. */
    tabular_subset_columns(&dtz, &dty, &i, 1);

    /* latent variables leave no complete cases: independence. */
    if (dtx.m.flag[0].latent || dtz.m.flag[i].latent ||
        tabular_has_latent(sub)) {

      pvalue[cur] = 1;
      goto end;

    }/*THEN*/

    /* find out which observations are missing... */
    memcpy(missing_all, missing_x, dtz.m.nobs * sizeof(bool));
    tabular_incomplete_cases(&sub, missing_all, 1, 1);
    tabular_incomplete_cases(&dty, missing_all, 0, 0);
    /* ... and subset the complete data. */
    tabular_subsample_by_logical(&sub, &sub_complete, missing_all, 1, 1);
    tabular_subsample_by_logical(&dtx, &dtx_complete, missing_all, 0, 0);
    tabular_subsample_by_logical(&dty, &dty_complete, missing_all, 0, 0);

    /* no complete observations: independence. */
    if (dtx_complete.m.nobs == 0) {

      pvalue[cur] = 1;
      goto end;

    }/*THEN*/

    /* configurations of the discrete conditioning variables. */
    if (sub_complete.ndcols > 1) {

      zptr = configurations;
      c_fast_config(sub_complete.dcol + 1, sub_complete.m.nobs,
        sub_complete.ndcols - 1, sub_complete.nlvl + 1, zptr, &llz, 1);

    }/*THEN*/
    else {

      zptr = NULL;
      llz = 0;

    }/*ELSE*/

    statistic = rrd_micg_chisq(dtx_complete, dty_complete, sub_complete, zptr,
                  llz, &df, TRUE);
    pvalue[cur] = pchisq(statistic, df, FALSE, FALSE);

end:

    if (debugging)
      rrd_disc_message(sub.m, dtx.m.names[0], 2, dtz.m.names[i],
        pvalue[cur], alpha);

    /* do not drop the variable if the test is significant. */
    if (pvalue[cur++] > alpha)
      valid--;
    else
      dtz.m.flag[i].drop = FALSE;

  }/*FOR*/

  /* restore data tables to their original state to ensure memory is freed. */
  meta_copy(&dty_meta, &(dty.m));
  memcpy(dty.map, dty_map, dty.m.ncols * sizeof(int));
  meta_copy(&sub_meta, &(sub.m));
  memcpy(sub.map, sub_map, sub.m.ncols * sizeof(int));
  meta_copy(&sub_complete_meta, &(sub_complete.m));
  memcpy(sub_complete.map, sub_complete_map,
    sub_complete.m.ncols * sizeof(int));
  meta_copy(&dtx_complete_meta, &(dtx_complete.m));
  memcpy(dtx_complete.map, dtx_complete_map,
    dtx_complete.m.ncols * sizeof(int));
  meta_copy(&dty_complete_meta, &(dty_complete.m));
  memcpy(dty_complete.map, dty_complete_map,
    dty_complete.m.ncols * sizeof(int));

  Free1D(dty_map);
  Free1D(sub_map);
  Free1D(sub_complete_map);
  Free1D(dtx_complete_map);
  Free1D(dty_complete_map);
  FreeMETA(&dty_meta);
  FreeMETA(&sub_meta);
  FreeMETA(&sub_complete_meta);
  FreeMETA(&dtx_complete_meta);
  FreeMETA(&dty_complete_meta);
  Free1D(missing_x);
  Free1D(missing_all);
  Free1D(configurations);
  FreeTAB(sub_complete);
  FreeTAB(dtx_complete);
  FreeTAB(dty_complete);
  FreeTAB(dty);
  FreeTAB(sub);

}/*RRD_MICG_WITH_MISSING*/

/* conditional linear Gaussian test. */
void rrd_micg(tabular dtx, tabular dtz, test_e test, double *pvalue,
    double alpha, bool debugging) {

  if (tabular_is_complete(dtx) && tabular_is_complete(dtz))
    rrd_micg_complete(dtx, dtz, test, pvalue, alpha, debugging);
  else
    rrd_micg_with_missing(dtx, dtz, test, pvalue, alpha, debugging);

}/*RRD_MICG*/

/* discrete permutation tests. */
void rrd_dperm(tabular dtx, tabular dtz, test_e test, double *pvalue,
    double alpha, int nperms, double threshold, bool debugging) {

int i = 0, cur = 0, valid = dtz.m.ncols, lly = 0, llz = 0;
int *yptr = NULL, *zptr = NULL;
double statistic = 0, df = 0;
tabular sub = { 0 };

  /* allocate a second data table to hold the conditioning variables. */
  sub = empty_tabular(dtz.m.nobs, dtz.m.ncols, 0);
  /* allocate the parents' configurations. */
  zptr = Calloc1D(dtz.m.nobs, sizeof(int));

  for (i = 0; i < dtz.m.ncols; i++) {

    /* nothing to do once no candidate is left to test. */
    if (valid < 1)
      break;
    /* do not test fixed variables. */
    if (dtz.m.flag[i].fixed)
      continue;

    /* extract the variable to test. */
    yptr = dtz.dcol[i];
    lly = dtz.nlvl[i];
    /* drop the variable to test from the conditioning set. */
    dtz.m.flag[i].drop = TRUE;
    tabular_drop_flagged(&dtz, &sub);

    /* latent variables make the table empty: independence. */
    if (dtx.m.flag[0].latent || dtz.m.flag[i].latent ||
        ((sub.m.ncols > 0) && tabular_has_latent(sub))) {

      pvalue[cur] = 1;
      goto end;

    }/*THEN*/

    if (sub.m.ncols == 0) {

      /* no conditioning variables left: use the unconditional test. */
      c_mcarlo(dtx.dcol[0], dtx.nlvl[0], yptr, lly, sub.m.nobs, nperms,
        &statistic, pvalue + cur, threshold, test, &df);

    }/*THEN*/
    else {

      /* construct the configurations of the conditioning variables. */
      c_fast_config(sub.dcol, sub.m.nobs, sub.m.ncols, sub.nlvl, zptr, &llz,
        1);
      c_cmcarlo(dtx.dcol[0], dtx.nlvl[0], yptr, lly, zptr, llz, sub.m.nobs,
        nperms, &statistic, pvalue + cur, threshold, test, &df);

    }/*ELSE*/

end:

    if (debugging)
      rrd_disc_message(sub.m, dtx.m.names[0], 0, dtz.m.names[i], pvalue[cur],
        alpha);

    /* do not drop the variable if the test is significant. */
    if (pvalue[cur++] > alpha)
      valid--;
    else
      dtz.m.flag[i].drop = FALSE;

  }/*FOR*/

  Free1D(zptr);
  FreeTAB(sub);

}/*RRD_DPERM*/

/* continuous permutation tests. */
void rrd_gperm(tabular dt, test_e test, double *pvalue, double alpha,
    int nperms, double threshold, bool complete, bool debugging) {

int i = 0, cur = 0, valid = dt.m.ncols - 1, t = 0;
double statistic = 0;
bool *missing = NULL;
tabular sub = { 0 }, sub_complete = { 0 };

  /* allocate a second data table to hold the conditioning variables. */
  sub = empty_tabular(dt.m.nobs, 0, dt.m.ncols);
  sub.m.names = Calloc1D(dt.m.ncols, sizeof(char *));

  if (!complete) {

    missing = Calloc1D(dt.m.nobs, sizeof(bool));
    sub_complete = new_tabular(dt.m.nobs, 0, dt.m.ncols);
    sub_complete.m.names = Calloc1D(dt.m.ncols, sizeof(char *));

  }/*THEN*/

  /* skip the first column, the target variable. */
  for (i = 1; i < dt.m.ncols; i++) {

    /* nothing to do once no candidate is left to test. */
    if (valid < 1)
      break;
    /* do not test fixed variables. */
    if (dt.m.flag[i].fixed)
      continue;

    /* drop the variables that have already been found to be independent. */
    tabular_drop_flagged(&dt, &sub);
    t = i - (dt.m.ncols - sub.m.ncols);

    if (tabular_has_latent(sub)) {

      /* latent variables leave no complete cases: independence. */
      pvalue[cur] = 1;

    }/*THEN*/
    else if (!complete) {

      memset(missing, '\0', sub.m.nobs * sizeof(bool));
      tabular_incomplete_cases(&sub, missing, 0, 0);
      tabular_subsample_by_logical(&sub, &sub_complete, missing, 0, 0);
      /* with no conditioning variables left, use the unconditional test. */
      if (sub_complete.m.ncols == 2)
        c_gauss_mcarlo(sub_complete.ccol[0], sub_complete.ccol[t],
          sub_complete.m.nobs, nperms, pvalue + cur, threshold, test,
          &statistic);
      else
        c_gauss_cmcarlo(sub_complete.ccol, sub_complete.m.ncols,
          sub_complete.m.nobs, 0, t, nperms, &statistic, pvalue + cur,
          threshold, test);

    }/*THEN*/
    else {

      /* with no conditioning variables left, use the unconditional test. */
      if (sub.m.ncols == 2)
        c_gauss_mcarlo(sub.ccol[0], sub.ccol[t], sub.m.nobs, nperms,
          pvalue + cur, threshold, test, &statistic);
      else
        c_gauss_cmcarlo(sub.ccol, sub.m.ncols, sub.m.nobs, 0, t, nperms,
          &statistic, pvalue + cur, threshold, test);

    }/*ELSE*/

    if (debugging)
      rrd_gauss_message(sub, t, pvalue[cur], alpha);

    /* remove from the set of valid candidates for the conditioning set. */
    if (pvalue[cur++] > alpha) {

      valid--;
      dt.m.flag[i].drop = TRUE;

    }/*THEN*/

  }/*FOR*/

  if (!complete) {

    Free1D(missing);
    FreeTAB(sub_complete);

  }/*THEN*/

  FreeTAB(sub);

}/*RRD_GPERM*/

