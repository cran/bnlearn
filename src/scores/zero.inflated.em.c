#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/data.table.h"
#include "../include/globals.h"
#include "../math/hyperpoisson.h"
#include "../math/reweighted.least.squares.h"
#include "../minimal/common.h"
#include "../minimal/data.frame.h"
#include "scores.h"

/* inner IRLS controls for the full M-step (the EM controls come from R). */
#define IRLS_MAX_ITER 50
#define IRLS_TOL 1e-8
/* maximum step-halvings for the one-step (generalized EM) M-step safeguard. */
#define MAX_HALVING 10
/* floor in the relative parameter-change stopping rule. */
#define PAR_FLOOR 1e-3

/* log-count-density for the negative binomial or hyper-Poisson. */
static inline double count_log_density(glm_family_e family, double y, double m,
    double disp) {

  if (family == GLM_NEGBIN)
    return lgammafn(y + disp) - lgammafn(disp) - lgammafn(y + 1) +
             disp * (log(disp) - log(disp + m)) + y * (log(m) - log(disp + m));
  else
    return dhypois(y, m, disp, TRUE);

}/*COUNT_LOG_DENSITY*/

/* observed-data zero-inflated log-likelihood. */
static double em_count_loglik(glm_family_e family, const double *X, int n,
    int p, const double *y, const double *gamma, const double *beta,
    double disp) {

long double llik = 0;

  for (int i = 0; i < n; i++) {

    double pi = irls_inv_logit(irls_linpred(X, n, p, gamma, i));
    double m = exp(irls_linpred(X, n, p, beta, i));
    if (m < MACHINE_TOL)
      m = MACHINE_TOL;

    if (y[i] == 0)
      llik += log(pi + (1 - pi) * exp(count_log_density(family, 0, m, disp)));
    else
      llik += log(1 - pi) + count_log_density(family, y[i], m, disp);

  }/*FOR*/

  return (double)llik;

}/*EM_COUNT_LOGLIK*/

/* expectation-maximization starting values. */
static void em_init(glm_family_e family, int n, int p, const double *y,
    double *gamma, double *beta, double *disp) {

double ybar = 0;
int nzero = 0;

  for (int i = 0; i < n; i++) {

    ybar += y[i];
    if (y[i] == 0)
      nzero++;

  }/*FOR*/
  ybar /= n;

  for (int k = 0; k < p; k++) {

    beta[k] = 0;
    gamma[k] = 0;

  }/*FOR*/

  double d = 1.0;
  double m0 = (ybar > 0.1) ? ybar : 0.1;
  beta[0] = log(m0);

  double p0_obs = (double)nzero / n;
  double p0_count = exp(count_log_density(family, 0, m0, d));
  double excess = p0_obs - p0_count;
  if (excess < 0.02)
    excess = 0.02;
  else if (excess > 0.95)
    excess = 0.95;
  gamma[0] = log(excess / (1 - excess));

  *disp = d;

}/*EM_INIT*/

/* wrapper to write the parameters before returning them to R code. */
static void to_estimates(glm_family_e family, const double *gamma,
    const double *beta, double disp, double *estimates, int p) {

  for (int k = 0; k < p; k++)
    estimates[k] = gamma[k];

  if (family == GLM_NEGBIN) {

    estimates[p] = beta[0] - log(disp);
    for (int k = 1; k < p; k++)
      estimates[p + k] = beta[k];

  }/*THEN*/
  else {

    for (int k = 0; k < p; k++)
      estimates[p + k] = beta[k];

  }/*ELSE*/

  estimates[2 * p] = log(disp);

}/*TO_ESTIMATES*/

/* parameter and local log-likelihood estimation for a zero-inflated count node
 * by EM with the GLM components fitted by IRLS. */
double em_irls_node(SEXP target, sparse_amat sam, tabular dt,
    double *estimates, double *nparams, bool pnal, double k, bool debugging,
    int em_max_iter, double em_tol, bool one_step, glm_family_e family) {

double loglik = 0;
double *y = NULL, *ymiss = NULL, *fit_y = NULL;
double *X = NULL, *gamma = NULL, *beta = NULL, *tau = NULL, *pw = NULL;
double *old_gamma = NULL, *old_beta = NULL;
int npar = 0, np = 0, p = 0, n = 0, it = 0;
bool use_sub = FALSE;
const char *t = CHAR(STRING_ELT(target, 0));
tabular par = { 0 }, sub = { 0 }, fit_dt = { 0 };
irls_scratch ws = { 0 };

  /* get the node and its parents from the sparse adjacency matrix. */
  it = sparse_amat_node(sam, t);
  npar = sam.rowptr[it + 1] - sam.rowptr[it];

  np = 2 * npar + 3;   /* full parameter count. */
  p = npar + 1;        /* coefficients per GLM component. */

  /* the response is the node's (continuous count) column. */
  y = dt.ccol[dt.map[tabular_column(dt, t)]];

  /* subset the parents including their completeness flags. */
  par = empty_tabular(dt.m.nobs, 0, npar);
  for (int i = 0; i < npar; i++) {

    int col = tabular_column(dt, sam.labels[sam.colidx[sam.rowptr[it] + i]]);

    par.ccol[i] = dt.ccol[dt.map[col]];
    par.map[i] = i;
    par.m.flag[i].continuous = TRUE;
    par.m.flag[i].complete = dt.m.flag[col].complete;

  }/*FOR*/

  fit_dt = par;
  fit_y = y;

  /* subset locally-complete observations when there are missing values. */
  if (pnal) {

    sub = new_tabular(par.m.nobs, 0, par.m.ncols);
    bool *missing = Calloc1D(par.m.nobs, sizeof(bool));
    tabular_incomplete_cases(&par, missing, 0, 0);
    for (int i = 0; i < par.m.nobs; i++)
      missing[i] |= ISNAN(y[i]);
    ymiss = Calloc1D(par.m.nobs, sizeof(double));
    for (int i = 0, j = 0; i < par.m.nobs; i++)
      if (!missing[i])
        ymiss[j++] = y[i];
    tabular_subsample_by_logical(&par, &sub, missing, 0, 0);
    Free1D(missing);
    use_sub = TRUE;
    fit_dt = sub;
    fit_y = ymiss;

  }/*THEN*/

  n = fit_dt.m.nobs;

  if (n == 0) {

    /* unidentifiable: no locally-complete data. */
    if (estimates)
      for (int i = 0; i < np; i++)
        estimates[i] = NA_REAL;
    loglik = pnal ? NA_REAL : R_NegInf;

  }/*THEN*/
  else {

    /* design matrix: intercept column then parents. */
    X = Calloc1D(n * p, sizeof(double));
    for (int i = 0; i < n; i++)
      X[i] = 1.0;
    for (int j = 0; j < fit_dt.m.ncols; j++)
      for (int i = 0; i < n; i++)
        X[i + (j + 1) * n] = fit_dt.ccol[j][i];

    gamma = Calloc1D(p, sizeof(double));
    beta = Calloc1D(p, sizeof(double));
    old_gamma = Calloc1D(p, sizeof(double));
    old_beta = Calloc1D(p, sizeof(double));
    tau = Calloc1D(n, sizeof(double));
    pw = Calloc1D(n, sizeof(double));

    /* prepare the scratch space for IRLS. */
    ws.w = Calloc1D(n, sizeof(double));
    ws.z = Calloc1D(n, sizeof(double));
    ws.beta_new = Calloc1D(p, sizeof(double));
    ws.Xs = Calloc1D(n * p, sizeof(double));
    ws.zs = Calloc1D(n, sizeof(double));

    double disp = 1.0;

    em_init(family, n, p, fit_y, gamma, beta, &disp);
    loglik = em_count_loglik(family, X, n, p, fit_y, gamma, beta, disp);

    /* EM outer loop. */
    for (int iter = 0; iter < em_max_iter; iter++) {

      /* snapshot the current parameters. */
      double old_disp = disp;
      memcpy(old_gamma, gamma, p * sizeof(double));
      memcpy(old_beta, beta, p * sizeof(double));

      /* E-step: estimate structural zero probability. */
      for (int i = 0; i < n; i++) {

        if (fit_y[i] == 0) {

          double pi = irls_inv_logit(irls_linpred(X, n, p, gamma, i));
          double m = exp(irls_linpred(X, n, p, beta, i));
          if (m < MACHINE_TOL)
            m = MACHINE_TOL;
          double p0 = exp(count_log_density(family, 0, m, disp));
          tau[i] = pi / (pi + (1 - pi) * p0);
          pw[i] = 1 - tau[i];

        }/*THEN*/
        else {

          tau[i] = 0;
          pw[i] = 1;

        }/*ELSE*/

      }/*FOR*/

      /* M-step: weighted logistic GLM (zero) and weighted count GLM. */
      double ll_new = 0;

      if (one_step) {

        /* generalized EM: a single IRLS step per component, with step-halving
         * on the observed-data log-likelihood to keep the EM monotone. */
        c_irls_logistic(X, n, p, tau, NULL, gamma, 1, IRLS_TOL, &ws);
        c_irls_count(family, X, n, p, fit_y, pw, beta, &disp, 1, IRLS_TOL,
          &ws);

        ll_new = em_count_loglik(family, X, n, p, fit_y, gamma, beta, disp);

        for (int h = 0; (ll_new < loglik) && (h < MAX_HALVING); h++) {

          for (int kk = 0; kk < p; kk++) {

            gamma[kk] = 0.5 * (gamma[kk] + old_gamma[kk]);
            beta[kk] = 0.5 * (beta[kk] + old_beta[kk]);

          }/*FOR*/
          disp = sqrt(disp * old_disp);
          ll_new = em_count_loglik(family, X, n, p, fit_y, gamma, beta, disp);

        }/*FOR*/

      }/*THEN*/
      else {

        /* full M-step: re-fit each weighted GLM to convergence. */
        c_irls_logistic(X, n, p, tau, NULL, gamma, IRLS_MAX_ITER, IRLS_TOL,
          &ws);
        c_irls_count(family, X, n, p, fit_y, pw, beta, &disp, IRLS_MAX_ITER,
                     IRLS_TOL, &ws);

        ll_new = em_count_loglik(family, X, n, p, fit_y, gamma, beta, disp);

      }/*ELSE*/

      /* relative observed-data log-likelihood change... */
      double crit = fabs(ll_new - loglik) / (fabs(loglik) + 1.0);
      loglik = ll_new;

      /* ... and the largest relative parameter change (scale-invariant,
       * floored so that near-zero coefficients do not dominate and diverging
       * coefficients can still settle). */
      double dpar = fabs(disp - old_disp) / (fabs(old_disp) + PAR_FLOOR);
      for (int kk = 0; kk < p; kk++) {

        double dg = fabs(gamma[kk] - old_gamma[kk]) /
                      (fabs(old_gamma[kk]) + PAR_FLOOR);
        double db = fabs(beta[kk] - old_beta[kk]) /
                      (fabs(old_beta[kk]) + PAR_FLOOR);

        if (dg > dpar)
          dpar = dg;
        if (db > dpar)
          dpar = db;

      }/*FOR*/

      if (debugging)
        Rprintf("  > EM iteration %d, log-likelihood %lf.\n", iter + 1, loglik);

      if (crit < em_tol && dpar < em_tol)
        break;

    }/*FOR*/

    /* store the parameters for use in R code. */
    if (estimates)
      to_estimates(family, gamma, beta, disp, estimates, p);

    /* node-average penalized likelihood adjustments. */
    if (pnal) {

      loglik /= n;
      loglik -= k / par.m.nobs * np;

    }/*THEN*/

  }/*ELSE*/

  if (debugging)
    Rprintf("  > log-likelihood is %lf.\n", loglik);

  if (nparams)
    *nparams = np;

  /* cleanup. */
  Free1D(X);
  Free1D(gamma);
  Free1D(beta);
  Free1D(old_gamma);
  Free1D(old_beta);
  Free1D(tau);
  Free1D(pw);
  Free1D(ws.w);
  Free1D(ws.z);
  Free1D(ws.beta_new);
  Free1D(ws.Xs);
  Free1D(ws.zs);
  FreeTAB(par);
  if (use_sub) {

    FreeTAB(sub);
    Free1D(ymiss);

  }/*THEN*/

  return loglik;

}/*EM_IRLS_NODE*/
