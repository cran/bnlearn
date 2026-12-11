#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../fitted/fitted.h"
#include "../../include/globals.h"
#include "loglikelihood.h"

/* log-likelihood of individual observations for a Gaussian network. */
void bysample_gaussian_loglikelihood(fitted_bn bn, tabular dt, double *loglik,
    bool robust, bool debugging) {

int *pars = NULL;
double *obs = NULL, *coefs = NULL, sd = 0, *scratch = NULL;

  /* allocate the expected values of the observations. */
  scratch = Calloc1D(dt.m.nobs, sizeof(double));

  /* for each node... */
  for (int i = 0; i < bn.nnodes; i++) {

    /* ... that we want to consider... */
    if (!dt.m.flag[i].fixed)
      continue;

    if (debugging)
      Rprintf("* processing node %s.\n", bn.labels[i]);

    /* ... extract the relevant quantities from the data and the network... */
    obs = dt.ccol[i];
    coefs = bn.ldists[i].g.coefs;
    pars = bn.ldists[i].parents;
    sd = bn.ldists[i].g.sd;

    /* ... move away from singular distributions... */
    if ((sd < MACHINE_TOL) && robust)
      sd = MACHINE_TOL;

    /* ... initialize the log-likelihoods with the intercept... */
    for (int j = 0; j < dt.m.nobs; j++)
      scratch[j] = coefs[0];

    /* ... add the effects of the parents (NAs propagate)... */
    for (int k = 0; k < bn.ldists[i].nparents; k++)
      for (int j = 0; j < dt.m.nobs; j++)
        scratch[j] += dt.ccol[pars[k]][j] * coefs[k + 1];

    /* ... and compute the log-likelihood with the standard error. */
    for (int j = 0; j < dt.m.nobs; j++)
      loglik[j] += dnorm(obs[j], scratch[j], sd, TRUE);

  }/*FOR*/

  Free1D(scratch);

}/*BYSAMPLE_GAUSSIAN_LOGLIKELIHOOD*/

/* log-likelihood of a whole sample for a Gaussian network. */
double data_gaussian_loglikelihood(fitted_bn bn, tabular dt, double *scratch,
    bool propagate, bool debugging) {

int ncomplete = 0, *pars = NULL;
double loglik = 0, node_loglik = 0;
double *obs = NULL, *coefs = NULL, sd = 0;

  /* missing values are propagated, so the log-likelihood is NA. */
  if (propagate && check_locally_incomplete_data(bn, dt.m, debugging))
    return NA_REAL;

  /* NA coefficients or standard errors make the log-likelihood NA. */
  for (int i = 0; i < bn.nnodes; i++) {

    if (!dt.m.flag[i].fixed)
      continue;

    /* the standard error and all the coefficients must be available. */
    bool unidentifiable = ISNAN(bn.ldists[i].g.sd);

    for (int j = 0; (j < bn.ldists[i].g.ncoefs) && !unidentifiable; j++)
      unidentifiable = ISNAN(bn.ldists[i].g.coefs[j]);

    if (unidentifiable) {

      if (debugging)
        Rprintf("* unidentifiable model in node %s, the log-likelihood is NA.\n",
          bn.labels[i]);

      return NA_REAL;

    }/*THEN*/

  }/*FOR*/

  /* for each node... */
  for (int i = 0; i < bn.nnodes; i++) {

    /* ... that we want to consider... */
    if (!dt.m.flag[i].fixed)
      continue;

    if (debugging)
      Rprintf("* processing node %s.\n", bn.labels[i]);

    /* ... reset the log-likelihood accumulator... */
    node_loglik = 0;
    ncomplete = 0;

    /* ... extract the relevant quantities from the data and the network... */
    obs = dt.ccol[i];
    coefs = bn.ldists[i].g.coefs;
    pars = bn.ldists[i].parents;
    sd = bn.ldists[i].g.sd;

    /* ... initialize the log-likelihoods with the intercept... */
    for (int j = 0; j < dt.m.nobs; j++)
      scratch[j] = coefs[0];

    /* ... add the effects of the parents (NAs propagate)... */
    for (int k = 0; k < bn.ldists[i].nparents; k++)
      for (int j = 0; j < dt.m.nobs; j++)
        scratch[j] += dt.ccol[pars[k]][j] * coefs[k + 1];

    /* ... and compute the log-likelihood with the standard error. */
    for (int j = 0; j < dt.m.nobs; j++) {

      if (ISNAN(obs[j]) || ISNAN(scratch[j]))
        continue;

      node_loglik += dnorm(obs[j], scratch[j], sd, TRUE);
      ncomplete++;

    }/*FOR*/

    /* rescale for missing values (NA if none is complete). */
    if (ncomplete == 0)
      node_loglik = NA_REAL;
    else if (ncomplete < dt.m.nobs)
      node_loglik = node_loglik / ncomplete * dt.m.nobs;

    if (debugging) {

      Rprintf("  > %d locally-complete observations out of %d.\n",
        ncomplete, dt.m.nobs);
      Rprintf("  > log-likelihood is %lf.\n", node_loglik);

    }/*THEN*/

    /* cumulate the log-likelihood. */
    loglik += node_loglik;
    /* if the log-likelihood is NA or -Inf it will never change value again. */
    if (ISNAN(loglik) || (loglik == R_NegInf))
      break;

  }/*FOR*/

  return loglik;

}/*DATA_GAUSSIAN_LOGLIKELIHOOD*/

