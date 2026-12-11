#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../fitted/fitted.h"
#include "../../math/hyperpoisson.h"
#include "../../math/xnegbin.h"
#include "../../scores/scores.h"
#include "loglikelihood.h"

/* log-likelihood of individual observations for a zero-inflated network. */
void bysample_zeroinflated_loglikelihood(fitted_bn bn, tabular dt,
    double *loglik, bool robust, bool debugging) {

int *pars = NULL, npars = 0;
double *obs = NULL, *scratch1 = NULL, *scratch2 = NULL;
tabular sub = { 0 };

  /* allocate a second data set for storing the parents. */
  sub = empty_tabular(dt.m.nobs, 0, dt.m.ncols);
  /* allocate the zero-inflation probabilities and the parameters. */
  scratch1 = Calloc1D(dt.m.nobs, sizeof(double));
  scratch2 = Calloc1D(dt.m.nobs, sizeof(double));

  /* for each node... */
  for (int i = 0; i < bn.nnodes; i++) {

    /* ... that we want to consider... */
    if (!dt.m.flag[i].fixed)
      continue;

    if (debugging)
      Rprintf("* processing node %s.\n", bn.labels[i]);

    /* ... extract the relevant quantities from the data and the network... */
    obs = dt.ccol[i];
    pars = bn.ldists[i].parents;
    npars = bn.ldists[i].nparents;

    /* ... extract the parents... */
    tabular_subset_columns(&dt, &sub, pars, npars);

    if (bn.node_types[i] == ZIHPNODE) {

      double *zinf_prob = scratch1, *intensity = scratch2;
      double dispersion = bn.ldists[i].zihp.dispersion;

      /* translate the regression coefficients into canonical parameters... */
      zihp_coefs_to_params(zinf_prob, bn.ldists[i].zihp.inflation,
          intensity, bn.ldists[i].zihp.intensity, sub);

      /* at dispersion zero the hyper-Poisson is X - 1 ~ Poisson(intensity). */
      if (dispersion == 0) {

        for (int j = 0; j < dt.m.nobs; j++) {

          if (obs[j] == 0)
            loglik[j] += log(zinf_prob[j]);
          else
            loglik[j] += log(1 - zinf_prob[j]) +
                           dpois(obs[j] - 1, intensity[j], TRUE);

        }/*FOR*/

      }/*THEN*/
      else {

        /* ... and compute the log-likelihood with the dispersion. */
        for (int j = 0; j < dt.m.nobs; j++) {

          if (obs[j] == 0)
            loglik[j] += log(zinf_prob[j] + (1 - zinf_prob[j]) *
                           dhypois(obs[j], intensity[j], dispersion, FALSE));
          else
            loglik[j] += log(1 - zinf_prob[j]) +
                           dhypois(obs[j], intensity[j], dispersion, TRUE);

        }/*FOR*/

      }/*ELSE*/

    }/*THEN*/
    else if (bn.node_types[i] == ZINBNODE) {

      double *zinf_prob = scratch1, *succ_prob = scratch2;
      double fail_num = bn.ldists[i].zinb.failures;

      /* translate the regression coefficients into canonical parameters. */
      zinb_coefs_to_params(zinf_prob, bn.ldists[i].zinb.inflation,
          succ_prob, bn.ldists[i].zinb.prsucc, sub);

      /* ... and compute the log-likelihood with the number of failures. */
      for (int j = 0; j < dt.m.nobs; j++) {

        if (obs[j] == 0)
          loglik[j] += log(zinf_prob[j] + (1 - zinf_prob[j]) *
                         dxnegbin(obs[j], succ_prob[j], fail_num, FALSE));
        else
          loglik[j] += log(1 - zinf_prob[j]) +
                         dxnegbin(obs[j], succ_prob[j], fail_num, TRUE);

      }/*FOR*/

    }/*THEN*/

  }/*FOR*/

  FreeTAB(sub);
  Free1D(scratch1);
  Free1D(scratch2);

}/*BYSAMPLE_ZEROINFLATED_LOGLIKELIHOOD*/

/* log-likelihood of a whole sample for a zero-inflated network. */
double data_zeroinflated_loglikelihood(fitted_bn bn, tabular dt,
    double *scratch, bool propagate, bool debugging) {

int ncomplete = 0, *pars = NULL, npars = 0;
double loglik = 0, node_loglik = 0;
double *obs = NULL, *scratch2 = NULL;
tabular sub = { 0 };

  /* missing values are propagated, so the log-likelihood is NA. */
  if (propagate && check_locally_incomplete_data(bn, dt.m, debugging))
    return NA_REAL;

  /* NA coefficients or dispersions make the log-likelihood NA. */
  for (int i = 0; i < bn.nnodes; i++) {

    if (!dt.m.flag[i].fixed)
      continue;

    /* the dispersion (or failures) and all the coefficients must be
     * available. */
    bool unidentifiable = FALSE;

    if (bn.node_types[i] == ZIHPNODE) {

      unidentifiable = ISNAN(bn.ldists[i].zihp.dispersion);
      for (int j = 0; (j < bn.ldists[i].zihp.ncoefs) && !unidentifiable; j++)
        unidentifiable = ISNAN(bn.ldists[i].zihp.inflation[j]) ||
                         ISNAN(bn.ldists[i].zihp.intensity[j]);

    }/*THEN*/
    else if (bn.node_types[i] == ZINBNODE) {

      unidentifiable = ISNAN(bn.ldists[i].zinb.failures);
      for (int j = 0; (j < bn.ldists[i].zinb.ncoefs) && !unidentifiable; j++)
        unidentifiable = ISNAN(bn.ldists[i].zinb.inflation[j]) ||
                         ISNAN(bn.ldists[i].zinb.prsucc[j]);

    }/*THEN*/

    if (unidentifiable) {

      if (debugging)
        Rprintf("* unidentifiable model in node %s, the log-likelihood is NA.\n",
          bn.labels[i]);

      return NA_REAL;

    }/*THEN*/

  }/*FOR*/

  /* allocate a second data set for storing the parents. */
  sub = empty_tabular(dt.m.nobs, 0, dt.m.ncols);
  /* allocate the parameters of the count distributions. */
  scratch2 = Calloc1D(dt.m.nobs, sizeof(double));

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
    pars = bn.ldists[i].parents;
    npars = bn.ldists[i].nparents;

    /* ... extract the parents... */
    tabular_subset_columns(&dt, &sub, pars, npars);

    if (bn.node_types[i] == ZIHPNODE) {

      double *zinf_prob = scratch, *intensity = scratch2;
      double dispersion = bn.ldists[i].zihp.dispersion;

      /* translate the regression coefficients into canonical parameters... */
      zihp_coefs_to_params(zinf_prob, bn.ldists[i].zihp.inflation,
          intensity, bn.ldists[i].zihp.intensity, sub);

      /* corner case: shifted Poisson, the limit of dhypois() at zero. */
      if (dispersion == 0) {

        for (int j = 0; j < dt.m.nobs; j++) {

          if (ISNAN(obs[j]) || ISNAN(zinf_prob[j]) || ISNAN(intensity[j]))
            continue;

          if (obs[j] == 0)
            node_loglik += log(zinf_prob[j]);
          else
            node_loglik += log(1 - zinf_prob[j]) +
                             dpois(obs[j] - 1, intensity[j], TRUE);

          ncomplete++;

        }/*FOR*/

      }/*THEN*/
      else {

        /* ... and compute the log-likelihood with the dispersion. */
        for (int j = 0; j < dt.m.nobs; j++) {

          if (ISNAN(obs[j]) || ISNAN(zinf_prob[j]) || ISNAN(intensity[j]))
            continue;

          if (obs[j] == 0)
            node_loglik += log(zinf_prob[j] + (1 - zinf_prob[j]) *
                             dhypois(obs[j], intensity[j], dispersion, FALSE));
          else
            node_loglik += log(1 - zinf_prob[j]) +
                             dhypois(obs[j], intensity[j], dispersion, TRUE);

          ncomplete++;

        }/*FOR*/

      }/*ELSE*/

    }/*THEN*/
    else if (bn.node_types[i] == ZINBNODE) {

      double *zinf_prob = scratch, *succ_prob = scratch2;
      double fail_num = bn.ldists[i].zinb.failures;

      /* translate the regression coefficients into canonical parameters. */
      zinb_coefs_to_params(zinf_prob, bn.ldists[i].zinb.inflation,
          succ_prob, bn.ldists[i].zinb.prsucc, sub);

      /* ... and compute the log-likelihood with the number of failures. */
      for (int j = 0; j < dt.m.nobs; j++) {

        if (ISNAN(obs[j]) || ISNAN(zinf_prob[j]) || ISNAN(succ_prob[j]))
          continue;

        if (obs[j] == 0)
          node_loglik += log(zinf_prob[j] + (1 - zinf_prob[j]) *
                           dxnegbin(obs[j], succ_prob[j], fail_num, FALSE));
        else
          node_loglik += log(1 - zinf_prob[j]) +
                           dxnegbin(obs[j], succ_prob[j], fail_num, TRUE);

        ncomplete++;

      }/*FOR*/

    }/*THEN*/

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

  FreeTAB(sub);
  Free1D(scratch2);

  return loglik;

}/*DATA_ZEROINFLATED_LOGLIKELIHOOD*/

