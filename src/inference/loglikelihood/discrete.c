#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/contingency.tables.h"
#include "../../core/data.table.h"
#include "../../core/math.functions.h"
#include "../../core/sets.h"
#include "../../fitted/fitted.h"
#include "loglikelihood.h"

/* log-likelihood of individual observations for a discrete network. */
void bysample_discrete_loglikelihood(fitted_bn bn, tabular dt, double *loglik,
    bool debugging) {

int *obs = NULL, *parcfgs = NULL;
double *cpt = NULL;
bool locally_complete = FALSE;
tabular local_data = { 0 };

  /* allocate a data table for the node's parents. */
  local_data = empty_tabular(dt.m.nobs, dt.m.ncols, 0);
  /* parent configurations, to index the probability tables. */
  parcfgs = Calloc1D(dt.m.nobs, sizeof(int));

  /* for each node... */
  for (int i = 0; i < bn.nnodes; i++) {

    /* ... that we want to consider... */
    if (!dt.m.flag[i].fixed)
      continue;

    if (debugging)
      Rprintf("* processing node %s.\n", bn.labels[i]);

    /* ... get its values and its (conditional) probability table... */
    obs = dt.dcol[i];
    cpt = bn.ldists[i].d.cpt;
    locally_complete = dt.m.flag[i].complete;

    if (bn.ldists[i].nparents == 0) {

      /* ... for root nodes, it indexes the probability table... */
      if (locally_complete) {

        for (int j = 0; j < dt.m.nobs; j++)
          loglik[j] += log(cpt[obs[j] - 1]);

      }/*THEN*/
      else {

        for (int j = 0; j < dt.m.nobs; j++) {

          if (obs[j] == NA_INTEGER)
            loglik[j] = NA_REAL;
          else
            loglik[j] += log(cpt[obs[j] - 1]);

        }/*FOR*/

      }/*ELSE*/

    }/*THEN*/
    else {

      /* ... if the node has parents, extract them from the data... */
      tabular_subset_columns(&dt, &local_data, bn.ldists[i].parents,
         bn.ldists[i].nparents);
      /* ... compute their configurations... */
      c_fast_config(local_data.dcol, local_data.m.nobs, local_data.m.ncols,
          local_data.nlvl, parcfgs, NULL, 0);

      for (int k = 0; k < local_data.m.ncols; k++)
        locally_complete &= local_data.m.flag[k].complete;

      /* ... and the two together index the conditional probability table. */
      if (locally_complete) {

        for (int j = 0; j < dt.m.nobs; j++)
          loglik[j] += log(cpt[CMC(obs[j] - 1, parcfgs[j],
                           bn.ldists[i].d.dims[0])]);

      }/*THEN*/
      else {

        for (int j = 0; j < dt.m.nobs; j++) {

          if ((obs[j] == NA_INTEGER) || (parcfgs[j] == NA_INTEGER))
            loglik[j] = NA_REAL;
          else
            loglik[j] += log(cpt[CMC(obs[j] - 1, parcfgs[j],
                             bn.ldists[i].d.dims[0])]);

        }/*FOR*/

      }/*ELSE*/

    }/*ELSE*/

  }/*FOR*/

  Free1D(parcfgs);
  FreeTAB(local_data);

}/*BYSAMPLE_DISCRETE_LOGLIKELIHOOD*/

/* log-likelihood of a whole sample for a discrete network. */
double data_discrete_loglikelihood(fitted_bn bn, tabular dt, bool propagate,
    bool debugging) {

int max_nlvls = 0, cumdim = 0, max_cfgs = 0, *parcfgs = NULL;
double loglik = 0, node_loglik = 0;
counts1d freq = { 0 };
counts2d freq2 = { 0 };
tabular local_data = { 0 };

  /* missing values are propagated, so the log-likelihood is NA. */
  if (propagate && check_locally_incomplete_data(bn, dt.m, debugging))
    return NA_REAL;

  /* allocate a data table for the node's parents. */
  local_data = empty_tabular(dt.m.nobs, dt.m.ncols, 0);
  /* parent configurations, to index the probability tables. */
  parcfgs = Calloc1D(dt.m.nobs, sizeof(int));
  /* bound the size of the contingency tables. */
  max_nlvls = dt.nlvl[i_which_max(dt.nlvl, dt.m.ncols) - 1];
  for (int i = 0; i < bn.nnodes; i++)
    max_cfgs = (max_cfgs > bn.ldists[i].d.nconfigs) ?
                  max_cfgs : bn.ldists[i].d.nconfigs;

  freq = new_1d_table(max_nlvls);
  freq2 = new_2d_table(max_nlvls, max_cfgs, FALSE);

  /* for each node... */
  for (int i = 0; i < bn.nnodes; i++) {

    /* ... that we want to consider... */
    if (!dt.m.flag[i].fixed)
      continue;

    if (debugging)
      Rprintf("* processing node %s.\n", bn.labels[i]);

    /* ... reset the log-likelihood accumulator... */
    node_loglik = 0;

    if (bn.ldists[i].nparents == 0) {

      /* ... compute the frequencies... */
      resize_1d_table(dt.nlvl[i], &freq);
      refill_1d_table(dt.dcol[i], &freq, dt.m.nobs);

      /* ... if there are usable locally-complete observations... */
      if (freq.nobs == 0)
        node_loglik = NA_REAL;
      else {

        /* ... combine them with the probabilities... */
        for (int j = 0; j < freq.llx; j++)
          if (freq.n[j] > 0)
            node_loglik += freq.n[j] * log(bn.ldists[i].d.cpt[j]);
        /* ... and rescale the log-likelihood for missing values. */
        if (freq.nobs < dt.m.nobs)
          node_loglik = node_loglik / freq.nobs * dt.m.nobs;

      }/*ELSE*/

    }/*THEN*/
    else {

      /* ... build the 1-based parent configurations... */
      tabular_subset_columns(&dt, &local_data, bn.ldists[i].parents,
         bn.ldists[i].nparents);
      c_fast_config(local_data.dcol, local_data.m.nobs, local_data.m.ncols,
          local_data.nlvl, parcfgs, &cumdim, 1);
      /* ... compute the frequencies... */
      resize_2d_table(dt.nlvl[i], cumdim, &freq2);
      refill_2d_table(dt.dcol[i], parcfgs, &freq2, dt.m.nobs);
      /* ... if there are usable locally-complete observations... */
      if (freq2.nobs == 0)
        node_loglik = NA_REAL;
      else {

        /* ... combine them with the probabilities... */
        for (int j = 0; j < freq2.llx; j++)
          for (int k = 0; k < freq2.lly; k++)
            if (freq2.n[j][k] > 0)
              node_loglik += freq2.n[j][k] * log(bn.ldists[i].d.cpt[
                               CMC(j, k, bn.ldists[i].d.dims[0])]);
        /* ... and rescale the log-likelihood for missing values. */
        if (freq2.nobs < dt.m.nobs)
          node_loglik = node_loglik / freq2.nobs * dt.m.nobs;

      }/*ELSE*/

    }/*ELSE*/

    if (debugging) {

      Rprintf("  > %d locally-complete observations out of %d.\n",
        (bn.ldists[i].nparents == 0) ? freq.nobs : freq2.nobs, dt.m.nobs);
      Rprintf("  > log-likelihood is %lf.\n", node_loglik);

    }/*THEN*/

    /* cumulate the log-likelihood. */
    loglik += node_loglik;
    /* if the log-likelihood is NA or -Inf it will never change value again. */
    if (ISNAN(loglik) || (loglik == R_NegInf))
      break;

  }/*FOR*/

  Free1D(parcfgs);
  resize_1d_table(max_nlvls, &freq);
  Free1DTAB(freq);
  resize_2d_table(max_nlvls, max_cfgs, &freq2);
  Free2DTAB(freq2);
  FreeTAB(local_data);

  return loglik;

}/*DATA_DISCRETE_LOGLIKELIHOOD*/

