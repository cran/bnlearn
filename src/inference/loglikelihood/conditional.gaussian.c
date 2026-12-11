#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/contingency.tables.h"
#include "../../core/data.table.h"
#include "../../core/math.functions.h"
#include "../../core/sets.h"
#include "../../fitted/fitted.h"
#include "../../include/globals.h"
#include "loglikelihood.h"

/* log-likelihood of each observation in a conditional Gaussian network. */
void bysample_clgaussian_loglikelihood(fitted_bn bn, tabular dt,
    double *loglik, bool robust, bool debugging) {

int *pars = NULL, *dobs = NULL, *parcfgs = NULL, ncoefs = 0;
double *gobs = NULL, *coefs = NULL, sd = 0, *sds = NULL, *scratch = NULL;
double *cpt = NULL;
bool locally_complete = FALSE;
tabular local_data = { 0 };

  /* allocate a data table for the node's parents. */
  local_data = empty_tabular(dt.m.nobs, dt.ndcols, dt.nccols);
  /* allocate the expected values of the continuous observations. */
  scratch = Calloc1D(dt.m.nobs, sizeof(double));
  /* parent configurations, to index the probability and coefficient tables. */
  parcfgs = Calloc1D(dt.m.nobs, sizeof(int));

  /* for each node... */
  for (int i = 0; i < bn.nnodes; i++) {

    /* ... that we want to consider... */
    if (!dt.m.flag[i].fixed)
      continue;

    if (debugging)
      Rprintf("* processing node %s.\n", bn.labels[i]);

    /* ... find out what type of node it is... */
    switch(bn.node_types[i]) {

      /* ... if it's a discrete node... */
      case DNODE:
      case ONODE:

        /* ... get its values and its (conditional) probability table... */
        dobs = dt.dcol[dt.map[i]];
        cpt = bn.ldists[i].d.cpt;
        locally_complete = dt.m.flag[i].complete;

        if (bn.ldists[i].nparents == 0) {

          /* ... for root nodes, it indexes the probability table... */
          if (locally_complete) {

            for (int j = 0; j < dt.m.nobs; j++)
              loglik[j] += log(cpt[dobs[j] - 1]);

          }/*THEN*/
          else {

            for (int j = 0; j < dt.m.nobs; j++) {

              if (dobs[j] == NA_INTEGER)
                loglik[j] = NA_REAL;
              else
                loglik[j] += log(cpt[dobs[j] - 1]);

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

          /* ... and together they index the probability table. */
          if (locally_complete) {

            for (int j = 0; j < dt.m.nobs; j++)
              loglik[j] += log(cpt[CMC(dobs[j] - 1, parcfgs[j],
                               bn.ldists[i].d.dims[0])]);

          }/*THEN*/
          else {

            for (int j = 0; j < dt.m.nobs; j++) {

              if ((dobs[j] == NA_INTEGER) || (parcfgs[j] == NA_INTEGER))
                loglik[j] = NA_REAL;
              else
                loglik[j] += log(cpt[CMC(dobs[j] - 1, parcfgs[j],
                                 bn.ldists[i].d.dims[0])]);

            }/*FOR*/

          }/*ELSE*/

        }/*ELSE*/

        break;

      /* ... if it's a Gaussian node... */
      case GNODE:

        /* ... extract its values and its parameters... */
        gobs = dt.ccol[dt.map[i]];
        coefs = bn.ldists[i].g.coefs;
        pars = bn.ldists[i].parents;
        sd = bn.ldists[i].g.sd;

        /* ... move away from singular distributions... */
        if ((sd < MACHINE_TOL) && robust)
          sd = MACHINE_TOL;

        /* ... initialize the log-likelihoods with the intercept... */
        for (int j = 0; j < dt.m.nobs; j++)
          scratch[j] = coefs[0];

        /* ... then add the effects of the parents to the expected values... */
        for (int k = 0; k < bn.ldists[i].nparents; k++)
          for (int j = 0; j < dt.m.nobs; j++)
            scratch[j] += dt.ccol[dt.map[pars[k]]][j] * coefs[k + 1];

        /* ... and compute the log-likelihood with the standard error. */
        for (int j = 0; j < dt.m.nobs; j++)
          loglik[j] += dnorm(gobs[j], scratch[j], sd, TRUE);

        break;

      /* ... if it's a conditional Gaussian node... */
      case CGNODE:

        /* ... extract its values and its parameters... */
        gobs = dt.ccol[dt.map[i]];
        coefs = bn.ldists[i].cg.coefs;
        ncoefs = bn.ldists[i].cg.ncoefs;
        pars = bn.ldists[i].cg.gparents;
        sds = bn.ldists[i].cg.sd;

        /* ... extract the discrete parents ... */
        tabular_subset_columns(&dt, &local_data, bn.ldists[i].cg.dparents,
           bn.ldists[i].cg.ndparents);
        /* ... compute their configurations... */
        c_fast_config(local_data.dcol, local_data.m.nobs, local_data.m.ncols,
            local_data.nlvl, parcfgs, NULL, 0);

        /* ... find out if they contain missing values...  */
        locally_complete = TRUE;
        for (int k = 0; k < local_data.m.ncols; k++)
          locally_complete &= local_data.m.flag[k].complete;

        if (locally_complete) {

          /* ... initialize the log-likelihoods with the intercepts... */
          for (int j = 0; j < dt.m.nobs; j++)
            scratch[j] = coefs[CMC(0, parcfgs[j], ncoefs)];

          /* ... then add the effects of the continuous parents to the expected
           * values, for each configuration of the discrete parents... */
          for (int k = 0; k < bn.ldists[i].cg.ngparents; k++)
            for (int j = 0; j < dt.m.nobs; j++)
              scratch[j] += dt.ccol[dt.map[pars[k]]][j] *
                              coefs[CMC(k + 1, parcfgs[j], ncoefs)];

          /* ... and compute the log-likelihood with the standard error. */
          for (int j = 0; j < dt.m.nobs; j++) {

            if ((sds[parcfgs[j]] < MACHINE_TOL) && robust)
              loglik[j] += dnorm(gobs[j], scratch[j], MACHINE_TOL, TRUE);
            else
              loglik[j] += dnorm(gobs[j], scratch[j], sds[parcfgs[j]], TRUE);

          }/*FOR*/

        }/*THEN*/
        else {

          /* ... NA if the discrete parents are missing... */
          for (int j = 0; j < dt.m.nobs; j++) {

            if (parcfgs[j] == NA_INTEGER)
              scratch[j] = NA_REAL;
            else
              scratch[j] = coefs[CMC(0, parcfgs[j], ncoefs)];

          }/*FOR*/

          /* ... but otherwise add the effects of the continuous parents... */
          for (int k = 0; k < bn.ldists[i].cg.ngparents; k++)
            for (int j = 0; j < dt.m.nobs; j++)
              if (!ISNAN(scratch[j]))
                scratch[j] += dt.ccol[dt.map[pars[k]]][j] *
                                coefs[CMC(k + 1, parcfgs[j], ncoefs)];

          /* ... and compute the log-likelihood with the standard error. */
          for (int j = 0; j < dt.m.nobs; j++) {

            if (ISNAN(scratch[j]))
              loglik[j] = NA_REAL;
            else {

              if ((sds[parcfgs[j]] < MACHINE_TOL) && robust)
                loglik[j] += dnorm(gobs[j], scratch[j], MACHINE_TOL, TRUE);
              else
                loglik[j] += dnorm(gobs[j], scratch[j], sds[parcfgs[j]], TRUE);

            }/*ELSE*/

          }/*FOR*/

        }/*ELSE*/

        break;

      case ENOFIT:
      default:
        break;

    }/*SWITCH*/

  }/*FOR*/

  Free1D(scratch);
  Free1D(parcfgs);
  FreeTAB(local_data);

}/*BYSAMPLE_CLGAUSSIAN_LOGLIKELIHOOD*/

/* log-likelihood of a whole sample for a conditional Gaussian network. */
double data_clgaussian_loglikelihood(fitted_bn bn, tabular dt, double *scratch,
    bool propagate, bool debugging) {

int max_nlvls = 0, cumdim = 0, max_cfgs = 0, ncomplete = 0;
int *pars = NULL, *parcfgs = NULL, ncoefs = 0;
double *gobs = NULL, *coefs = NULL, sd = 0, *sds = NULL;
double loglik = 0, node_loglik = 0;
bool locally_complete = FALSE;
counts1d freq = { 0 };
counts2d freq2 = { 0 };
tabular local_data = { 0 };

  /* missing values are propagated, so the log-likelihood is NA. */
  if (propagate && check_locally_incomplete_data(bn, dt.m, debugging))
    return NA_REAL;

  /* NA parameters in Gaussian nodes make the log-likelihood NA; not so for
   * discrete and conditional Gaussian nodes, which may not use all of them. */
  for (int i = 0; i < bn.nnodes; i++) {

    if ((!dt.m.flag[i].fixed) || (bn.node_types[i] != GNODE))
      continue;

    /* the standard error and all the coefficients must be available. */
    bool unidentifiable = ISNAN(bn.ldists[i].g.sd);

    for (int j = 0; (j < bn.ldists[i].g.ncoefs) && !unidentifiable; j++)
      unidentifiable = ISNAN(bn.ldists[i].g.coefs[j]);

    if (unidentifiable) {

      if (debugging)
        Rprintf("* NA parameters for node %s, the log-likelihood is NA.\n",
          bn.labels[i]);

      return NA_REAL;

    }/*THEN*/

  }/*FOR*/

  /* allocate a data table for the node's parents. */
  local_data = empty_tabular(dt.m.nobs, dt.ndcols, dt.nccols);
  /* parent configurations, to index the probability and coefficient tables. */
  parcfgs = Calloc1D(dt.m.nobs, sizeof(int));
  /* bound the size of the contingency tables. */
  max_nlvls = dt.nlvl[i_which_max(dt.nlvl, dt.ndcols) - 1];

  for (int i = 0; i < bn.nnodes; i++)
    if ((bn.node_types[i] == DNODE) || (bn.node_types[i] == ONODE))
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
    ncomplete = 0;

    /* ... find out what type of node it is... */
    switch(bn.node_types[i]) {

      /* ... if it's a discrete node... */
      case DNODE:
      case ONODE:

        if (bn.ldists[i].nparents == 0) {

          /* ... compute the frequencies... */
          resize_1d_table(dt.nlvl[dt.map[i]], &freq);
          refill_1d_table(dt.dcol[dt.map[i]], &freq, dt.m.nobs);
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
          resize_2d_table(dt.nlvl[dt.map[i]], cumdim, &freq2);
          refill_2d_table(dt.dcol[dt.map[i]], parcfgs, &freq2, dt.m.nobs);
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

        break;

      case GNODE:

        /* ... extract its values and its parameters... */
        gobs = dt.ccol[dt.map[i]];
        coefs = bn.ldists[i].g.coefs;
        pars = bn.ldists[i].parents;
        sd = bn.ldists[i].g.sd;

        /* ... initialize the log-likelihoods with the intercept... */
        for (int j = 0; j < dt.m.nobs; j++)
          scratch[j] = coefs[0];

        /* ... add the effects of the parents (NAs propagate)... */
        for (int k = 0; k < bn.ldists[i].nparents; k++)
          for (int j = 0; j < dt.m.nobs; j++)
            scratch[j] += dt.ccol[dt.map[pars[k]]][j] * coefs[k + 1];

        /* ... and compute the log-likelihood with the standard error. */
        for (int j = 0; j < dt.m.nobs; j++) {

          if (ISNAN(gobs[j]) || ISNAN(scratch[j]))
            continue;

          node_loglik += dnorm(gobs[j], scratch[j], sd, TRUE);
          ncomplete++;

        }/*FOR*/

        /* ... and rescale for missing values (NA if none is complete). */
        if (ncomplete == 0)
          node_loglik = NA_REAL;
        else if (ncomplete < dt.m.nobs)
          node_loglik = node_loglik / ncomplete * dt.m.nobs;

        break;

      case CGNODE:

        /* ... extract its values and its parameters... */
        gobs = dt.ccol[dt.map[i]];
        coefs = bn.ldists[i].cg.coefs;
        ncoefs = bn.ldists[i].cg.ncoefs;
        pars = bn.ldists[i].cg.gparents;
        sds = bn.ldists[i].cg.sd;

        /* ... extract the discrete parents ... */
        tabular_subset_columns(&dt, &local_data, bn.ldists[i].cg.dparents,
           bn.ldists[i].cg.ndparents);
        /* ... compute their configurations... */
        c_fast_config(local_data.dcol, local_data.m.nobs, local_data.m.ncols,
            local_data.nlvl, parcfgs, NULL, 0);

        /* ... find out if the node and its parents contain missing
         * values... */
        locally_complete = dt.m.flag[i].complete;
        for (int k = 0; k < bn.ldists[i].cg.ndparents; k++)
          locally_complete &= dt.m.flag[bn.ldists[i].cg.dparents[k]].complete;
        for (int k = 0; k < bn.ldists[i].cg.ngparents; k++)
          locally_complete &= dt.m.flag[bn.ldists[i].cg.gparents[k]].complete;

        if (locally_complete) {

          /* ... initialize the log-likelihoods with the intercepts... */
          for (int j = 0; j < dt.m.nobs; j++)
            scratch[j] = coefs[CMC(0, parcfgs[j], ncoefs)];

          /* ... then add the effects of the continuous parents to the expected
           * values, for each configuration of the discrete parents... */
          for (int k = 0; k < bn.ldists[i].cg.ngparents; k++)
            for (int j = 0; j < dt.m.nobs; j++)
              scratch[j] += dt.ccol[dt.map[pars[k]]][j] *
                          coefs[CMC(k + 1, parcfgs[j], ncoefs)];

          /* ... and compute the log-likelihood with the standard error. */
          for (int j = 0; j < dt.m.nobs; j++)
            node_loglik += dnorm(gobs[j], scratch[j], sds[parcfgs[j]], TRUE);

          ncomplete = dt.m.nobs;

        }/*THEN*/
        else {

          /* ... NA if the discrete parents are missing... */
          for (int j = 0; j < dt.m.nobs; j++) {

            if (parcfgs[j] == NA_INTEGER)
              scratch[j] = NA_REAL;
            else
              scratch[j] = coefs[CMC(0, parcfgs[j], ncoefs)];

          }/*FOR*/

          /* ... but otherwise add the effects of the continuous parents... */
          for (int k = 0; k < bn.ldists[i].cg.ngparents; k++)
            for (int j = 0; j < dt.m.nobs; j++)
              if (!ISNAN(scratch[j]))
                scratch[j] += dt.ccol[dt.map[pars[k]]][j] *
                          coefs[CMC(k + 1, parcfgs[j], ncoefs)];

          /* ... and compute the log-likelihood with the standard error. */
          for (int j = 0; j < dt.m.nobs; j++) {

            if (ISNAN(gobs[j]) || ISNAN(scratch[j]))
              continue;

            node_loglik += dnorm(gobs[j], scratch[j], sds[parcfgs[j]], TRUE);
            ncomplete++;

          }/*FOR*/

        }/*ELSE*/

        /* ... and rescale for missing values (NA if none is complete). */
        if (ncomplete == 0)
          node_loglik = NA_REAL;
        else if (ncomplete < dt.m.nobs)
          node_loglik = node_loglik / ncomplete * dt.m.nobs;

        break;

      case ENOFIT:
      default:
        break;

    }/*SWITCH*/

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

  Free1D(parcfgs);
  resize_1d_table(max_nlvls, &freq);
  Free1DTAB(freq);
  resize_2d_table(max_nlvls, max_cfgs, &freq2);
  Free2DTAB(freq2);
  FreeTAB(local_data);

  return loglik;

}/*DATA_CLGAUSSIAN_LOGLIKELIHOOD*/

