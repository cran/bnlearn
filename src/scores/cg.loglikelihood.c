#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/data.table.h"
#include "../core/sets.h"
#include "../include/globals.h"
#include "../math/linear.algebra.h"
#include "../minimal/common.h"
#include "../minimal/data.frame.h"
#include "scores.h"

double c_fast_ccgloglik(double *xx, double **gp, int ngp, int nobs,
    int *config, int nconfig) {

int i = 0, j = 0, nsd = (!config) ? 1 : nconfig;
double res = 0, *fitted = NULL, *sd = NULL;

  /* allocate the fitted values and the standard errors. */
  fitted = Calloc1D(nobs, sizeof(double));
  sd = Calloc1D(nsd, sizeof(double));

  /* fit the regression, conditional on config if it is available. */
  if (!config)
    c_ols(gp, xx, nobs, ngp, fitted, NULL, NULL, sd, NULL, FALSE);
  else
    c_cls(gp, xx, config, nobs, ngp, nconfig, fitted, NULL, NULL, sd, NULL,
      FALSE);

  /* a zero standard error makes the model singular, with zero density. */
  for (i = 0; i < nsd; i++)
    if (sd[i] < MACHINE_TOL)
      break;

  if (i < nsd)
    res = R_NegInf;
  else
    for (j = 0; j < nobs; j++)
      res += dnorm(xx[j], fitted[j], sd[(!config) ? 0 : config[j] - 1], TRUE);

  Free1D(fitted);
  Free1D(sd);

  return res;

}/*C_FAST_CCGLOGLIK*/

double loglik_cgnode(SEXP target, sparse_amat sam, tabular dt, double *nparams,
    int *np, bool debugging) {

double loglik = 0, **gp = NULL;
const char *t = CHAR(STRING_ELT(target, 0));
int i = 0, it = 0, nparents = 0, node_col = 0, node = 0;
int ndp = 0, ngp = 0, nconfig = 0;
int **dp = NULL, *nlevels = NULL, *config = NULL;
bool node_discrete = FALSE;

  /* get the parents of the node from the sparse adjacency matrix. */
  it = sparse_amat_node(sam, t);
  nparents = sam.rowptr[it + 1] - sam.rowptr[it];

  /* locate the node's column in the tabular data. */
  node_col = tabular_column(dt, t);
  node = dt.map[node_col];
  node_discrete = dt.m.flag[node_col].discrete;

  if (nparents == 0) {

    /* no parents, reuse the marginal likelihoods. */
    if (node_discrete)
      loglik = loglik_dnode_root(dt.dcol[node], dt.nlvl[node], dt.m.nobs,
                 nparams);
    else
      loglik = glik(dt.ccol[node], dt.m.nobs, nparams);

  }/*THEN*/
  else {

    /* gather the discrete and the continuous parents' columns separately. */
    dp = Calloc1D(nparents, sizeof(int *));
    nlevels = Calloc1D(nparents, sizeof(int));
    gp = Calloc1D(nparents, sizeof(double *));

    for (i = 0; i < nparents; i++) {

      int pc = tabular_column(dt, sam.labels[sam.colidx[sam.rowptr[it] + i]]);
      int slot = dt.map[pc];

      if (dt.m.flag[pc].discrete) {

        dp[ndp] = dt.dcol[slot];
        nlevels[ndp++] = dt.nlvl[slot];

      }/*THEN*/
      else {

        gp[ngp++] = dt.ccol[slot];

      }/*ELSE*/

    }/*FOR*/

    /* build the configurations of the discrete parents. */
    if (ndp > 0) {

      config = Calloc1D(dt.m.nobs, sizeof(int));
      c_fast_config(dp, dt.m.nobs, ndp, nlevels, config, &nconfig, 1);

    }/*THEN*/

    if (node_discrete && (ngp > 0)) {

      /* discrete nodes are not allowed to have continuous parents. */
      loglik = R_NegInf;
      if (nparams)
        *nparams = 0;

    }/*THEN*/
    else if (node_discrete) {

      /* reuse the conditional discrete likelihood. */
      loglik = loglik_dnode_parents(dt.dcol[node], dt.nlvl[node], config,
                 nconfig, dt.m.nobs, nparams);

    }/*THEN*/
    else if (ndp == 0) {

      loglik = cglik(dt.ccol[node], dt.m.nobs, gp, ngp, nparams);

    }/*THEN*/
    else {

      loglik = c_fast_ccgloglik(dt.ccol[node], gp, ngp, dt.m.nobs, config,
                 nconfig);

      /* intercept, coefficients and standard error for each configuration. */
      if (nparams)
        *nparams = nconfig * (ngp + 2);

    }/*ELSE*/

    Free1D(dp);
    Free1D(nlevels);
    Free1D(gp);
    Free1D(config);

  }/*ELSE*/

  if (np)
    *np = nparents;

  if (debugging)
    Rprintf("  > log-likelihood is %lf.\n", loglik);

  return loglik;

}/*LOGLIK_CGNODE*/

