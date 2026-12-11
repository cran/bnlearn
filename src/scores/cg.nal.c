#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/sets.h"
#include "../include/globals.h"
#include "../math/linear.algebra.h"
#include "../minimal/common.h"
#include "../minimal/data.frame.h"
#include "scores.h"

static double c_fast_ccgnal(double *xx, double **gp, int ngp, int nobs,
    int *config, int nconfig, double k) {

int i = 0, j = 0, nc = 0, nsd = (!config) ? 1 : nconfig;
double res = 0, *fitted = NULL, *sd = NULL;

  /* allocate the fitted values and the standard errors. */
  fitted = Calloc1D(nobs, sizeof(double));
  sd = Calloc1D(nsd, sizeof(double));

  /* fit the regression, conditional on config if it is available. */
  if (!config)
    c_ols(gp, xx, nobs, ngp, fitted, NULL, NULL, sd, &nc, TRUE);
  else
    c_cls(gp, xx, config, nobs, ngp, nconfig, fitted, NULL, NULL, sd, &nc,
      TRUE);

  /* singular models (also with undefined standard errors) and models with
   * no locally-complete observations score -Inf. */
  for (i = 0; i < nsd; i++)
    if ((sd[i] < MACHINE_TOL) || ISNAN(sd[i]))
      break;

  if ((nc == 0) || (i < nsd)) {

    res = R_NegInf;

  }/*THEN*/
  else {

    /* average the log-likelihood over the locally-complete observations... */
    for (j = 0; j < nobs; j++)
      if (!ISNAN(xx[j]) && !ISNAN(fitted[j]))
        res += dnorm(xx[j], fitted[j], sd[(!config) ? 0 : config[j] - 1],
                 TRUE);
    res /= nc;
    /* ... and add the penalty term, scaled by the original sample size. */
    res -= k / nobs * (ngp + 2) * nsd;

  }/*ELSE*/

  Free1D(fitted);
  Free1D(sd);

  return res;

}/*C_FAST_CCGNAL*/

double nal_cgnode(SEXP target, sparse_amat sam, tabular dt, double k,
    bool debugging) {

double nal = 0, **gp = NULL;
int i = 0, it = 0, npar = 0, node_col = 0, node = 0;
int ndp = 0, ngp = 0, nconfig = 0;
int **dp = NULL, *nlevels = NULL, *config = NULL;
const char *t = CHAR(STRING_ELT(target, 0));
bool node_discrete = FALSE;

  /* get the parents of the node from the sparse adjacency matrix. */
  it = sparse_amat_node(sam, t);
  npar = sam.rowptr[it + 1] - sam.rowptr[it];

  /* locate the node's column in the tabular data. */
  node_col = tabular_column(dt, t);
  node = dt.map[node_col];
  node_discrete = dt.m.flag[node_col].discrete;

  if (npar == 0) {

    /* no parents, reuse the marginal likelihoods. */
    if (node_discrete)
      nal = nal_dnode_root(dt.dcol[node], dt.nlvl[node], dt.m.nobs, k);
    else
      nal = glik_incomplete(dt.ccol[node], dt.m.nobs, k);

  }/*THEN*/
  else {

    /* gather the discrete and continuous parents' columns separately. */
    dp = Calloc1D(npar, sizeof(int *));
    nlevels = Calloc1D(npar, sizeof(int));
    gp = Calloc1D(npar, sizeof(double *));

    for (i = 0; i < npar; i++) {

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
      nal = R_NegInf;

    }/*THEN*/
    else if (node_discrete) {

      /* reuse the conditional discrete likelihood. */
      nal = nal_dnode_parents(dt.dcol[node], dt.nlvl[node], config, nconfig,
              dt.m.nobs, k);

    }/*THEN*/
    else if (ndp == 0) {

      nal = cglik_incomplete(dt.ccol[node], dt.m.nobs, gp, ngp, k);

    }/*THEN*/
    else {

      nal = c_fast_ccgnal(dt.ccol[node], gp, ngp, dt.m.nobs, config, nconfig,
              k);

    }/*ELSE*/

    Free1D(dp);
    Free1D(nlevels);
    Free1D(gp);
    Free1D(config);

  }/*ELSE*/

  if (debugging)
    Rprintf("  > log-likelihood is %lf.\n", nal);

  return nal;

}/*NAL_CGNODE*/

