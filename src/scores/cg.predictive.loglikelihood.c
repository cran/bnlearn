#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/sets.h"
#include "../include/globals.h"
#include "../math/linear.algebra.h"
#include "../minimal/common.h"
#include "../minimal/data.frame.h"
#include "scores.h"

static double c_pcgnode(double *xx, double *xx2, double **gp, double **gp2,
    int ngp, int nobs, int nobs2, int *config, int *config2, int nconfig) {

int i = 0, j = 0;
double res = 0, fitted = 0, *beta = NULL, *sd = NULL;

  /* fit the regression on the training data, conditional on config. */
  beta = Calloc1D((ngp + 1) * nconfig, sizeof(double));
  sd = Calloc1D(nconfig, sizeof(double));

  c_cls(gp, xx, config, nobs, ngp, nconfig, NULL, NULL, beta, sd, NULL, FALSE);

  /* singular if the new data hit a zero or undefined standard error. */
  for (j = 0; j < nobs2; j++) {

    if ((sd[config2[j] - 1] < MACHINE_TOL) || ISNAN(sd[config2[j] - 1]))
      break;

    for (i = 1, fitted = beta[(config2[j] - 1) * (ngp + 1)]; i < ngp + 1; i++)
      fitted += beta[i + (config2[j] - 1) * (ngp + 1)] * gp2[i - 1][j];

    res += dnorm(xx2[j], fitted, sd[config2[j] - 1], TRUE);

  }/*FOR*/

  if (j < nobs2)
    res = R_NegInf;

  Free1D(beta);
  Free1D(sd);

  return res;

}/*C_PCGNODE*/

double predictive_loglik_cgnode(SEXP target, sparse_amat sam, tabular dt,
    tabular newdt, bool debugging) {

double loglik = 0, **gp = NULL, **gp2 = NULL;
const char *t = CHAR(STRING_ELT(target, 0));
int i = 0, npar = 0, node_col = 0, node = 0, new_node = 0, it = 0;
int ndp = 0, ngp = 0, nconfig = 0;
int **dp = NULL, **dp2 = NULL, *nlevels = NULL;
int *config = NULL, *config2 = NULL;
bool node_discrete = FALSE;

  /* get the parents of the node from the sparse adjacency matrix. */
  it = sparse_amat_node(sam, t);
  npar = sam.rowptr[it + 1] - sam.rowptr[it];

  /* locate the node's column in the training and test data. */
  node_col = tabular_column(dt, t);
  node = dt.map[node_col];
  new_node = newdt.map[tabular_column(newdt, t)];
  node_discrete = dt.m.flag[node_col].discrete;

  if (npar == 0) {

    /* no parents, reuse the marginal likelihoods. */
    if (node_discrete)
      loglik = pdnode(dt.dcol[node], dt.nlvl[node], dt.m.nobs,
                 newdt.dcol[new_node], newdt.m.nobs);
    else
      loglik = pgnode(dt.ccol[node], dt.m.nobs, newdt.ccol[new_node],
                 newdt.m.nobs);

  }/*THEN*/
  else {

    /* gather the discrete and continuous parents' columns from both data. */
    dp = Calloc1D(npar, sizeof(int *));
    dp2 = Calloc1D(npar, sizeof(int *));
    nlevels = Calloc1D(npar, sizeof(int));
    gp = Calloc1D(npar, sizeof(double *));
    gp2 = Calloc1D(npar, sizeof(double *));

    for (i = 0; i < npar; i++) {

      const char *pname = sam.labels[sam.colidx[sam.rowptr[it] + i]];
      int pc = tabular_column(dt, pname);
      int slot = dt.map[pc];
      int new_slot = newdt.map[tabular_column(newdt, pname)];

      if (dt.m.flag[pc].discrete) {

        dp[ndp] = dt.dcol[slot];
        dp2[ndp] = newdt.dcol[new_slot];
        nlevels[ndp++] = dt.nlvl[slot];

      }/*THEN*/
      else {

        gp[ngp] = dt.ccol[slot];
        gp2[ngp++] = newdt.ccol[new_slot];

      }/*ELSE*/

    }/*FOR*/

    /* build the configurations of the discrete parents for both data sets. */
    if (ndp > 0) {

      config = Calloc1D(dt.m.nobs, sizeof(int));
      config2 = Calloc1D(newdt.m.nobs, sizeof(int));
      c_fast_config(dp, dt.m.nobs, ndp, nlevels, config, &nconfig, 1);
      c_fast_config(dp2, newdt.m.nobs, ndp, nlevels, config2, NULL, 1);

    }/*THEN*/

    if (node_discrete && (ngp > 0)) {

      /* discrete nodes are not allowed to have continuous parents. */
      loglik = R_NegInf;

    }/*THEN*/
    else if (node_discrete) {

      /* reuse the conditional discrete likelihood. */
      loglik = cpdnode(dt.dcol[node], dt.nlvl[node], config, nconfig,
                 dt.m.nobs, newdt.dcol[new_node], config2, newdt.m.nobs);

    }/*THEN*/
    else if (ndp == 0) {

      loglik = cpgnode(dt.ccol[node], dt.m.nobs, newdt.ccol[new_node],
                 newdt.m.nobs, gp, gp2, ngp);

    }/*THEN*/
    else {

      loglik = c_pcgnode(dt.ccol[node], newdt.ccol[new_node], gp, gp2, ngp,
                 dt.m.nobs, newdt.m.nobs, config, config2, nconfig);

    }/*ELSE*/

    Free1D(dp);
    Free1D(dp2);
    Free1D(nlevels);
    Free1D(gp);
    Free1D(gp2);
    Free1D(config);
    Free1D(config2);

  }/*ELSE*/

  if (debugging)
    Rprintf("  > log-likelihood is %lf.\n", loglik);

  return loglik;

}/*PREDICTIVE_LOGLIK_CGNODE*/
