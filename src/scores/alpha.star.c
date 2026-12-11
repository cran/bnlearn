#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/contingency.tables.h"
#include "../core/data.table.h"
#include "../core/sets.h"
#include "../math/sparse.amat.h"
#include "../minimal/common.h"

/* effective degrees of freedom of a node. */
static int deff_node(int **n, int *nj, int llx, int lly) {

int i = 0, j = 0, nonzero = 0;

  for (i = 0; i < llx; i++)
    for (j = 0; j < lly; j++)
      nonzero += (n[i][j] > 0);
  for (j = 0; j < lly; j++)
    nonzero -= (nj[j] > 0);

  return nonzero;

}/*DEFF_NODE*/

/* expected log-likelihood under the smoothed empirical distribution minus that
 * under the uniform prior. */
static double entropy2d(int **n, int *nj, int llx, int lly, int num) {

int i = 0, j = 0;
double res = 0, alpha = 1 / (double)(llx * lly);

  for (i = 0; i < llx; i++)
    for (j = 0; j < lly; j++)
      res += ((double)(n[i][j] + 1) / ((double)(num + llx * lly)) - alpha) *
               log((double)(n[i][j] + 1) / (double)(nj[j] + llx));

  return res;

}/*ENTROPY2D*/

/* Harald Steck optimal imaginary sample size estimator. */
SEXP alpha_star(SEXP x, SEXP data, SEXP debug) {

int i = 0, j = 0, k = 0, max_npar = 0, nconfig = 0;
int **par_cols = NULL, *par_lvls = NULL, *config = NULL;
bool debugging = isTRUE(debug);
long double num = 0, den = 0, ratio = 0;
counts2d joint = { 0 };
tabular dt = tabular_from_SEXP(data, 0, 0, R_NilValue);
sparse_amat sam = sparse_amat_from_SEXP(x, TRUE);
int nnodes = sam.dim, nobs = dt.m.nobs;

  /* allocate the buffers for the parents' columns and configurations. */
  for (i = 0; i < nnodes; i++)
    if (sam.rowptr[i + 1] - sam.rowptr[i] > max_npar)
      max_npar = sam.rowptr[i + 1] - sam.rowptr[i];

  par_cols = Calloc1D(max_npar, sizeof(int *));
  par_lvls = Calloc1D(max_npar, sizeof(int));
  config = Calloc1D(nobs, sizeof(int));

  /* iterate over the nodes in the graph. */
  for (i = 0; i < nnodes; i++) {

    const char *label = sam.labels[i];
    int node = dt.map[tabular_column(dt, label)];
    int npar = sam.rowptr[i + 1] - sam.rowptr[i];

    if (debugging)
      Rprintf("* processing node %s.\n", label);

    /* build the parents' configurations (a single one for root nodes). */
    if (npar == 0) {

      for (k = 0; k < nobs; k++)
        config[k] = 1;
      nconfig = 1;

    }/*THEN*/
    else {

      for (j = 0; j < npar; j++) {

        int pc = dt.map[tabular_column(dt,
                   sam.labels[sam.colidx[sam.rowptr[i] + j]])];
        par_cols[j] = dt.dcol[pc];
        par_lvls[j] = dt.nlvl[pc];

      }/*FOR*/
      c_fast_config(par_cols, nobs, npar, par_lvls, config, &nconfig, 1);

    }/*ELSE*/

    joint = new_2d_table(dt.nlvl[node], nconfig, TRUE);
    fill_2d_table(dt.dcol[node], config, &joint, nobs);

    /* add the effective degrees of freedom to the numerator. */
    num += deff_node(joint.n, joint.nj, joint.llx, joint.lly);
    /* add the entropy delta to the denominator. */
    den += entropy2d(joint.n, joint.nj, joint.llx, joint.lly, joint.nobs);

    Free2DTAB(joint);

    if (debugging)
      Rprintf("  > numerator is now %lf, denominator is now %lf.\n",
        (double)num, (double)den);

  }/*FOR*/

  Free1D(par_cols);
  Free1D(par_lvls);
  Free1D(config);
  FreeSparseAMAT(sam);
  FreeTAB(dt);

  /* warn if the estimated imaginary sample size is smaller than 1. */
  ratio = num / den;

  if (ratio < 1)
    warning("the estimated imaginary sample size is very small (%lf).",
      (double)ratio);

  return ScalarReal((double)ratio);

}/*ALPHA_STAR*/
