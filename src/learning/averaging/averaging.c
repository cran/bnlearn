#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/sort.h"
#include "../../include/globals.h"
#include "../../include/graph.h"
#include "../../minimal/data.frame.h"

/* average networks by adding arcs from the strongest, skipping those that
 * create cycles. */
SEXP smart_network_averaging(SEXP arcs, SEXP nodes, SEXP weights) {

int k = 0, from = 0, to = 0, nrow = length(arcs) / 2, dims = length(nodes);
int *a = NULL, *coords = NULL, *poset = NULL, *path = NULL, *scratch = NULL;
double *w = NULL;
SEXP weights2, amat, try, acyclic;

  /* allocate and initialize the adjacency matrix. */
  PROTECT(amat = allocMatrix(INTSXP, dims, dims));
  a = INTEGER(amat);
  memset(a, '\0', sizeof(int) * dims * dims);

  /* match the node labels in the arc set. */
  PROTECT(try = match(nodes, arcs, 0));
  coords = INTEGER(try);

  /* duplicate the weights to preserve the original ones. */
  PROTECT(weights2 = duplicate(weights));
  w = REAL(weights2);

  /* sort the strength coefficients. */
  poset = Calloc1D(nrow, sizeof(int));
  for (k = 0; k < nrow; k++)
    poset[k] = k;
  d_sort(w, poset, nrow);

  /* allocate buffers for c_has_path(). */
  path = Calloc1D(dims, sizeof(int));
  scratch = Calloc1D(dims, sizeof(int));

  /* go from the strongest to the weakest arc, to drop the weakest. */
  for (k = nrow - 1; k >= 0; k--) {

    from = coords[poset[k]] - 1;
    to = coords[poset[k] + nrow] - 1;

    /* add an arc only if it does not introduce cycles. */
    if (!c_has_path(to, from, a, dims, nodes, FALSE, TRUE, path, scratch,
          FALSE))
      a[CMC(from, to, dims)] = 1;
    else
      warning("arc %s -> %s would introduce cycles in the graph, ignoring.",
        LABEL(nodes, from), LABEL(nodes, to));

  }/*FOR*/

  /* convert the adjacency matrix back to an arc set and return it. */
  acyclic = amat2arcs(amat, nodes);

  Free1D(path);
  Free1D(scratch);
  Free1D(poset);

  UNPROTECT(3);

  return acyclic;

}/*SMART_NETWORK_AVERAGING*/

/* mean strength for p-values and score deltas. */
static void mean_strength_overall(SEXP *mean_df, SEXP strength, SEXP nodes,
    int nrow, int nstr, SEXP ref_hash, double *w) {

int i = 0, j = 0, *t = NULL;
double *mstr = NULL, *cur_strength = NULL;
long double cumw = 0;
SEXP mean_str, cur, cur_hash, try;

  /* allocate the strength accumulator vector. */
  PROTECT(mean_str = allocVector(REALSXP, nrow));
  SET_VECTOR_ELT(*mean_df, 2, mean_str);
  mstr = REAL(mean_str);
  memset(mstr, '\0', nrow * sizeof(double));

  for (i = 0; i < nstr; i++) {

    /* move to the next object. */
    cur = VECTOR_ELT(strength, i);
    /* get the strength values from the bn.strength object. */
    cur_strength = REAL(VECTOR_ELT(cur, 2));
    /* get the arc IDs to use to correctly match strengths. */
    PROTECT(cur_hash = arcs2coords(cur, nodes, FALSE));

    /* match the current arc IDs to the reference arc IDs. */
    PROTECT(try = match(ref_hash, cur_hash, 0));
    t = INTEGER(try);

    for (j = 0; j < nrow; j++)
      mstr[t[j] - 1] += w[i] * cur_strength[j];

    /* update the total weight mass. */
    cumw += w[i];

    UNPROTECT(2);

  }/*FOR*/

  /* rescale by the total weight mass. */
  for (j = 0; j < nrow; j++)
    mstr[j] /= cumw;

  UNPROTECT(1);

}/*MEAN_STRENGTH_OVERALL*/

/* mean strength for bootstrap probabilities. */
static void mean_strength_direction(SEXP *mean_df, SEXP strength, SEXP nodes,
    int nrow, int nstr, SEXP ref_hash, double *w) {

int i = 0, j = 0, *t = NULL, *row = NULL, *fm = NULL, *tm = NULL;
int nnodes = length(nodes);
double *mstr = NULL, *mdir = NULL, *cur_strength = NULL, *cur_dir = NULL;
double fwd = 0, bkwd = 0, sumd = 0;
long double cumw = 0;
SEXP mean_str, mean_dir, cur, cur_hash, try, ref, from, to;

  /* allocate vectors for strength and direction. */
  PROTECT(mean_str = allocVector(REALSXP, nrow));
  SET_VECTOR_ELT(*mean_df, 2, mean_str);
  mstr = REAL(mean_str);
  memset(mstr, '\0', nrow * sizeof(double));
  PROTECT(mean_dir = allocVector(REALSXP, nrow));
  SET_VECTOR_ELT(*mean_df, 3, mean_dir);
  mdir = REAL(mean_dir);
  memset(mdir, '\0', nrow * sizeof(double));

  for (i = 0; i < nstr; i++) {

    /* move to the next object. */
    cur = VECTOR_ELT(strength, i);
    /* get the strength and direction values from the bn.strength object. */
    cur_strength = REAL(VECTOR_ELT(cur, 2));
    cur_dir = REAL(VECTOR_ELT(cur, 3));
    /* get the arc IDs to use to correctly match strengths. */
    PROTECT(cur_hash = arcs2coords(cur, nodes, FALSE));

    /* match the current arc IDs to the reference arc IDs. */
    PROTECT(try = match(ref_hash, cur_hash, 0));
    t = INTEGER(try);

    for (j = 0; j < nrow; j++)
      mstr[t[j] - 1] += w[i] * (cur_strength[j] * cur_dir[j]);

    /* update the total weight mass. */
    cumw += w[i];

    UNPROTECT(2);

  }/*FOR*/

  /* rescale by the total weight mass. */
  for (j = 0; j < nrow; j++)
    mstr[j] /= cumw;

  /* map each ordered pair of nodes to its row in the reference object. */
  ref = VECTOR_ELT(strength, 0);
  PROTECT(from = match(nodes, VECTOR_ELT(ref, 0), 0));
  PROTECT(to = match(nodes, VECTOR_ELT(ref, 1), 0));
  fm = INTEGER(from);
  tm = INTEGER(to);
  row = Calloc1D(nnodes * nnodes, sizeof(int));
  for (i = 0; i < nnodes * nnodes; i++)
    row[i] = -1;
  for (j = 0; j < nrow; j++)
    row[CMC(fm[j] - 1, tm[j] - 1, nnodes)] = j;

  /* split arc strength from direction strength, once for each pair. */
  for (j = 0; j < nrow; j++) {

    int rev = row[CMC(tm[j] - 1, fm[j] - 1, nnodes)];

    if ((rev >= 0) && (rev < j))
      continue;

    fwd = mstr[j];
    bkwd = (rev >= 0) ? mstr[rev] : 0;
    sumd = fwd + bkwd;

    /* round down strengths that are > 1 due to floating point rounding. */
    if (sumd > 1) {

      fwd /= sumd;
      bkwd /= sumd;
      sumd = 1;

    }/*THEN*/

    mstr[j] = sumd;
    mdir[j] = (sumd > 0) ? fwd / sumd : 0;

    if (rev >= 0) {

      mstr[rev] = sumd;
      mdir[rev] = (sumd > 0) ? bkwd / sumd : 0;

    }/*THEN*/

  }/*FOR*/

  Free1D(row);
  UNPROTECT(2);

  UNPROTECT(2);

}/*MEAN_STRENGTH_DIRECTION*/

/* average multiple bn.strength objects, with weights. */
SEXP mean_strength(SEXP strength, SEXP nodes, SEXP weights) {

int nstr = length(weights), ncol = 0, nrow = 0;
double *w = REAL(weights);
const char *m = NULL;
SEXP ref, ref_hash, mean_df, method;

  /* initialize the result from the first bn.strength object. */
  ref = VECTOR_ELT(strength, 0);
  ncol = length(ref);
  nrow = length(VECTOR_ELT(ref, 0));

  PROTECT(mean_df = allocVector(VECSXP, ncol));
  setAttrib(mean_df, R_NamesSymbol, getAttrib(ref, R_NamesSymbol));
  SET_VECTOR_ELT(mean_df, 0, VECTOR_ELT(ref, 0));
  SET_VECTOR_ELT(mean_df, 1, VECTOR_ELT(ref, 1));
  /* make it a data frame. */
  minimal_data_frame(mean_df, nrow);

  /* compute the arc IDs to match arcs of later bn.strength objects. */
  PROTECT(ref_hash = arcs2coords(ref, nodes, FALSE));

  /* switch backend according to how the strengths were computed. */
  method = getAttrib(ref, BN_MethodSymbol);
  m = CHAR(STRING_ELT(method, 0));

  if ((strcmp(m, "score") == 0) || (strcmp(m, "test") == 0))
    mean_strength_overall(&mean_df, strength, nodes, nrow, nstr, ref_hash, w);
  else if ((strcmp(m, "bootstrap") == 0) || (strcmp(m, "bayes-factor") == 0))
    mean_strength_direction(&mean_df, strength, nodes, nrow, nstr, ref_hash,
      w);
  else
    error("arc strength computed with unknown method '%s'.", m);

  UNPROTECT(2);

  return mean_df;

}/*MEAN_STRENGTH*/
