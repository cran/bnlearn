#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../include/globals.h"
#include "../../include/graph.h"
#include "../../include/learning.h"
#include "../../math/sparse.amat.h"
#include "../../minimal/common.h"
#include "../../minimal/strings.h"
#include "../../scores/scores.h"
#include "search.state.h"

void score_cache_fill(SEXP nodes, SEXP data, SEXP score, SEXP extra,
    SEXP reference, SEXP equivalence, SEXP decomposability, SEXP updated,
    SEXP blacklist, SEXP debug) {

int nnodes = length(nodes), lupd = length(updated);
int *upd = INTEGER(updated), *b = INTEGER(blacklist), nblack = length(blacklist);
int i = 0, j = 0, k = 0;
double *cache_value = NULL, *ref = NULL;
bool debugging = isTRUE(debug);
bool decomp = isTRUE(decomposability), equiv = isTRUE(equivalence);
bool *to_update = NULL;
search_state *st = greedy_search;
sparse_amat base = { 0 }, cand = { 0 };
SEXP arc, cur;

  /* if there are no nodes to update, return. */
  if (lupd == 0)
    return;

  /* build the base parents as a sparse matrix (transposed). */
  base = sparse_amat_from_coords(st->coords, st->narcs, nodes, TRUE);

  /* initialize the candidate networks as a sparse matrix. */
  cand.rowptr = Calloc1D(nnodes + 1, sizeof(int));
  cand.colidx = Calloc1D(base.narcs + 1, sizeof(int));

  cache_value = st->cache;
  ref = REAL(reference);

  /* mark the nodes whose cached score deltas must be refreshed. */
  to_update = Calloc1D(nnodes, sizeof(bool));
  for (k = 0; k < lupd; k++)
    to_update[upd[k]] = TRUE;

  /* the target for the fast path; the arc for the fallback. */
  PROTECT(cur = allocVector(STRSXP, 1));
  PROTECT(arc = allocVector(STRSXP, 2));

  for (i = 0; i < nnodes; i++) {

    for (j = 0; j < nnodes; j++) {

       /* incident nodes must be different from each other, and only the nodes
        * that have been updated need their score deltas refreshed. */
       if ((i == j) || !to_update[j])
         continue;

       /* no need to compute the score delta for blacklisted arcs. */
       if (coord_set_member(b, nblack, CMC(i, j, nnodes)))
         continue;

       /* use score equivalence if possible to check only one orientation. */
       if (equiv) {

         /* the parent counts come straight from the transposed CSR row lengths.
          * if the following conditions are met, look up the score delta of the
          * reverse of the current arc:
          *   1) that score delta has already been computed.
          *   2) both incident nodes have no parent, so the arc is really
          *      score equivalent (no v-structures).
          *   3) the reversed arc has not been blacklisted, as the score delta
          *      is not computed in this case. */
         int npi = base.rowptr[i + 1] - base.rowptr[i];
         int npj = base.rowptr[j + 1] - base.rowptr[j];

         if ((i > j) && (npi + npj == 0) &&
             !coord_set_member(b, nblack, CMC(j, i, nnodes))) {

           cache_value[CMC(i, j, nnodes)] = cache_value[CMC(j, i, nnodes)];
           continue;

         }/*THEN*/

       }/*THEN*/

       /* arc i -> j is added if absent (set) or removed if present (drop); in
        * the transposed matrix i is a parent of j, so look up row j. */
       bool present = has_arc(base, j, i);

       if (decomp) {

         /* decomposable delta using sparse matrices. */
         double newval = 0;

         SET_STRING_ELT(cur, 0, STRING_ELT(nodes, j));
         sparse_amat_candidate(base, &cand, j, i, !present);
         c_per_node_score(cand, data, score, cur, extra, FALSE, &newval);
         cache_value[CMC(i, j, nnodes)] =
           robust_score_difference(ref[j], 0, newval, 0);
         test_counter++;

       }/*THEN*/
       else {

         /* non-decomposable delta using SEXPs. */
         double newval[2];

         SET_STRING_ELT(arc, 0, STRING_ELT(nodes, i));
         SET_STRING_ELT(arc, 1, STRING_ELT(nodes, j));
         cache_value[CMC(i, j, nnodes)] =
           score_delta_cs_core(arc, i, j, base, data, score, reference,
                               present ? "drop" : "set", extra, newval);

       }/*ELSE*/

       if (debugging)
         Rprintf("* caching score delta for arc %s -> %s (%lf).\n",
           CHAR(STRING_ELT(nodes, i)), CHAR(STRING_ELT(nodes, j)),
            cache_value[CMC(i, j, nnodes)]);

    }/*FOR*/

  }/*FOR*/

  UNPROTECT(2);

  Free1D(to_update);
  Free1D(cand.rowptr);
  Free1D(cand.colidx);
  FreeSparseAMAT(base);

}/*SCORE_CACHE_FILL*/

void bestop_update(SEXP bestop, const char *op, const char *from,
    const char *to) {

  SET_VECTOR_ELT(bestop, 0, mkString(op));
  SET_VECTOR_ELT(bestop, 1, mkString(from));
  SET_VECTOR_ELT(bestop, 2, mkString(to));

}/*BESTOP_UPDATE*/

SEXP hc_to_be_added(SEXP arcs, SEXP blacklist, SEXP whitelist, SEXP nparents,
    SEXP maxp, SEXP nodes) {

int i = 0, j = 0, k = 0, p = 0, nnodes = length(nodes), count = 0;
int nbl = 0, nwl = 0;
int *bl = NULL, *wl = NULL, *cand = NULL, *npars = NULL;
double *mp = REAL(maxp);
sparse_amat sam = { 0 }, listsam = { 0 };
SEXP result;

  /* the current network as a sparse matrix. */
  sam = sparse_amat_from_arcs(arcs, nodes, FALSE);

  /* the blacklist and the whitelist as sorted arc-coordinate sets. */
  if (!isNull(blacklist)) {

    listsam = sparse_amat_from_arcs(blacklist, nodes, FALSE);
    nbl = listsam.narcs;
    if (nbl > 0) {

      bl = Calloc1D(nbl, sizeof(int));
      sparse_amat_coords(listsam, bl);

    }/*THEN*/

    FreeSparseAMAT(listsam);

  }/*THEN*/

  if (!isNull(whitelist)) {

    listsam = sparse_amat_from_arcs(whitelist, nodes, FALSE);
    nwl = listsam.narcs;
    if (nwl > 0) {

      wl = Calloc1D(nwl, sizeof(int));
      sparse_amat_coords(listsam, wl);

    }/*THEN*/

    FreeSparseAMAT(listsam);

  }/*THEN*/

  /* the parent count of each node. */
  if (nparents == R_NilValue) {

    npars = Calloc1D(nnodes, sizeof(int));
    for (i = 0; i < nnodes; i++)
      for (p = sam.rowptr[i]; p < sam.rowptr[i + 1]; p++)
        npars[sam.colidx[p]]++;

  }/*THEN*/
  else {

    npars = INTEGER(nparents);

  }/*ELSE*/

  /* collect the arcs to add along with the whitelisted ones. */
  cand = Calloc1D((size_t) nnodes * (nnodes - 1), sizeof(int));
  for (i = 0; i < nnodes; i++)
    for (j = 0; j < nnodes; j++)
      if (is_addable(sam, i, j, npars, mp, bl, nbl, nnodes) ||
          ((i != j) && coord_set_member(wl, nwl, CMC(i, j, nnodes))))
        cand[count++] = CMC(i, j, nnodes);

  /* build the from/to arc set. */
  PROTECT(result = allocMatrix(STRSXP, count, 2));
  setDimNames(result, R_NilValue, mkStringVec(2, "from", "to"));
  for (k = 0; k < count; k++) {

    SET_STRING_ELT(result, k, STRING_ELT(nodes, cand[k] % nnodes));
    SET_STRING_ELT(result, k + count, STRING_ELT(nodes, cand[k] / nnodes));

  }/*FOR*/

  if (nparents == R_NilValue)
    Free1D(npars);
  Free1D(bl);
  Free1D(wl);
  Free1D(cand);
  FreeSparseAMAT(sam);

  UNPROTECT(1);

  return result;

}/*HC_TO_BE_ADDED*/

