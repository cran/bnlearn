#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../include/graph.h"

/* check whether a node has no children among the remaining nodes, and collect
 * the nodes adjacent to it. */
static int is_a_sink(int *a, int node, int nnodes, int *nbr, bool *matched) {

int j = 0, k = 0;

  for (j = 0; j < nnodes; j++) {

    /* ignore the nodes (and arcs) that have already been directed. */
    if (matched[j])
      continue;

    if ((a[CMC(j, node, nnodes)] == 0) && (a[CMC(node, j, nnodes)] == 1)) {

      /* this node is not a candidate, go to the next one. */
      return -1;

    }/*THEN*/
    else if ((a[CMC(j, node, nnodes)] == 1) ||
             (a[CMC(node, j, nnodes)] == 1)) {

      /* save the adjacent nodes (by either undirected or directed arcs). */
      nbr[k++] = j;

    }/*THEN*/

  }/*FOR*/

  return k;

}/*IS_A_SINK*/

/* check whether the undirected neighbours of a node are adjacent to all the
 * nodes adjacent to it. */
static bool all_adjacent(int *a, int node, int k, int nnodes, int *nbr) {

int j = 0, l = 0;

  for (j = 0; j < k; j++) {

    /* nodes connected to the current node by undirected arcs must be adjacent
     * to all its other adjacent nodes; directed arcs can be skipped. */
    if ((a[CMC(nbr[j], node, nnodes)] == 0) ||
        (a[CMC(node, nbr[j], nnodes)] == 0))
      continue;

    for (l = 0; l < k; l++) {

      if (l == j)
        continue;

      if ((a[CMC(nbr[j], nbr[l], nnodes)] == 0) &&
          (a[CMC(nbr[l], nbr[j], nnodes)] == 0)) {

        /* this node violates the condition above. */
        return FALSE;

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

  return TRUE;

}/*ALL_ADJACENT*/

/* construct a consistent extension of a PDAG (Dor and Tarsi, 1992). */
SEXP pdag_extension(SEXP arcs, SEXP nodes, SEXP debug) {

int i = 0, j = 0, k = 0, t = 0, nnodes = length(nodes);
int left = nnodes;
int *a = NULL, *nbr = NULL;
bool debugging = isTRUE(debug), changed = FALSE, *matched = NULL;
SEXP amat, result;

  /* build and dereference the adjacency matrix. */
  PROTECT(amat = arcs2amat(arcs, nodes));
  a = INTEGER(amat);

  /* allocate and initialize the neighbours and matched vectors. */
  nbr = Calloc1D(nnodes, sizeof(int));
  matched = Calloc1D(nnodes, sizeof(bool));

  for (t = 0; t < nnodes; t++) {

    if (debugging) {

      Rprintf("* performing pass %d.\n", t + 1);
      Rprintf("  > candidate nodes:");
      for (j = 0; j < nnodes; j++)
        if (!matched[j])
          Rprintf(" %s", LABEL(nodes, j));
      Rprintf("\n");

    }/*THEN*/

    for (i = 0; i < nnodes; i++) {

      /* if the node is already ok, skip it. */
      if (matched[i])
        continue;

      /* check whether the node is a sink (it has no children). */
      k = is_a_sink(a, i, nnodes, nbr, matched);

      /* if the node is not a sink, move on. */
      if (k == -1) {

        if (debugging)
          Rprintf("  * node %s is not a sink.\n", LABEL(nodes, i));

        continue;

      }/*THEN*/
      else {

        if (debugging)
          Rprintf("  * node %s is a sink.\n", LABEL(nodes, i));

      }/*ELSE*/

      if (!all_adjacent(a, i, k, nnodes, nbr)) {

        if (debugging)
          Rprintf("  * not all nodes linked to %s by an undirected arc are adjacent.\n", LABEL(nodes, i));

        continue;

      }/*THEN*/
      else {

        if (debugging) {

          if (k == 0)
            Rprintf("  * no node is linked to %s by an undirected arc.\n", LABEL(nodes, i));
          else
            Rprintf("  * all nodes linked to %s by an undirected arc are adjacent.\n", LABEL(nodes, i));

        }/*THEN*/

      }/*ELSE*/

      /* the node meets all the conditions, direct all the arcs towards it. */
      if (k == 0) {

        if (debugging)
          Rprintf("  @ no undirected arc to direct towards %s.\n", LABEL(nodes, i));

      }/*THEN*/
      else {

        for (j = 0; j < k; j++)
          a[CMC(i, nbr[j], nnodes)] = 0;

        if (debugging)
          Rprintf("  @ directing all incident undirected arcs towards %s.\n", LABEL(nodes, i));

      }/*ELSE*/

      changed = TRUE;

      /* exclude the node from later iterations. */
      matched[i] = TRUE;
      left--;

    }/*FOR*/

    /* stop if nothing changed or there are no more candidate nodes. */
    if (!changed || (left == 0))
      break;
    else
      changed = FALSE;

  }/*FOR*/

  /* build the new arc set from the adjacency matrix. */
  PROTECT(result = amat2arcs(amat, nodes));

  Free1D(nbr);
  Free1D(matched);
  UNPROTECT(2);

  return result;

}/*PDAG_EXTENSION*/

