#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/uppertriangular.h"

/* determine whether a graph is completely directed; arcs must be unique, or
 * undirected arcs are reported for duplicates. */
SEXP completely_directed(SEXP arcs, SEXP nodes) {

int i = 0, k = 0, nrow = length(arcs) / 2, n = length(nodes);
int *a = NULL;
bool *checklist = NULL, directed = TRUE;
SEXP try;

  /* match the node labels in the arc set. */
  PROTECT(try = match(nodes, arcs, 0));
  a = INTEGER(try);

  checklist = Calloc1D(UPTRI_MATRIX(n), sizeof(bool));

  for (i = 0; i < nrow; i++) {

    k = UPTRI(a[CMC(i, 0, nrow)], a[CMC(i, 1, nrow)], n);

    /* this arc or its opposite is in the checklist: undirected arc. */
    if (checklist[k]) {

      directed = FALSE;
      break;

    }/*THEN*/

    checklist[k] = TRUE;

  }/*FOR*/

  Free1D(checklist);
  UNPROTECT(1);

  return ScalarLogical(directed);

}/*COMPLETELY_DIRECTED*/

