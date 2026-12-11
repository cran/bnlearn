#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../include/graph.h"
#include "../../minimal/common.h"
#include "../../minimal/strings.h"

/* return the colliders present in the graph. */
static int c_colliders(int *a, int nnodes, int **colliders, bool want_shielded,
    bool want_unshielded, const char **node_labels, bool debugging) {

int i = 0, j = 0, k = 0, cursor = 0;
int capacity = nnodes * 3, increment = nnodes * 3;
bool shielded = FALSE;

  /* look for pairs of directed arcs with the same head. */
  for (j = 0; j < nnodes; j++) {

    if (debugging)
      Rprintf("* looking at arcs pointing at node %s.\n", node_labels[j]);

    for (i = 0; i < nnodes; i++) {

      /* no directed arc here. */
      if (!((a[CMC(i, j, nnodes)] > 0) && (a[CMC(j, i, nnodes)] == 0)))
        continue;

      if (debugging)
        Rprintf("  > found arc %s -> %s.\n", node_labels[i], node_labels[j]);

      for (k = i + 1; k < nnodes; k++) {

        /* no directed arc here. */
        if (!((a[CMC(k, j, nnodes)] > 0) && (a[CMC(j, k, nnodes)] == 0)))
          continue;

        if (debugging)
          Rprintf("    > found a second arc %s -> %s.\n", node_labels[k],
            node_labels[j]);

        /* the collider is shielded if the two tails are adjacent. */
        shielded = ((a[CMC(i, k, nnodes)] > 0) || (a[CMC(k, i, nnodes)] > 0));

        /* save the colliders of the requested types. */
        if ((shielded && want_shielded) || (!shielded && want_unshielded)) {

          /* extend as needed (updating both the pointer and the capacity). */
          if (cursor + 3 > capacity) {

            *colliders =
              Realloc1D(*colliders, capacity + increment, sizeof(int));
            capacity += increment;

          }/*THEN*/

          (*colliders)[cursor++] = i;
          (*colliders)[cursor++] = j;
          (*colliders)[cursor++] = k;

          if (debugging)
            Rprintf("    @ found %s collider %s -> %s <- %s.\n",
              (shielded) ? "shielded" : "unshielded",
              node_labels[i], node_labels[j], node_labels[k]);

        }/*THEN*/

      }/*FOR*/

    }/*FOR*/

  }/*FOR*/

  return cursor / 3;

}/*C_COLLIDERS*/

/* find the colliders in a network, optionally only the shielded or the
 * unshielded ones. */
SEXP colliders(SEXP arcs, SEXP nodes, SEXP shielded, SEXP unshielded,
    SEXP debug) {

int i = 0, nnodes = length(nodes), ncoll = 0;
int *a = NULL, *coll = NULL;
const char **node_labels = NULL;
SEXP amat, result;

  /* build the adjacency matrix and dereference it. */
  PROTECT(amat = arcs2amat(arcs, nodes));
  a = INTEGER(amat);

  /* extract the node labels from the node set. */
  node_labels = Calloc1D(nnodes, sizeof(char *));
  for (i = 0; i < nnodes; i++)
    node_labels[i] = CHAR(STRING_ELT(nodes, i));

  /* allocate the colliders as a row-major matrix, easy to grow if needed. */
  coll = Calloc1D(nnodes * 3, sizeof(int));

  /* identify the colliders. */
  ncoll = c_colliders(a, nnodes, &coll, isTRUE(shielded), isTRUE(unshielded),
            node_labels, isTRUE(debug));

  /* construct the return value. */
  PROTECT(result = allocMatrix(STRSXP, ncoll, 3));
  setDimNames(result, R_NilValue, mkStringVec(3, "X", "Z", "Y"));

  for (i = 0; i < ncoll; i++) {

    SET_STRING_ELT(result, CMC(i, 0, ncoll),
      STRING_ELT(nodes, coll[i * 3 + 0]));
    SET_STRING_ELT(result, CMC(i, 1, ncoll),
      STRING_ELT(nodes, coll[i * 3 + 1]));
    SET_STRING_ELT(result, CMC(i, 2, ncoll),
      STRING_ELT(nodes, coll[i * 3 + 2]));

  }/*FOR*/

  Free1D(coll);
  Free1D(node_labels);

  UNPROTECT(2);

  return result;

}/*COLLIDERS*/

