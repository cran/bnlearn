#include "../include/rcore.h"
#include "../include/graph.h"
#include "../core/allocations.h"
#include "../math/sparse.amat.h"
#include "../minimal/common.h"

/* find out the partial ordering of the nodes of a DAG, as the length of the
 * longest path from the root nodes. */
SEXP topological_ordering(SEXP bn, SEXP root_nodes, SEXP reverse,
    SEXP debug) {

int i = 0, j = 0, k = 0, nnodes = 0, narcs = 0, head = 0, tail = 0;
int *depth = NULL, *from = NULL, *to = NULL, *queue = NULL;
int *nincoming = NULL;
bool *reached = NULL, debugging = isTRUE(debug);
char *direction = NULL;
sparse_amat sam = { 0 };
SEXP nodes_data, nodes, labels, targets, roots, children, ordering;

  if (isTRUE(reverse))
    direction = "parents";
  else
    direction = "children";

  /* get to the nodes' data in both 'bn' and 'bn.fit' objects. */
  nodes_data = getListElement(bn, "nodes");

  if (isNull(nodes_data))
    nodes_data = bn;

  /* get and count the node labels. */
  PROTECT(nodes = getAttrib(nodes_data, R_NamesSymbol));
  nnodes = length(nodes);

  /* collect the children of each node, and match them once. */
  for (i = 0; i < nnodes; i++)
    narcs += length(getListElement(VECTOR_ELT(nodes_data, i), direction));

  PROTECT(labels = allocVector(STRSXP, narcs));
  from = Calloc1D(narcs, sizeof(int));
  to = Calloc1D(narcs, sizeof(int));

  for (i = 0, k = 0; i < nnodes; i++) {

    children = getListElement(VECTOR_ELT(nodes_data, i), direction);

    for (j = 0; j < length(children); j++, k++) {

      SET_STRING_ELT(labels, k, STRING_ELT(children, j));
      from[k] = i;

    }/*FOR*/

  }/*FOR*/

  PROTECT(targets = match(nodes, labels, 0));
  for (k = 0; k < narcs; k++)
    to[k] = INTEGER(targets)[k] - 1;

  /* build the sparse adjacency matrix of the graph. */
  sam = new_sparse_amat(from, to, narcs, nnodes);
  Free1D(from);
  Free1D(to);

  /* allocate the return value, which holds the depth of each node. */
  PROTECT(ordering = allocVector(INTSXP, nnodes));
  depth = INTEGER(ordering);
  memset(depth, '\0', nnodes * sizeof(int));

  reached = Calloc1D(nnodes, sizeof(bool));
  nincoming = Calloc1D(nnodes, sizeof(int));
  queue = Calloc1D(nnodes, sizeof(int));

  if (debugging)
    Rprintf("* starting from the root nodes.\n");

  /* mark the nodes reachable from the root nodes. */
  PROTECT(roots = match(nodes, root_nodes, 0));

  for (i = 0; i < length(roots); i++) {

    k = INTEGER(roots)[i] - 1;
    depth[k] = 1;

    if (!reached[k]) {

      if (debugging)
        Rprintf("  > got root node %s.\n", LABEL(nodes, k));

      reached[k] = TRUE;
      queue[tail++] = k;

    }/*THEN*/

  }/*FOR*/

  while (head < tail) {

    int u = queue[head++];

    for (k = sam.rowptr[u]; k < sam.rowptr[u + 1]; k++) {

      int v = sam.colidx[k];

      nincoming[v]++;

      if (!reached[v]) {

        reached[v] = TRUE;
        queue[tail++] = v;

      }/*THEN*/

    }/*FOR*/

  }/*WHILE*/

  if (debugging)
    Rprintf("* visiting the nodes in topological order.\n");

  /* visit the reachable nodes in topological order, starting from those
   * without incoming arcs. */
  for (i = 0, head = 0, tail = 0; i < nnodes; i++)
    if (reached[i] && (nincoming[i] == 0))
      queue[tail++] = i;

  while (head < tail) {

    int u = queue[head++];

    if (debugging)
      Rprintf("  > node %s is at depth %d.\n", LABEL(nodes, u), depth[u]);

    for (k = sam.rowptr[u]; k < sam.rowptr[u + 1]; k++) {

      int v = sam.colidx[k];

      if (depth[v] < depth[u] + 1)
        depth[v] = depth[u] + 1;

      if (--nincoming[v] == 0)
        queue[tail++] = v;

    }/*FOR*/

  }/*WHILE*/

  if (debugging)
    Rprintf("* all nodes have been visited.\n");

  /* add the node labels to the return value. */
  setAttrib(ordering, R_NamesSymbol, nodes);

  FreeSparseAMAT(sam);
  Free1D(reached);
  Free1D(nincoming);
  Free1D(queue);

  UNPROTECT(5);

  return ordering;

}/*TOPOLOGICAL_ORDERING*/
