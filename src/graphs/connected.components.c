#include "../include/rcore.h"
#include "../core/allocations.h"
#include "graphs.h"

/* identify the connected components in an undirected graph. */
int ug_connected_components(int *amat, const char **labels, int nnodes,
    int **buffer, int *buflen, bool debugging) {

int *queue = NULL, *membership = NULL, nelements = 0, ncomponents = 0;
int head = 0, tail = 0;
bool *visited = NULL;

  /* status vector for the nodes. */
  visited = Calloc1D(nnodes, sizeof(bool));
  /* queue of the breadth-first search, and component of each node. */
  queue = Calloc1D(nnodes, sizeof(int));
  membership = Calloc1D(nnodes, sizeof(int));

  for (int i = 0; i < nnodes; i++) {

    /* skip nodes in the components found so far. */
    if (visited[i])
      continue;

    if (debugging)
      Rprintf("* checking node %s.\n", labels[i]);

    /* breadth-first search of the component of the node. */
    head = tail = 0;
    visited[i] = TRUE;
    queue[tail++] = i;

    while (head < tail) {

      int u = queue[head++];

      membership[u] = ncomponents;

      /* queue the neighbours that have not been visited yet. */
      for (int v = 0; v < nnodes; v++) {

        if ((amat[CMC(u, v, nnodes)] != 0) && !visited[v]) {

          visited[v] = TRUE;
          queue[tail++] = v;

        }/*THEN*/

      }/*FOR*/

    }/*WHILE*/

    /* save the elements of the connected component. */
    nelements = tail;
    buffer[ncomponents] = Calloc1D(nelements, sizeof(int));
    buflen[ncomponents] = nelements;
    for (int k = i, l = 0; k < nnodes; k++)
      if (visited[k] && (membership[k] == ncomponents))
        buffer[ncomponents][l++] = k;

    if (debugging) {

      Rprintf("  @ connected component %d, %d nodes:\n",
        ncomponents + 1, nelements);
      Rprintf("    > nodes:");
      for (int k = 0; k < buflen[ncomponents]; k++)
        Rprintf(" %s", labels[buffer[ncomponents][k]]);
      Rprintf("\n");

    }/*THEN*/

    ncomponents++;

  }/*FOR*/

  Free1D(visited);
  Free1D(queue);
  Free1D(membership);

  return ncomponents;

}/*UG_CONNECTED_COMPONENTS*/

