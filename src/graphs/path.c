#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../core/uppertriangular.h"
#include "../include/graph.h"
#include "../math/sparse.amat.h"

/* is there a path between two nodes in a (partially directed) graph? */
SEXP has_pdag_path(SEXP from, SEXP to, SEXP amat, SEXP nrow, SEXP nodes,
    SEXP underlying, SEXP exclude_direct, SEXP debug) {

int start = INT(from) - 1, stop = INT(to) - 1, n = INT(nrow);
int *a = INTEGER(amat), *path = NULL, *scratch = NULL;
bool res = FALSE, debugging = isTRUE(debug);
bool notdirect = isTRUE(exclude_direct), ugraph = isTRUE(underlying);

  /* allocate buffers for c_has_path(). */
  path = Calloc1D(n, sizeof(int));
  scratch = Calloc1D(n, sizeof(int));

  res = c_has_path(start, stop, a, n, nodes, ugraph, notdirect,
          path, scratch, debugging);

  Free1D(path);
  Free1D(scratch);

  return ScalarLogical(res);

}/*HAS_PDAG_PATH*/

/* is there a path from 'start' to 'stop', optionally in the underlying
 * undirected graph and ignoring the arc between them? */
bool c_has_path(int start, int stop, int *amat, int n, SEXP nodes,
    bool ugraph, bool notdirect, int *path, int *counter, bool debugging) {

int i = 0, a1 = 0, a2 = 0, path_pos = 0, cur = start;

  /* remove any arc between start and stop if asked to. */
  if (notdirect) {

    a1 = amat[CMC(start, stop, n)];
    a2 = amat[CMC(stop, start, n)];
    amat[CMC(start, stop, n)] = amat[CMC(stop, start, n)] = 0;

  }/*THEN*/

  /* initialize the position counters for the rows of the adjacency matrix. */
  memset(counter, '\0', n * sizeof(int));
  /* initialize the path array. */
  memset(path, '\0', n * sizeof(int));

  /* iterate until the other node is found. */
  while (cur != stop) {

    if (debugging) {

      Rprintf("* currently at '%s'.\n", LABEL(nodes, cur));
      Rprintf("  > current path is:");
      for (int k = 0; k < path_pos; k++)
        Rprintf(" '%s'", LABEL(nodes, path[k]));
      Rprintf(" '%s'\n", LABEL(nodes, cur));

    }/*THEN*/

there:

    /* find the next child of the 'cur' node. */
    for (i = 0; (i < n) && (counter[cur] < n); i++) {

      if (!ugraph) {

        if (amat[CMC(cur, counter[cur], n)] != 0)
          break;

      }/*THEN*/
      else {

        /* if we are looking for a path in the underlying (undirected)
         * graph, check also the symmetric entry of the adjacency matrix. */
        if ((amat[CMC(cur, counter[cur], n)] != 0) ||
            (amat[CMC(counter[cur], cur, n)] != 0))
          break;

      }/*ELSE*/

      counter[cur]++;

    }/*FOR*/

    /* the column indexes range from 0 to n - 1; a counter value of n means
     * that all the children of that node have been visited. */
    if (counter[cur] == n) {

      /* if this node is the first one in the path, the search is finished
       * and the 'stop' node was not found. */
      if (path_pos == 0) {

        /* restore the arc between start and stop. */
        if (notdirect) {

          amat[CMC(start, stop, n)] = a1;
          amat[CMC(stop, start, n)] = a2;

        }/*THEN*/

        return FALSE;

      }/*THEN*/

      if (debugging)
        Rprintf("  > node '%s' has no more children, going back to '%s'.\n",
          LABEL(nodes, cur), LABEL(nodes, path[path_pos - 1]));

      /* this node has no more children, skip back to the previous one. */
      cur = path[--path_pos];
      path[path_pos + 1] = 0;

      goto there;

    }/*THEN*/
    else {

      /* increment the counter to get to the next node to check, unless
       * that one was the last. */
      if (counter[cur] < n)
        counter[cur]++;

      /* do not visit an already visited node. */
      for (i = path_pos - 1; i >= 0; i--) {

        if ((counter[cur] - 1) == path[i]) {

          if (debugging)
            Rprintf("  @ node '%s' already visited, skipping.\n", LABEL(nodes, path[i]));

          goto there;

        }/*THEN*/

      }/*FOR*/

      /* update the path. */
      path[path_pos++] = cur;
      /* the current node is now the child we have just found. */
      cur = counter[cur] - 1;

      if (debugging)
        Rprintf("  > jumping to '%s'.\n", LABEL(nodes, cur));

    }/*ELSE*/

  }/*WHILE*/

  /* restore the arc between start and stop. */
  if (notdirect) {

    amat[CMC(start, stop, n)] = a1;
    amat[CMC(stop, start, n)] = a2;

  }/*THEN*/

  /* node 'stop' has been found, return TRUE. */
  return TRUE;

}/*C_HAS_PATH*/

/* is there a path from 'start' to 'stop' along directed arcs only? */
bool c_directed_path(int start, int stop, int *amat, int n, SEXP nodes,
    int *path, int *counter, bool debugging) {

int i = 0, path_pos = 0, cur = start;

  /* initialize the position counters for the rows of the adjacency matrix. */
  memset(counter, '\0', n * sizeof(int));
  /* initialize the path array. */
  memset(path, '\0', n * sizeof(int));

  /* iterate until the other node is found. */
  while (cur != stop) {

    if (debugging) {

      Rprintf("* currently at '%s'.\n", LABEL(nodes, cur));
      Rprintf("  > current path is:");
      for (int k = 0; k < path_pos; k++)
        Rprintf(" '%s'", LABEL(nodes, path[k]));
      Rprintf(" '%s'\n", LABEL(nodes, cur));

    }/*THEN*/

there:

    /* find the next child of the 'cur' node. */
    for (i = 0; (i < n) && (counter[cur] < n); i++) {

      if ((amat[CMC(cur, counter[cur], n)] != 0) &&
          (amat[CMC(counter[cur], cur, n)] == 0))
        break;

      counter[cur]++;

    }/*FOR*/

    /* the column indexes range from 0 to n - 1; a counter value of n means
     * that all the children of that node have been visited. */
    if (counter[cur] == n) {

      /* if this node is the first one in the path, the search is finished
       * and the 'stop' node was not found. */
      if (path_pos == 0)
        return FALSE;

      if (debugging)
        Rprintf("  > node '%s' has no more children, going back to '%s'.\n",
          LABEL(nodes, cur), LABEL(nodes, path[path_pos - 1]));

      /* this node has no more children, skip back to the previous one. */
      cur = path[--path_pos];
      path[path_pos + 1] = 0;

      goto there;

    }/*THEN*/
    else {

      /* increment the counter to get to the next node to check, unless
       * that one was the last. */
      if (counter[cur] < n)
        counter[cur]++;

      /* do not visit an already visited node. */
      for (i = path_pos - 1; i >= 0; i--) {

        if ((counter[cur] - 1) == path[i]) {

          if (debugging)
            Rprintf("  @ node '%s' already visited, skipping.\n", LABEL(nodes, path[i]));

          goto there;

        }/*THEN*/

      }/*FOR*/

      /* update the path. */
      path[path_pos++] = cur;
      /* the current node is now the child we have just found. */
      cur = counter[cur] - 1;

      if (debugging)
        Rprintf("  > jumping to '%s'.\n", LABEL(nodes, cur));

    }/*ELSE*/

  }/*WHILE*/

  /* node 'stop' has been found, return TRUE. */
  return TRUE;

}/*C_DIRECTED_PATH*/

/* is there a path between two nodes in an undirected graph stored as an upper
 * triangular matrix? */
int c_uptri3_path(short int *uptri, int *depth, int from, int to, int nnodes,
    SEXP nodes, bool debugging) {

int i = 0, j = 0, d = 0;

  /* reset the depth counter for all the nodes. */
  memset(depth, '\0', nnodes * sizeof(int));
  depth[from] = 1;

  /* visit the nodes one depth level at a time. */
  for (d = 1; d <= nnodes; d++) {

    if (debugging)
      Rprintf("* considering depth %d.\n", d);

    for (i = 0; i < nnodes; i++) {

      /* skip the nodes that are not at the current depth level. */
      if (depth[i] != d)
        continue;

      if (debugging)
        Rprintf("  > found node %s.\n", LABEL(nodes, i));

      for (j = 0; j < nnodes; j++) {

        /* the diagonal is not stored, and non-adjacent nodes are skipped. */
        if (i == j)
          continue;
        if (uptri[UPTRI3(i + 1, j + 1, nnodes)] != 1)
          continue;

        /* skip the nodes that have already been visited. */
        if (depth[j] != 0) {

          if (debugging)
            Rprintf("  @ node '%s' already visited, skipping.\n", LABEL(nodes, j));

          continue;

        }/*THEN*/

        if (j == to) {

          /* the destination has been reached. */
          if (debugging)
            Rprintf("  @ arrived at node %s, exiting.\n", LABEL(nodes, to));

          return TRUE;

        }/*THEN*/
        else {

          /* otherwise, add the node to the next depth level. */
          depth[j] = d + 1;

        }/*ELSE*/

        if (debugging)
          Rprintf("  > added node %s at depth %d.\n", LABEL(nodes, j), d + 1);

      }/*FOR*/

    }/*FOR*/

  }/*FOR*/

  return FALSE;

}/*C_UPTRI3_PATH*/

/* is there a path from 'start' to 'stop' in the sparse matrix? */
bool c_has_path_sparse(sparse_amat sam, int start, int stop, bool notdirect,
    int *stack, int *visited) {

int top = 0, u = 0, v = 0, p = 0;

  if (start == stop)
    return true;

  memset(visited, '\0', sam.dim * sizeof(int));
  stack[top++] = start;
  visited[start] = 1;

  while (top > 0) {

    u = stack[--top];

    for (p = sam.rowptr[u]; p < sam.rowptr[u + 1]; p++) {

      v = sam.colidx[p];

      /* ignore the direct edge(s) between start and stop. */
      if (notdirect &&
          (((u == start) && (v == stop)) || ((u == stop) && (v == start))))
        continue;

      if (v == stop)
        return true;

      if (visited[v] == 0) {

        visited[v] = 1;
        stack[top++] = v;

      }/*THEN*/

    }/*FOR*/

  }/*WHILE*/

  return false;

}/*C_HAS_PATH_SPARSE*/

/* is there a path between two nodes in an arc set? */
SEXP arcs_has_path(SEXP from, SEXP to, SEXP arcs, SEXP nodes,
    SEXP exclude_direct) {

sparse_amat sam = { 0 };
int start = INT(from) - 1, stop = INT(to) - 1, nnodes = length(nodes);
int *stack = NULL, *visited = NULL;
bool res = false, notdirect = isTRUE(exclude_direct);

  sam = sparse_amat_from_arcs(arcs, nodes, FALSE);
  stack = Calloc1D(nnodes, sizeof(int));
  visited = Calloc1D(nnodes, sizeof(int));

  res = c_has_path_sparse(sam, start, stop, notdirect, stack, visited);

  Free1D(stack);
  Free1D(visited);
  FreeSparseAMAT(sam);

  return ScalarLogical(res);

}/*ARCS_HAS_PATH*/

