#include "../include/rcore.h"
#include "../core/allocations.h"
#include "../include/graph.h"

/* build the return value, either a boolean or the nodes that may be part of a
 * cycle. */
static SEXP build_return_array(SEXP nodes, bool *skip, int nrow,
    int check_status, SEXP return_nodes) {

int i = 0, j = 0;
SEXP res;

  if (check_status < 3) {

    if (isTRUE(return_nodes))
      return allocVector(STRSXP, 0);
    else
      return ScalarLogical(TRUE);

  }/*THEN*/
  else {

    if (isTRUE(return_nodes)) {

      PROTECT(res = allocVector(STRSXP, check_status));

      for (i = 0; i < nrow; i++)
        if (!skip[i])
          SET_STRING_ELT(res, j++, STRING_ELT(nodes, i));

      UNPROTECT(1);

      return res;

    }/*THEN*/
    else {

      return ScalarLogical(FALSE);

    }/*ELSE*/

  }/*ELSE*/

}/*BUILD_RETURN_ARRAY*/

/* find the first undirected arc in the adjacency matrix. */
static bool first_undirected_arc(int *a, int n, int *from, int *to) {

  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++)
      if (a[CMC(i, j, n)] * a[CMC(j, i, n)] == 1) {

        *from = i;
        *to = j;
        return TRUE;

      }/*THEN*/

  return FALSE;

}/*FIRST_UNDIRECTED_ARC*/

/* based on proposition 1.4.2 in "Digraphs Theory, Algorithms and Applications"
 * by Bang-Jensen and Gutin, page 13. */
SEXP is_acyclic(SEXP arcs, SEXP nodes, SEXP return_nodes,
    SEXP directed, SEXP debug) {

int i = 0, j = 0, z = 0;
int nrow = length(nodes);
int check_status = nrow, check_status_old = nrow;
int *rowsums = NULL, *colsums = NULL, *crossprod = NULL, *a = NULL;
int *path = NULL, *scratch = NULL;
bool *skip = NULL;
bool debugging = isTRUE(debug);
SEXP amat, res;

  /* build the adjacency matrix from the arc set. */
  if (debugging)
    Rprintf("* building the adjacency matrix.\n");

  PROTECT(amat = arcs2amat(arcs, nodes));
  a = INTEGER(amat);

  /* remove undirected arcs, to look only for cycles of directed arcs. */
  if (isTRUE(directed)) {

    for (i = 0; i < nrow; i++)
      for (j = 0; j < nrow; j++)
        if ((a[CMC(i, j, nrow)] == 1) && (a[CMC(j, i, nrow)] == 1))
          a[CMC(i, j, nrow)] = a[CMC(j, i, nrow)] = 0;

  }/*THEN*/

  /* initialize the status, {row,col}sums and crossprod arrays. */
  skip = Calloc1D(nrow, sizeof(bool));
  rowsums = Calloc1D(nrow, sizeof(int));
  colsums = Calloc1D(nrow, sizeof(int));
  crossprod = Calloc1D(nrow, sizeof(int));

  /* allocate buffers for c_has_path(). */
  path = Calloc1D(nrow, sizeof(int));
  scratch = Calloc1D(nrow, sizeof(int));

  if (debugging)
    Rprintf("* checking whether the partially directed graph is acyclic.\n");

  /* each iteration removes a node or an undirected arc, or stops. */
  while (check_status >= 3) {

    z++;

    if (debugging)
      Rprintf("* beginning iteration %d.\n", z);

    for (i = 0; i < nrow; i++) {

      /* skip known-good nodes. */
      if (skip[i])
        continue;

      /* reset and update row and column totals. */
      rowsums[i] = colsums[i] = crossprod[i] = 0;

      /* compute row and column totals for the i-th node. */
      for (j = 0; j < nrow; j++) {

        rowsums[i] += a[CMC(i, j, nrow)];
        colsums[i] += a[CMC(j, i, nrow)];
        crossprod[i] += a[CMC(i, j, nrow)] * a[CMC(j, i, nrow)];

      }/*FOR*/

there:

      if (debugging)
        Rprintf("  > checking node %s (%d child(ren), %d parent(s), %d neighbours).\n",
          LABEL(nodes, i), rowsums[i], colsums[i], crossprod[i]);

      /* root and leaf nodes are not part of any cycle. */
      if (((rowsums[i] == 0) || (colsums[i] == 0)) ||
          ((crossprod[i] == 1) && (rowsums[i] == 1) && (colsums[i] == 1))) {

        if (debugging)
          Rprintf("  @ node %s is not part of a cycle.\n", LABEL(nodes, i));

        /* update the adjacency matrix and the row/column totals. */
        for (j = 0; j < nrow; j++)
          a[CMC(i, j, nrow)] = a[CMC(j, i, nrow)] = 0;

        rowsums[i] = colsums[i] = crossprod[i] = 0;

        /* mark the node as good. */
        skip[i] = TRUE;
        check_status--;

      }/*THEN*/
      else if (crossprod[i] == 1) {

        /* find the other endpoint of the undirected arc. */
        for (j = 0; j < i; j++)
          if (a[CMC(i, j, nrow)] * a[CMC(j, i, nrow)] == 1)
            break;

        /* the other endpoint comes later, its totals are not updated yet. */
        if (i == j)
          continue;

        if (((colsums[i] == 1) && (colsums[j] == 1)) ||
            ((rowsums[i] == 1) && (rowsums[j] == 1))) {

          if (debugging)
            Rprintf("  @ arc %s - %s is not part of a cycle.\n", LABEL(nodes, i), LABEL(nodes, j));

          /* update the adjacency matrix and the row/column totals. */
          a[CMC(i, j, nrow)] = a[CMC(j, i, nrow)] = 0;
          crossprod[i] = 0;
          rowsums[i]--;
          colsums[i]--;
          rowsums[j]--;
          colsums[j]--;

          /* back to the first check, undirected arcs may now be resolved. */
          if ((rowsums[i] == 0) || (colsums[i] == 0))
            goto there;

        }/*THEN*/

      }/*THEN*/

    }/*FOR*/

    /* at least three nodes are needed to have a cycle. */
    if (check_status < 3) {

      if (debugging)
        Rprintf("  @ at least three nodes are needed to have a cycle.\n");

      break;

    }/*THEN*/

    /* three or more bad nodes and no change: stuck on a cycle. */
    if (check_status_old == check_status) {

      if (debugging)
        Rprintf("  @ no change in the last iteration.\n");

      /* without undirected arcs, there are no false positives. */
      if (!first_undirected_arc(a, nrow, &i, &j))
        break;

      /* remove the arc while testing it, or it is a path itself. */
      a[CMC(i, j, nrow)] = a[CMC(j, i, nrow)] = 0;

      /* if the arc is part of a cycle, give up and return. */
      if (c_has_path(i, j, a, nrow, nodes, FALSE, TRUE, path, scratch,
            FALSE) ||
          c_has_path(j, i, a, nrow, nodes, FALSE, TRUE, path, scratch,
            FALSE))
        break;

      if (debugging)
        Rprintf("  @ arc %s - %s is not part of any cycle, removing.\n", LABEL(nodes, i), LABEL(nodes, j));

    }/*THEN*/

    check_status_old = check_status;

  }/*WHILE*/

  res = build_return_array(nodes, skip, nrow, check_status, return_nodes);

  Free1D(skip);
  Free1D(rowsums);
  Free1D(colsums);
  Free1D(crossprod);
  Free1D(path);
  Free1D(scratch);

  UNPROTECT(1);

  return res;

}/*IS_ACYCLIC*/

