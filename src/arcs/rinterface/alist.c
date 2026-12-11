#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../minimal/common.h"
#include "../../minimal/strings.h"

/* convert an arc set to an edge list. */
SEXP arcs2alist(SEXP arcs, SEXP nodes, SEXP nid, SEXP sublist, SEXP parents) {

int i = 0, j = 0, k = 0, nnodes = length(nodes), narcs = length(arcs)/2;
int *coords = NULL, *adjacent = NULL, *filled = NULL;
bool up = isTRUE(parents), num_id = isTRUE(nid), sub = isTRUE(sublist);
SEXP try, alist, edges, temp, temp_name = R_NilValue;

  /* allocate the return value. */
  PROTECT(alist = allocVector(VECSXP, nnodes));
  /* set the node names. */
  setAttrib(alist, R_NamesSymbol, nodes);

  /* the names of the sublists. */
  if (sub)
    PROTECT(temp_name = mkString("edges"));

  /* allocate the scratch space to keep track of adjacent nodes. */
  adjacent = Calloc1D(nnodes, sizeof(int));
  filled = Calloc1D(nnodes, sizeof(int));

  /* match the node labels in the arc set. */
  PROTECT(try = match(nodes, arcs, 0));
  coords = INTEGER(try);

  for (i = 0; i < narcs; i++)
    adjacent[coords[i + up * narcs] - 1]++;

  /* allocate the edge arrays. */
  for (i = 0; i < nnodes; i++)
    SET_VECTOR_ELT(alist, i,
      allocVector(num_id ? INTSXP : STRSXP, adjacent[i]));

  /* copy the coordinates or the labels of adjacent nodes. */
  for (i = 0; i < narcs; i++) {

    k = coords[i + up * narcs] - 1;
    j = (1 - up) * narcs + i;
    edges = VECTOR_ELT(alist, k);

    if (num_id)
      INTEGER(edges)[filled[k]++] = coords[j];
    else
      SET_STRING_ELT(edges, filled[k]++, STRING_ELT(arcs, j));

  }/*FOR*/

  /* allocate and set up the "edge" sublists for graphNEL. */
  if (sub) {

    for (i = 0; i < nnodes; i++) {

      PROTECT(temp = allocVector(VECSXP, 1));
      setAttrib(temp, R_NamesSymbol, temp_name);
      SET_VECTOR_ELT(temp, 0, VECTOR_ELT(alist, i));
      SET_VECTOR_ELT(alist, i, temp);
      UNPROTECT(1);

    }/*FOR*/

  }/*THEN*/

  Free1D(adjacent);
  Free1D(filled);

  if (sub)
    UNPROTECT(3);
  else
    UNPROTECT(2);

  return alist;

}/*ARCS2ALIST*/

/* convert an edge list to an arc set. */
SEXP alist2arcs(SEXP alist, SEXP parents) {

int i = 0, j = 0, k = 0, n = length(alist), narcs = 0;
bool up = isTRUE(parents);
SEXP from, adjacent, nodes, arcs;

  /* count how many arcs are present in the graph. */
  for (i = 0; i < n; i++)
    narcs += length(VECTOR_ELT(alist, i));

  /* allocate and initialize the return value. */
  PROTECT(arcs = allocMatrix(STRSXP, narcs, 2));
  setDimNames(arcs, R_NilValue, mkStringVec(2, "from", "to"));

  nodes = getAttrib(alist, R_NamesSymbol);

  for (i = 0; i < n; i++) {

    /* the node and its adjacent nodes. */
    from = STRING_ELT(nodes, i);
    adjacent = VECTOR_ELT(alist, i);

    /* fill the return value. */
    for (j = 0; j < length(adjacent); j++) {

      SET_STRING_ELT(arcs, k + narcs * up, from);
      SET_STRING_ELT(arcs, k + narcs * (1 - up), STRING_ELT(adjacent, j));
      k++;

    }/*FOR*/

  }/*FOR*/

  UNPROTECT(1);

  return arcs;

}/*ALIST2ARCS*/
