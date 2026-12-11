#include "../../include/rcore.h"
#include "../../include/graph.h"
#include "../../minimal/common.h"
#include "../../minimal/strings.h"

SEXP arcs2coords_matrix(SEXP arcs, SEXP nodes, bool uptri);
SEXP arcs2coords_dataframe(SEXP arcs, SEXP nodes, bool uptri);

/* convert an arc set to an adjacency matrix. */
SEXP arcs2amat(SEXP arcs, SEXP nodes) {

int k = 0, nrow = length(arcs) / 2, dims = length(nodes);
int *res = NULL, *coords = NULL;
SEXP result, try;

  /* allocate and initialize the adjacency matrix. */
  PROTECT(result = allocMatrix(INTSXP, dims, dims));
  res = INTEGER(result);
  memset(res, 0, sizeof(int) * dims * dims);

  /* set rownames and colnames to the node labels. */
  setDimNames(result, nodes, nodes);

  /* nothing to do if there are no arcs. */
  if (nrow == 0) {

    UNPROTECT(1);
    return result;

  }/*THEN*/

  /* match the node labels in the arc set. */
  PROTECT(try = match(nodes, arcs, 0));
  coords = INTEGER(try);

  for (k = 0; k < nrow; k++)
    res[CMC(coords[k] - 1, coords[k + nrow] - 1, dims)] = 1;

  UNPROTECT(2);

  return result;

}/*ARCS2AMAT*/

/* convert an adjacency matrix to an arc set. */
SEXP amat2arcs(SEXP amat, SEXP nodes) {

int i = 0, j = 0, k = 0, nrow = length(nodes), narcs = 0;
int *a = INTEGER(amat);
SEXP arcs;

  /* count the number of arcs in the adjacency matrix. */
  for (i = 0; i < nrow; i++) {

    for (j = 0; j < nrow; j++) {

      if (a[CMC(i, j, nrow)] == 1)
        narcs++;

    }/*FOR*/

  }/*FOR*/

  /* allocate the arc set and set the column names. */
  PROTECT(arcs = allocMatrix(STRSXP, narcs, 2));
  setDimNames(arcs, R_NilValue, mkStringVec(2, "from", "to"));

  /* if there are no arcs, return an empty arc set. */
  if (narcs == 0) {

    UNPROTECT(1);
    return arcs;

  }/*THEN*/

  /* fill the arc set with the labels in 'nodes', not the matrix dimnames. */
  for (i = 0; i < nrow; i++) {

    for (j = 0; j < nrow; j++) {

      if (a[CMC(i, j, nrow)] == 1) {

        SET_STRING_ELT(arcs, k, STRING_ELT(nodes, i));
        SET_STRING_ELT(arcs, k + narcs, STRING_ELT(nodes, j));
        k++;

      }/*THEN*/

      /* no more arcs, get out of both loops. */
      if (k == narcs)
        goto end;

    }/*FOR*/

  }/*FOR*/

end:

  UNPROTECT(1);

  return arcs;

}/*AMAT2ARCS*/

/* compute the CMC or UPTRI3 coordinates of the arcs in an arc set. */
SEXP arcs2coords(SEXP arcs, SEXP nodes, bool uptri) {

  switch(TYPEOF(arcs)) {

    case STRSXP:
      return arcs2coords_matrix(arcs, nodes, uptri);

    case VECSXP:
      return arcs2coords_dataframe(arcs, nodes, uptri);

  }/*SWITCH*/

  return R_NilValue;

}/*ARCS2COORDS*/

/* compute the coordinates of the arcs in an arc matrix. */
SEXP arcs2coords_matrix(SEXP arcs, SEXP nodes, bool uptri) {

int narcs = length(arcs)/2, nnodes = length(nodes);
int *temp = NULL, *coords_el = NULL;
SEXP matched, coords;

  /* match the labels of the nodes. */
  PROTECT(matched = match(nodes, arcs, 0));
  temp = INTEGER(matched);

  /* allocate the integer array to hold the coordinates. */
  PROTECT(coords = allocVector(INTSXP, narcs));
  coords_el = INTEGER(coords);

  c_arcs2coords(narcs, nnodes, temp, temp + narcs, coords_el, uptri);

  UNPROTECT(2);

  return coords;

}/*ARCS2COORDS_MATRIX*/

/* compute the coordinates of the arcs in an arc data frame. */
SEXP arcs2coords_dataframe(SEXP arcs, SEXP nodes, bool uptri) {

int narcs = length(VECTOR_ELT(arcs, 0)), nnodes = length(nodes);
int *temp1 = NULL, *temp2 = NULL, *coords_el = NULL;
SEXP matched1, matched2, coords;

  /* match the labels in the first column. */
  PROTECT(matched1 = match(nodes, VECTOR_ELT(arcs, 0), 0));
  temp1 = INTEGER(matched1);
  /* match the labels in the second column. */
  PROTECT(matched2 = match(nodes, VECTOR_ELT(arcs, 1), 0));
  temp2 = INTEGER(matched2);

  /* allocate the integer array to hold the coordinates. */
  PROTECT(coords = allocVector(INTSXP, narcs));
  coords_el = INTEGER(coords);

  c_arcs2coords(narcs, nnodes, temp1, temp2, coords_el, uptri);

  UNPROTECT(3);

  return coords;

}/*ARCS2COORDS_DATAFRAME*/
