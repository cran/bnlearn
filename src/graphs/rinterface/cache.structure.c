#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../include/bn.h"
#include "../../math/sparse.amat.h"
#include "../../minimal/strings.h"

#define BLANKET   1
#define NEIGHBOUR 2
#define PARENT    3
#define CHILD     4

static SEXP sparse_cache_node_structure(int cur, SEXP nodes, sparse_amat out,
    sparse_amat in, int *status, bool debugging);
static SEXP build_node_structure(int cur, SEXP nodes, int nrow, int *status,
    bool debugging);

/* compute the cached values for all nodes from the arc set. */
SEXP cache_structure(SEXP nodes, SEXP arcs, SEXP debug) {

int i = 0, length_nodes = length(nodes);
int *status = NULL;
bool debugging = isTRUE(debug);
sparse_amat out = { 0 }, in = { 0 };
SEXP bn, temp;

  /* allocate the list and set its attributes. */
  PROTECT(bn = allocVector(VECSXP, length_nodes));
  setAttrib(bn, R_NamesSymbol, nodes);

  /* allocate and initialize the status vector. */
  status = Calloc1D(length_nodes, sizeof(int));

  /* build the children and the parents of each node from the arcs. */
  out = sparse_amat_from_arcs(arcs, nodes, FALSE);
  in = sparse_amat_from_arcs(arcs, nodes, TRUE);

  if (debugging)
    Rprintf("* (re)building cached information about network structure.\n");

  /* populate the list with nodes' data. */
  for (i = 0; i < length_nodes; i++) {

    memset(status, '\0', sizeof(int) * length_nodes);

    temp = sparse_cache_node_structure(i, nodes, out, in, status, debugging);

    SET_VECTOR_ELT(bn, i, temp);

  }/*FOR*/

  UNPROTECT(1);

  FreeSparseAMAT(out);
  FreeSparseAMAT(in);
  Free1D(status);

  return bn;

}/*CACHE_STRUCTURE*/

/* compute the cached values for all nodes from a dense adjacency matrix. */
SEXP amat_cache_structure(SEXP nodes, SEXP amat, SEXP debug) {

int i = 0, length_nodes = length(nodes);
int *status = NULL, *a = INTEGER(amat);
bool debugging = isTRUE(debug);
SEXP bn, temp;

  /* allocate the list and set its attributes. */
  PROTECT(bn = allocVector(VECSXP, length_nodes));
  setAttrib(bn, R_NamesSymbol, nodes);

  /* allocate and initialize the status vector. */
  status = Calloc1D(length_nodes, sizeof(int));

  if (debugging)
    Rprintf("* (re)building cached information about network structure.\n");

  /* populate the list with nodes' data. */
  for (i = 0; i < length_nodes; i++) {

    memset(status, '\0', sizeof(int) * length_nodes);

    temp = amat_cache_node_structure(i, nodes, a, length_nodes, status,
             debugging);

    SET_VECTOR_ELT(bn, i, temp);

  }/*FOR*/

  UNPROTECT(1);

  Free1D(status);

  return bn;

}/*AMAT_CACHE_STRUCTURE*/

/* compute the cached values for a single node. */
SEXP cache_partial_structure(SEXP nodes, SEXP target, SEXP arcs, SEXP debug) {

int i = 0, length_nodes = length(nodes);
const char *t = CHAR(STRING_ELT(target, 0));
int *status = NULL;
bool debugging = isTRUE(debug);
sparse_amat out = { 0 }, in = { 0 };
SEXP cached;

  if (debugging)
    Rprintf("* (re)building cached information about node %s.\n", t);

  /* allocate and initialize the status vector. */
  status = Calloc1D(length_nodes, sizeof(int));

  /* find the position of the node. */
  for (i = 0; i < length_nodes; i++)
    if (!strcmp(t, CHAR(STRING_ELT(nodes, i))))
      break;

  /* build the children and the parents of each node from the arcs. */
  out = sparse_amat_from_arcs(arcs, nodes, FALSE);
  in = sparse_amat_from_arcs(arcs, nodes, TRUE);

  /* return the corresponding part of the bn structure. */
  cached = sparse_cache_node_structure(i, nodes, out, in, status, debugging);

  FreeSparseAMAT(out);
  FreeSparseAMAT(in);
  Free1D(status);

  return cached;

}/*CACHE_PARTIAL_STRUCTURE*/

/* classify the nodes around a node from its children and parents. */
static SEXP sparse_cache_node_structure(int cur, SEXP nodes, sparse_amat out,
    sparse_amat in, int *status, bool debugging) {

int i = 0, k = 0, nrow = out.dim;
int p = out.rowptr[cur], pend = out.rowptr[cur + 1];
int q = in.rowptr[cur], qend = in.rowptr[cur + 1];
int next_out = 0, next_in = 0;

  if (debugging)
    Rprintf("* node %s.\n", LABEL(nodes, cur));

  while ((p < pend) || (q < qend)) {

    next_out = (p < pend) ? out.colidx[p] : nrow;
    next_in = (q < qend) ? in.colidx[q] : nrow;

    if (next_out < next_in) {

      /* cur -> i but not i -> cur, then i is a child. */
      i = next_out;
      p++;

      if (debugging)
        Rprintf("  > found child %s.\n", LABEL(nodes, i));

      status[i] = CHILD;

      /* check whether this child has any other parent. */
      for (int r = in.rowptr[i]; r < in.rowptr[i + 1]; r++) {

        k = in.colidx[r];

        if ((k != cur) && !has_arc(out, i, k)) {

          /* don't mark a neighbour as in the Markov blanket. */
          if (status[k] <= BLANKET) {

            status[k] = BLANKET;

            if (debugging)
              Rprintf("  > found node %s in Markov blanket.\n", LABEL(nodes, k));

          }/*THEN*/

        }/*THEN*/

      }/*FOR*/

    }/*THEN*/
    else if (next_out == next_in) {

      /* both cur -> i and i -> cur, then i -- cur. */
      i = next_out;
      p++;
      q++;

      if (debugging)
        Rprintf("  > found neighbour %s.\n", LABEL(nodes, i));

      status[i] = NEIGHBOUR;

    }/*THEN*/
    else {

      /* i -> cur but not cur -> i, then i is a parent. */
      i = next_in;
      q++;

      if (debugging)
        Rprintf("  > found parent %s.\n", LABEL(nodes, i));

      status[i] = PARENT;

    }/*ELSE*/

  }/*WHILE*/

  return build_node_structure(cur, nodes, nrow, status, debugging);

}/*SPARSE_CACHE_NODE_STRUCTURE*/

/* classify the nodes around a single node from a dense adjacency matrix. */
SEXP amat_cache_node_structure(int cur, SEXP nodes, int *amat, int nrow,
    int *status, bool debugging) {

int i = 0, j = 0;

  if (debugging)
    Rprintf("* node %s.\n", LABEL(nodes, cur));

  for (i = 0; i < nrow; i++) {

    if (amat[CMC(cur, i, nrow)] == 1) {

      if (amat[CMC(i, cur, nrow)] == 0) {

        /* if a[i,j] = 1 and a[j,i] = 0, then i -> j. */
        if (debugging)
          Rprintf("  > found child %s.\n", LABEL(nodes, i));

        status[i] = CHILD;

        /* check whether this child has any other parent. */
        for (j = 0; j < nrow; j++) {

          if ((amat[CMC(j, i, nrow)] == 1) && (amat[CMC(i, j, nrow)] == 0)
                && (j != cur)) {

            /* don't mark a neighbour as in the Markov blanket. */
            if (status[j] <= BLANKET) {

              status[j] = BLANKET;

              if (debugging)
                Rprintf("  > found node %s in Markov blanket.\n", LABEL(nodes, j));

            }/*THEN*/

          }/*THEN*/

        }/*FOR*/

      }/*THEN*/
      else {

        /* if a[i,j] = 1 and a[j,i] = 1, then i -- j. */
        if (debugging)
          Rprintf("  > found neighbour %s.\n", LABEL(nodes, i));

        status[i] = NEIGHBOUR;

      }/*ELSE*/

    }/*THEN*/
    else {

      if (amat[CMC(i, cur, nrow)] == 1) {

        /* if a[i,j] = 0 and a[j,i] = 1, then i <- j. */
        if (debugging)
          Rprintf("  > found parent %s.\n", LABEL(nodes, i));

        status[i] = PARENT;

      }/*THEN*/

    }/*ELSE*/

  }/*FOR*/

  return build_node_structure(cur, nodes, nrow, status, debugging);

}/*AMAT_CACHE_NODE_STRUCTURE*/

/* build the cached values of a single node from the status of the others. */
static SEXP build_node_structure(int cur, SEXP nodes, int nrow, int *status,
    bool debugging) {

int i = 0, j = 0;
int num_parents = 0, num_children = 0, num_neighbours = 0, num_blanket = 0;
SEXP structure, mb, nbr, children, parents;

  /* count how many nodes fall in each category. */
  for (i = 0; i < nrow; i++) {

    switch (status[i]) {

      case CHILD:
        /* a child is also a neighbour and belongs in the Markov blanket. */
        num_children++;
        num_neighbours++;
        num_blanket++;
        break;
      case PARENT:
        /* the same goes for a parent. */
        num_parents++;
        num_neighbours++;
        num_blanket++;
        break;
      case NEIGHBOUR:
        /* not known to be a parent or a child, but certainly a neighbour. */
        num_neighbours++;
        num_blanket++;
        break;
      case BLANKET:
        num_blanket++;
        break;
      default:
        /* this node is not even in the Markov blanket. */
        break;

    }/*SWITCH*/

  }/*FOR*/

  if (debugging)
    Rprintf("  > node %s has %d parent(s), %d child(ren), %d neighbour(s) and %d nodes in the Markov blanket.\n",
      LABEL(nodes, cur), num_parents, num_children, num_neighbours,
      num_blanket);

  /* allocate the list and set its attributes. */
  PROTECT(structure = allocVector(VECSXP, 4));
  setAttrib(structure, R_NamesSymbol,
    mkStringVec(4, "mb", "nbr", "parents", "children"));

  /* allocate and fill the "children" element of the list. */
  PROTECT(children = allocVector(STRSXP, num_children));
  for (i = 0, j = 0; (i < nrow) && (j < num_children); i++)
    if (status[i] == CHILD)
      SET_STRING_ELT(children, j++, STRING_ELT(nodes, i));

  /* allocate and fill the "parents" element of the list. */
  PROTECT(parents = allocVector(STRSXP, num_parents));
  for (i = 0, j = 0; (i < nrow) && (j < num_parents); i++)
    if (status[i] == PARENT)
      SET_STRING_ELT(parents, j++, STRING_ELT(nodes, i));

  /* allocate and fill the "nbr" element of the list. */
  PROTECT(nbr = allocVector(STRSXP, num_neighbours));
  for (i = 0, j = 0; (i < nrow) && (j < num_neighbours); i++)
    if (status[i] >= NEIGHBOUR)
      SET_STRING_ELT(nbr, j++, STRING_ELT(nodes, i));

  /* allocate and fill the "mb" element of the list. */
  PROTECT(mb = allocVector(STRSXP, num_blanket));
  for (i = 0, j = 0; (i < nrow) && (j < num_blanket); i++)
    if (status[i] >= BLANKET)
      SET_STRING_ELT(mb, j++, STRING_ELT(nodes, i));

  /* attach the string vectors to the list. */
  SET_VECTOR_ELT(structure, 0, mb);
  SET_VECTOR_ELT(structure, 1, nbr);
  SET_VECTOR_ELT(structure, 2, parents);
  SET_VECTOR_ELT(structure, 3, children);

  UNPROTECT(5);

  return structure;

}/*BUILD_NODE_STRUCTURE*/

