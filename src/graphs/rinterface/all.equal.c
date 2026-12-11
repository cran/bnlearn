#include "../../include/rcore.h"
#include "../../core/sort.h"
#include "../../include/graph.h"
#include "../../minimal/common.h"

/* compare the nodes and the arcs of two networks. */
SEXP all_equal_bn(SEXP target, SEXP current) {

int nnodes = 0, narcs = 0;
int *t = NULL, *c = NULL;
SEXP tnodes, cnodes, cmatch, tarcs, carcs, thash, chash;

  /* get the node set of each network. */
  PROTECT(tnodes = getAttrib(getListElement(target, "nodes"), R_NamesSymbol));
  PROTECT(cnodes = getAttrib(getListElement(current, "nodes"), R_NamesSymbol));

  /* first check: node sets must have the same size. */
  if (length(tnodes) != length(cnodes)) {

    UNPROTECT(2);

    return mkString("Different number of nodes");

  }/*THEN*/

  nnodes = length(tnodes);

  /* second check: node sets must contain the same node labels. */
  PROTECT(cmatch = match(tnodes, cnodes, 0));
  c = INTEGER(cmatch);
  /* sorting takes care of different node orderings. */
  i_sort(c, NULL, nnodes);

  /* check that all the nodes in the first network are in the second. */
  for (int i = 0; i < nnodes; i++) {

    if (c[i] != i + 1) {

      UNPROTECT(3);

      return mkString("Different node sets");

    }/*THEN*/

  }/*FOR*/

  UNPROTECT(1);

  /* get the arc set of each network. */
  tarcs = getListElement(target, "arcs");
  carcs = getListElement(current, "arcs");

  /* third check: arc sets must have the same size. */
  if (length(tarcs) != length(carcs)) {

    UNPROTECT(2);

    return mkString("Different number of directed/undirected arcs");

  }/*THEN*/

  narcs = length(tarcs) / 2;

  /* fourth check: arc sets must contain the same arcs. */
  if (narcs > 0) {

    /* hash both arc sets against the same nodes, and sort them. */
    PROTECT(thash = arcs2coords(tarcs, tnodes, FALSE));
    PROTECT(chash = arcs2coords(carcs, tnodes, FALSE));
    t = INTEGER(thash);
    c = INTEGER(chash);
    /* sorting takes care of different arc orderings. */
    i_sort(t, NULL, narcs);
    i_sort(c, NULL, narcs);

    /* compare the integer vectors as generic memory areas. */
    if (memcmp(t, c, narcs * sizeof(int)) != 0) {

      UNPROTECT(4);

      return mkString("Different arc sets");

    }/*THEN*/

    UNPROTECT(2);

  }/*THEN*/

  UNPROTECT(2);

  return ScalarLogical(TRUE);

}/*ALL_EQUAL_BN*/

