#include "../include/rcore.h"
#include "../core/allocations.h"
#include "common.h"
#include "strings.h"

/* blacklist all the arcs from later tiers to earlier tiers; tiers must not be
 * empty. */
SEXP tiers(SEXP nodes, SEXP debug) {

int i = 0, j = 0, k = 0, narcs = 0, nnodes = 0, ntiers = length(nodes);
int *tier_size = NULL, tier_start = 0, cur = 0;
bool debugging = isTRUE(debug);
SEXP flattened, blacklist, temp;

  /* allocate the counters for tiers' sizes. */
  tier_size = Calloc1D(ntiers, sizeof(int));

  if (!isString(nodes)) {

    /* 'nodes' is a list, each tier is an element. */
    for (i = ntiers - 1; i >= 0; i--) {

      temp = VECTOR_ELT(nodes, i);
      tier_size[i] = length(temp);
      nnodes += tier_size[i];
      narcs += (nnodes - tier_size[i]) * tier_size[i];

    }/*FOR*/

    /* flatten the tiers to keep manipulation later on simple. */
    PROTECT(flattened = allocVector(STRSXP, nnodes));

    for (i = 0, k = 0; i < ntiers; i++) {

      temp = VECTOR_ELT(nodes, i);

      for (j = 0; j < tier_size[i]; j++)
        SET_STRING_ELT(flattened, k++, STRING_ELT(temp, j));

    }/*FOR*/

  }/*THEN*/
  else {

    /* 'nodes' is a character vector: one node per tier, nothing to flatten. */
    flattened = nodes;
    nnodes = length(nodes);
    for (i = 0; i < ntiers; i++)
      tier_size[i] = 1;

    /* the blacklist is the one resulting from a complete node ordering. */
    narcs = ntiers * (ntiers - 1) / 2;

  }/*ELSE*/

  /* allocate the return value. */
  PROTECT(blacklist = allocMatrix(STRSXP, narcs, 2));

  for (k = 0, i = 0; k < nnodes; k++) {

    temp = STRING_ELT(flattened, k);

    if (debugging)
      Rprintf("* current node is %s in tier %d, position %d of %d.\n",
        CHAR(temp), i + 1, k + 1, nnodes);

    for (j = tier_start + tier_size[i]; j < nnodes; j++) {

      if (debugging)
        Rprintf("  > blacklisting %s -> %s.\n", CHAR(STRING_ELT(flattened, j)), CHAR(temp));

      SET_STRING_ELT(blacklist, cur, STRING_ELT(flattened, j));
      SET_STRING_ELT(blacklist, cur + narcs, temp);
      cur++;

    }/*FOR*/

    while (k >= tier_start + tier_size[i] - 1) {

      tier_start += tier_size[i++];

      if (i == ntiers)
        break;

    }/*WHILE*/

    if (i == ntiers)
      break;

  }/*FOR*/

  /* set the column names. */
  setDimNames(blacklist, R_NilValue, mkStringVec(2, "from", "to"));

  Free1D(tier_size);

  if (!isString(nodes))
    UNPROTECT(2);
  else
    UNPROTECT(1);

  return blacklist;

}/*TIERS*/

