#include "../../include/rcore.h"

#define ARC(i,col) CHAR(STRING_ELT(data, i + col * nrow))

/* which elements of "data" match "array"? */
SEXP is_row_equal(SEXP data, SEXP array) {

int i = 0, nrow = length(data) / 2;
const char *from = CHAR(STRING_ELT(array, 0));
const char *to = CHAR(STRING_ELT(array, 1));
SEXP res;

  /* allocate the return value, one logical value for each arc. */
  PROTECT(res = allocVector(LGLSXP, nrow));

  for (i = 0; i < nrow; i++)
    LOGICAL(res)[i] = !strcmp(from, ARC(i, 0)) && !strcmp(to, ARC(i, 1));

  UNPROTECT(1);

  return res;

}/*IS_ROW_EQUAL*/

#undef ARC
#define ARC(i,col) CHAR(STRING_ELT(set, i + col * nrow))

/* does "arc" match any elements of "set"? */
SEXP is_listed(SEXP arc, SEXP set, SEXP either, SEXP both) {

int i = 0, nrow = length(set) / 2;
const char *from = CHAR(STRING_ELT(arc, 0));
const char *to = CHAR(STRING_ELT(arc, 1));
bool any = isTRUE(either), all = isTRUE(both), fwd = FALSE, bwd = FALSE;

  for (i = 0; i < nrow; i++) {

    /* look for the arc and, unless both and either are FALSE, its reverse. */
    if (!strcmp(from, ARC(i, 0)) && !strcmp(to, ARC(i, 1)))
      fwd = TRUE;
    else if ((any || all) &&
             !strcmp(to, ARC(i, 0)) && !strcmp(from, ARC(i, 1)))
      bwd = TRUE;

    /* return TRUE for: 1) an exact match; 2) a match in either direction
     * (either = TRUE); 3) both directions (both = TRUE). */
    if ((fwd && (any || !all)) || (bwd && any) || (fwd && bwd))
      return ScalarLogical(TRUE);

  }/*FOR*/

  return ScalarLogical(FALSE);

}/*IS_LISTED*/

