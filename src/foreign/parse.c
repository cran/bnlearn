#include "../include/rcore.h"

/* find the line closing the block opened at or after 'start'. */
SEXP match_brace(SEXP lines, SEXP start, SEXP open_brace, SEXP close_brace) {

int depth = 0, line_id = INT(start) - 1, nlines = length(lines);
bool open = FALSE;
const char *current = NULL;
const char *op = CHAR(STRING_ELT(open_brace, 0));
const char *cl = CHAR(STRING_ELT(close_brace, 0));

  do {

    /* the block is still open when the lines run out. */
    if (line_id >= nlines)
      error("unexpected end of file, missing a closing '%s'.", cl);

    current = CHAR(STRING_ELT(lines, line_id));

    /* increment the depth counter if an opening brace is found. */
    if (strstr(current, op)) {

      /* do not exit the loop before finding an opening brace. */
      open = TRUE;
      depth++;

    }/*THEN*/
    /* decrement the depth counter if a closing brace is found. */
    if (strstr(current, cl))
      depth--;

    line_id++;

  } while ((depth > 0) || !open);

  return ScalarInteger(line_id);

}/*MATCH_BRACE*/

