#include "../include/rcore.h"
#include "../fitted/fitted.h"
#include "../include/globals.h"
#include "../minimal/common.h"
#include "../minimal/strings.h"
#include "../sanitization/data.h"

/* check that the columns of a data frame have no infinite values. */
SEXP data_frame_finite(SEXP data) {

int i = 0, j = 0, ncol = length(data), nrow = length(VECTOR_ELT(data, 0));
double *xx = 0;
SEXP nodes = getAttrib(data, R_NamesSymbol);

  for (i = 0; i < ncol; i++) {

    xx = REAL(VECTOR_ELT(data, i));

    for (j = 0; j < nrow; j++)
      if (!R_FINITE(xx[j]) && !ISNAN(xx[j]))
        error("column %s contains non-finite values.", LABEL(nodes, i));

  }/*FOR*/

  return R_NilValue;

}/*DATA_FRAME_FINITE*/

/* count the observed values in each row and in each column. */
SEXP count_observed_values(SEXP data) {

int i = 0, j = 0, ncol = length(data), nrow = length(VECTOR_ELT(data, 0));
int *rr = NULL, *cc = NULL, *temp_integer = NULL;
double *temp_real = NULL;
SEXP counts, rows, cols, temp;

  PROTECT(counts = allocVector(VECSXP, 2));
  setAttrib(counts, R_NamesSymbol, mkStringVec(2, "rows", "columns"));
  PROTECT(rows = allocVector(INTSXP, nrow));
  PROTECT(cols = allocVector(INTSXP, ncol));
  setAttrib(cols, R_NamesSymbol, getAttrib(data, R_NamesSymbol));
  SET_VECTOR_ELT(counts, 0, rows);
  SET_VECTOR_ELT(counts, 1, cols);
  rr = INTEGER(rows);
  cc = INTEGER(cols);
  memset(rr, '\0', nrow * sizeof(int));
  memset(cc, '\0', ncol * sizeof(int));

  for (j = 0; j < ncol; j++) {

    temp = VECTOR_ELT(data, j);

    switch(TYPEOF(temp)) {

      case REALSXP:

        temp_real = REAL(temp);
        for (i = 0; i < nrow; i++) {

          rr[i] += !ISNAN(temp_real[i]);
          cc[j] += !ISNAN(temp_real[i]);

        }/*FOR*/

        break;

      case INTSXP:

        temp_integer = INTEGER(temp);
        for (i = 0; i < nrow; i++) {

          rr[i] += (temp_integer[i] != NA_INTEGER);
          cc[j] += (temp_integer[i] != NA_INTEGER);

        }/*FOR*/

        break;

    }/*SWITCH*/

  }/*FOR*/

  UNPROTECT(3);

  return counts;

}/*COUNT_OBSERVED_VALUES*/

/* attach the metadata to a data frame of simulated observations. */
void add_simulation_metadata(SEXP result, int num) {

int nnodes = length(result), *columns = NULL;
SEXP metadata, counts, complete, latent;

  PROTECT(metadata = allocVector(VECSXP, 3));
  setAttrib(metadata, R_NamesSymbol,
      mkStringVec(3, "type", "complete.nodes", "latent.nodes"));

  /* the data type... */
  SET_VECTOR_ELT(metadata, 0, data_type(result));

  /* ... and the complete/latent variables. */
  PROTECT(counts = count_observed_values(result));
  columns = INTEGER(VECTOR_ELT(counts, 1));

  PROTECT(complete = allocVector(LGLSXP, nnodes));
  for (int i = 0; i < nnodes; i++)
    LOGICAL(complete)[i] = (columns[i] == num);
  SET_VECTOR_ELT(metadata, 1, complete);

  PROTECT(latent = allocVector(LGLSXP, nnodes));
  for (int i = 0; i < nnodes; i++)
    LOGICAL(latent)[i] = (columns[i] == 0);
  SET_VECTOR_ELT(metadata, 2, latent);

  setAttrib(result, BN_MetaDataSymbol, metadata);

  UNPROTECT(4);

}/*ADD_SIMULATION_METADATA*/

/* the type of a data frame: continuous, discrete, ordinal or mixed. */
SEXP data_type(SEXP data) {

int i = 0, numeric = 0, categorical = 0, ordinal = 0, ncol = length(data);
SEXP column, class, nodes = getAttrib(data, R_NamesSymbol);

  for (i = 0; i < ncol; i++) {

    column = VECTOR_ELT(data, i);

    switch(TYPEOF(column)) {

      case REALSXP:
        /* dates are numeric, but they are discrete rather than continuous. */
        if (c_is(column, "Date")) {

          error("variable %s is not supported in bnlearn (type: Date).",
              LABEL(nodes, i));

        }/*THEN*/
        if (c_is(column, "POSIXct")) {

          error("variable %s is not supported in bnlearn (type: POSIXct).",
              LABEL(nodes, i));

        }/*THEN*/

        numeric++;
        break;

      case INTSXP:
        /* factors and ordinals are the only integer types allowed. */
        if (c_is(column, "ordered"))
          ordinal++;
        else if (c_is(column, "factor"))
          categorical++;
        else {

          error("variable %s is not supported in bnlearn (type: %s).",
            LABEL(nodes, i), type2char(TYPEOF(column)));

        }/*ELSE*/

        break;

      default:
        class = getAttrib(column, R_ClassSymbol);

        /* report the class instead of the type, it is more informative. */
        if (length(class) == 0) {

          error("variable %s is not supported in bnlearn (type: %s).",
            LABEL(nodes, i), type2char(TYPEOF(column)));

        }/*THEN*/
        else {

          error("variable %s is not supported in bnlearn (class: %s).",
            LABEL(nodes, i), CHAR(STRING_ELT(class, 0)));

        }/*ELSE*/

    }/*SWITCH*/

  }/*FOR*/

  if (numeric > 0) {

    if ((categorical == 0) && (ordinal == 0))
      return mkString("continuous");
    else
      return mkString("mixed-cg");

  }/*THEN*/
  else {

    if ((categorical == 0) && (ordinal > 0))
      return mkString("ordered");
    else if ((categorical > 0) && (ordinal == 0))
      return mkString("factor");
    else
      return mkString("mixed-do");

  }/*ELSE*/

}/*DATA_TYPE*/

/* check that the data match the node types and levels of a fitted network. */
SEXP fitted_vs_data(SEXP fitted, SEXP data, SEXP subset) {

int i = 0, j = 0, *tn = NULL, *tv = NULL;
fitted_node_e cur_node_type = ENOFIT;
SEXP nodes, vars, try_nodes, try_vars, temp, cur_node, cur_node_levels;
SEXP cur_var, cur_var_levels, cur_var_class;

  /* match the nodes and the variables to the active subset. */
  PROTECT(nodes = getAttrib(fitted, R_NamesSymbol));
  PROTECT(vars = getAttrib(data, R_NamesSymbol));
  PROTECT(try_nodes = match(nodes, subset, 0));
  tn = INTEGER(try_nodes);
  PROTECT(try_vars = match(vars, subset, 0));
  tv = INTEGER(try_vars);

  /* iterate over the variables in the data and cross-check with the nodes. */
  for (i = 0; i < length(subset); i++) {

    cur_var = VECTOR_ELT(data, tv[i] - 1);
    cur_node = VECTOR_ELT(fitted, tn[i] - 1);
    cur_node_type = fitted_node_to_enum(cur_node);

    if (cur_node_type == ENOFIT)
      error("unknown type for node %s.", LABEL(subset, i));

    switch(TYPEOF(cur_var)) {

      case REALSXP:
        if ((cur_node_type != GNODE) && (cur_node_type != CGNODE) &&
            (cur_node_type != ZIHPNODE) && (cur_node_type != ZINBNODE))
          error("node %s is discrete but variable %s in the data is continuous.",
            LABEL(subset, i), LABEL(subset, i));
        break;

      case INTSXP:
        if ((cur_node_type != DNODE) && (cur_node_type != ONODE))
          error("node %s is continuous but variable %s in the data is discrete.",
            LABEL(subset, i), LABEL(subset, i));

        /* warn if the variable and the node disagree on being ordinal. */
        cur_var_class = getAttrib(cur_var, R_ClassSymbol);

        if ((cur_node_type == DNODE) && (length(cur_var_class) == 2))
          warning("node %s is categorical but variable %s in the data is ordinal.",
            LABEL(subset, i), LABEL(subset, i));
        else if ((cur_node_type == ONODE) && (length(cur_var_class) == 1))
          warning("node %s is ordinal but variable %s in the data is categorical.",
            LABEL(subset, i), LABEL(subset, i));

        /* check that levels are the same. */
        cur_var_levels = getAttrib(cur_var, R_LevelsSymbol);
        temp = getAttrib(getListElement(cur_node, "prob"), R_DimNamesSymbol);
        cur_node_levels = VECTOR_ELT(temp, 0);

        if (length(cur_node_levels) != length(cur_var_levels))
          error("'%s' has different number of levels in the node and in the data.",
            LABEL(subset, i));

        /* check that levels are the same. */
        for (j = 0; j < length(cur_node_levels); j++)
          if (strcmp(CHAR(STRING_ELT(cur_var_levels, j)),
                     CHAR(STRING_ELT(cur_node_levels, j))) != 0)
            error("level %d of %s is '%s' in the node and '%s' in the data.",
              j + 1, LABEL(subset, i), CHAR(STRING_ELT(cur_node_levels, j)),
              CHAR(STRING_ELT(cur_var_levels, j)));

        break;

      default:
        error("variables must be either numeric, factors or ordered factors.");

    }/*SWITCH*/

  }/*FOR*/

  UNPROTECT(4);

  return R_NilValue;

}/*FITTED_VS_DATA*/

