#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../math/linear.algebra.h"
#include "../../minimal/common.h"
#include "../../minimal/data.frame.h"
#include "../../minimal/strings.h"

/* coefficients and standard error of a Gaussian node, by least squares. */
SEXP gaussian_ols_parameters(SEXP data, SEXP node, SEXP parents, SEXP keep,
    SEXP replace_unidentifiable) {

int i = 0, n = 0, ncol = length(parents);
double **x = NULL, *y = NULL, *coefs = NULL;
double sd = 0;
bool incomplete = FALSE;
SEXP nodes_in_order, relevant_data, complete, result, response, coefficients,
  residuals, fitted, coefnames;

  /* subset the data with the node labels in the right order. */
  PROTECT(nodes_in_order = allocVector(STRSXP, ncol + 1));
  SET_STRING_ELT(nodes_in_order, 0, STRING_ELT(node, 0));
  for (i = 0; i < ncol; i++)
    SET_STRING_ELT(nodes_in_order, i + 1, STRING_ELT(parents, i));

  PROTECT(relevant_data = c_dataframe_column(data, nodes_in_order, FALSE,
            FALSE));

  /* the estimates must skip missing values if any column is incomplete. */
  complete = dataframe_complete_nodes(relevant_data);
  if (complete != R_NilValue) {

    int *observed = LOGICAL(complete), nobs = length(complete);

    for (i = 0; i < nobs; i++)
      incomplete = incomplete || !observed[i];

  }/*THEN*/

  /* dereference the response variable. */
  response = VECTOR_ELT(relevant_data, 0);
  y = REAL(response);
  n = length(response);
  /* allocate and initialize the return value. */
  PROTECT(result = allocVector(VECSXP, 4));
  setAttrib(result, R_NamesSymbol,
    mkStringVec(4, "coefficients", "sd", "residuals", "fitted.values"));
  /* allocate the coefficients and the standard error. */
  PROTECT(coefficients = allocVector(REALSXP, ncol + 1));
  coefs = REAL(coefficients);
  PROTECT(coefnames = allocVector(STRSXP, ncol + 1));
  SET_STRING_ELT(coefnames, 0, mkChar("(Intercept)"));
  for (i = 1; i < ncol + 1; i++)
    SET_STRING_ELT(coefnames, i, STRING_ELT(parents, i - 1));
  setAttrib(coefficients, R_NamesSymbol, coefnames);
  /* dereference the explanatory variables. */
  if (ncol > 0) {

    x = Calloc1D(ncol, sizeof(double *));
    for (i = 0; i < ncol; i++)
      x[i] = REAL(VECTOR_ELT(relevant_data, i + 1));

  }/*THEN*/

  if (isTRUE(keep)) {

    /* fitted values and residuals are extracted and returned. */
    PROTECT(fitted = allocVector(REALSXP, n));
    PROTECT(residuals = allocVector(REALSXP, n));
    /* estimate all relevant quantities via least squares. */
    c_ols(x, y, n, ncol, REAL(fitted), REAL(residuals),
      coefs, &sd, NULL, incomplete);

  }/*THEN*/
  else {

    /* fitted values and residuals are just dummy NAs. */
    PROTECT(fitted = ScalarReal(NA_REAL));
    residuals = fitted;
    /* estimate the coefficients and the standard error by least squares. */
    c_ols(x, y, n, ncol, NULL, NULL, coefs, &sd, NULL, incomplete);

  }/*ELSE*/

  /* replace unidentifiable coefficients and standard errors with zeroes. */
  if (isTRUE(replace_unidentifiable)) {

    for (i = 0; i < ncol + 1; i++)
      if (ISNAN(coefs[i]))
        coefs[i] = 0;

    if (ISNAN(sd))
      sd = 0;

  }/*THEN*/

  Free1D(x);

  /* save the results and return. */
  SET_VECTOR_ELT(result, 0, coefficients);
  SET_VECTOR_ELT(result, 1, ScalarReal(sd));
  SET_VECTOR_ELT(result, 2, residuals);
  SET_VECTOR_ELT(result, 3, fitted);

  UNPROTECT(5 + (isTRUE(keep) ? 2 : 1));

  return result;

}/*GAUSSIAN_OLS_PARAMETERS*/
