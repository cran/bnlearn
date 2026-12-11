#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../math/linear.algebra.h"
#include "../../minimal/common.h"
#include "../../minimal/data.frame.h"
#include "../../minimal/strings.h"

/* coefficients and standard errors of a conditional Gaussian node, one
 * regression for each configuration of its discrete parents. */
SEXP mixture_gaussian_ols_parameters(SEXP data, SEXP node, SEXP parents,
    SEXP configs, SEXP keep, SEXP replace_unidentifiable) {

int i = 0, n = 0, *z = NULL, ncol = length(parents), nz = 0;
double **x = NULL, *y = NULL, *coefs = NULL, *sds = NULL;
bool incomplete = FALSE;
SEXP response, coefficients, sd, residuals, fitted, coefnames;
SEXP nodes_in_order, relevant_data, complete, result, confnames, dummy_configs;

  /* subset the data with the node labels in the right order. */
  PROTECT(nodes_in_order = allocVector(STRSXP, ncol + 1));
  SET_STRING_ELT(nodes_in_order, 0, STRING_ELT(node, 0));
  for (i = 0; i < ncol; i++)
    SET_STRING_ELT(nodes_in_order, i + 1, STRING_ELT(parents, i));

  PROTECT(relevant_data = c_dataframe_column(data, nodes_in_order, FALSE,
            FALSE));

  /* dereference the response variable and the configurations. */
  response = VECTOR_ELT(relevant_data, 0);
  y = REAL(response);
  n = length(response);
  z = INTEGER(configs);

  /* skip missing values in continuous columns and configurations. */
  complete = dataframe_complete_nodes(relevant_data);
  if (complete != R_NilValue) {

    int *observed = LOGICAL(complete), nobs = length(complete);

    for (i = 0; i < nobs; i++)
      incomplete = incomplete || !observed[i];

  }/*THEN*/

  for (i = 0; (i < n) && !incomplete; i++)
    incomplete = (z[i] == NA_INTEGER);
  /* prepare the configuration index names. */
  confnames = getAttrib(configs, R_LevelsSymbol);
  nz = length(confnames);
  /* allocate the coefficients and the standard errors. */
  PROTECT(coefficients = allocMatrix(REALSXP, ncol + 1, nz));
  coefs = REAL(coefficients);
  PROTECT(coefnames = allocVector(STRSXP, ncol + 1));
  SET_STRING_ELT(coefnames, 0, mkChar("(Intercept)"));
  for (i = 1; i < ncol + 1; i++)
    SET_STRING_ELT(coefnames, i, STRING_ELT(parents, i - 1));
  setDimNames(coefficients, coefnames, confnames);
  PROTECT(sd = allocVector(REALSXP, nz));
  setAttrib(sd, R_NamesSymbol, confnames);
  sds = REAL(sd);
  /* dereference the explanatory variables. */
  if (ncol > 0) {

    x = Calloc1D(ncol, sizeof(double *));
    for (i = 0; i < ncol; i++)
      x[i] = REAL(VECTOR_ELT(relevant_data, i + 1));

  }/*THEN*/

  /* allocate and initialize the return value. */
  PROTECT(result = allocVector(VECSXP, 5));
  setAttrib(result, R_NamesSymbol,
    mkStringVec(5, "coefficients", "sd", "configs", "residuals",
      "fitted.values"));

  if (isTRUE(keep)) {

    /* configurations are copied from the data. */
    SET_VECTOR_ELT(result, 2, configs);
    /* fitted values and residuals are extracted and returned. */
    PROTECT(fitted = allocVector(REALSXP, n));
    PROTECT(residuals = allocVector(REALSXP, n));
    /* estimate all relevant quantities via least squares. */
    c_cls(x, y, z, n, ncol, nz, REAL(fitted), REAL(residuals), coefs, sds,
      NULL, incomplete);

  }/*THEN*/
  else {

    /* fitted values, residuals and configurations are just dummy NAs. */
    PROTECT(fitted = ScalarReal(NA_REAL));
    PROTECT(residuals = ScalarReal(NA_REAL));
    PROTECT(dummy_configs = allocVector(INTSXP, 1));
    INT(dummy_configs) = NA_INTEGER;
    setAttrib(dummy_configs, R_ClassSymbol, mkString("factor"));
    setAttrib(dummy_configs, R_LevelsSymbol, confnames);
    SET_VECTOR_ELT(result, 2, dummy_configs);
    /* estimate all relevant quantities via least squares. */
    c_cls(x, y, z, n, ncol, nz, NULL, NULL, coefs, sds, NULL, incomplete);

  }/*ELSE*/

  /* replace unidentifiable coefficients and standard errors with zeroes. */
  if (isTRUE(replace_unidentifiable)) {

    for (i = 0; i < (ncol + 1) * nz; i++)
      if (ISNAN(coefs[i]))
        coefs[i] = 0;

    for (i = 0; i < nz; i++)
      if (ISNAN(sds[i]))
        sds[i] = 0;

  }/*THEN*/

  Free1D(x);

  /* save the results and return. */
  SET_VECTOR_ELT(result, 0, coefficients);
  SET_VECTOR_ELT(result, 1, sd);
  SET_VECTOR_ELT(result, 3, residuals);
  SET_VECTOR_ELT(result, 4, fitted);

  UNPROTECT(6 + (isTRUE(keep) ? 2 : 3));

  return result;

}/*MIXTURE_GAUSSIAN_OLS_PARAMETERS*/

