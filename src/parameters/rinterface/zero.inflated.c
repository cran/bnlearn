#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../include/globals.h"
#include "../../math/hyperpoisson.h"
#include "../../math/xnegbin.h"
#include "../../minimal/common.h"
#include "../../minimal/data.frame.h"
#include "../../minimal/strings.h"
#include "../../scores/scores.h"

/* package the fitted parameters of a zero-inflated count node to pass to R. */
static SEXP package_zi_result(glm_family_e family, double *estimates,
    SEXP node, SEXP parents, SEXP data, SEXP keep, SEXP replace_unidentifiable,
    int nparents, int nobs) {

double *zin = NULL, *cn2 = NULL, scalar = 0;
double *fit = NULL, *resid = NULL, *zinf_prob = NULL, *canon = NULL, *y = NULL;
const char *comp2name = NULL, *scalname = NULL;
bool saturated = FALSE;
bool canonical = isTRUE(keep) || isTRUE(replace_unidentifiable);
SEXP result, zeroinfl, comp2, coefnames, fitted, residuals, par_data;
tabular par_df = { 0 };

  /* set the parameter set names in the return value. */
  if (family == GLM_HYPERPOISSON) {

    comp2name = "intensity";
    scalname = "dispersion";

  }/*THEN*/
  else if (family == GLM_NEGBIN) {

    comp2name = "prsucc";
    scalname = "failures";

  }/*THEN*/

  /* allocate the return value. */
  PROTECT(result = allocVector(VECSXP, 5));
  setAttrib(result, R_NamesSymbol,
    mkStringVec(5, "inflation", comp2name, scalname, "residuals",
                   "fitted.values"));
  PROTECT(zeroinfl = allocVector(REALSXP, nparents + 1));
  zin = REAL(zeroinfl);
  PROTECT(comp2 = allocVector(REALSXP, nparents + 1));
  cn2 = REAL(comp2);

  /* allocate the coefficient names and set them. */
  PROTECT(coefnames = allocVector(STRSXP, nparents + 1));
  SET_STRING_ELT(coefnames, 0, mkChar("(Intercept)"));
  for (int i = 1; i < nparents + 1; i++)
    SET_STRING_ELT(coefnames, i, STRING_ELT(parents, i - 1));
  setAttrib(zeroinfl, R_NamesSymbol, coefnames);
  setAttrib(comp2, R_NamesSymbol, coefnames);

  /* copy the parameters over. */
  memcpy(zin, estimates, (nparents + 1) * sizeof(double));
  memcpy(cn2, estimates + nparents + 1, (nparents + 1) * sizeof(double));
  scalar = exp(estimates[2 * nparents + 2]);

  /* compute the canonical parameters, for fitted values and saturated fits. */
  if (canonical) {

    PROTECT(par_data = c_dataframe_column(data, parents, FALSE, TRUE));
    par_df = tabular_from_SEXP(par_data, 0, 0, R_NilValue);
    zinf_prob = Calloc1D(nobs, sizeof(double));
    canon = Calloc1D(nobs, sizeof(double));

    if (family == GLM_HYPERPOISSON)
      zihp_coefs_to_params(zinf_prob, zin, canon, cn2, par_df);
    else
      zinb_coefs_to_params(zinf_prob, zin, canon, cn2, par_df);

  }/*THEN*/

  if (isTRUE(keep)) {

    /* extract and set the fitted values and residuals. */
    PROTECT(fitted = allocVector(REALSXP, nobs));
    PROTECT(residuals = allocVector(REALSXP, nobs));
    fit = REAL(fitted);
    resid = REAL(residuals);

    if (family == GLM_HYPERPOISSON) {

      for (int i = 0; i < nobs; i++)
        fit[i] = (1 - zinf_prob[i]) * hypois_mean(canon[i], scalar);

    }/*THEN*/
    else {

      for (int i = 0; i < nobs; i++)
        fit[i] = (1 - zinf_prob[i]) * negbin_mean(canon[i], scalar);

    }/*ELSE*/

    y = REAL(c_dataframe_column(data, node, TRUE, FALSE));

    for (int i = 0; i < nobs; i++)
      resid[i] = y[i] - fit[i];

  }/*THEN*/
  else {

    /* fitted values and residuals are just dummy NAs. */
    PROTECT(fitted = ScalarReal(NA_REAL));
    residuals = fitted;

  }/*ELSE*/

  /* detect saturated fits, leaving the other boundaries alone. */
  if (isTRUE(replace_unidentifiable)) {

    if (family == GLM_HYPERPOISSON) {

      for (int i = 0; i < nobs; i++)
        if (!R_FINITE(canon[i]) && !ISNAN(canon[i])) {
          saturated = TRUE;
          break;
        }/*THEN*/

    }/*THEN*/
    else if (family == GLM_NEGBIN) {

      for (int i = 0; i < nobs; i++)
        if (canon[i] >= 1 - 10 * MACHINE_TOL) {
          saturated = TRUE;
          break;
        }/*THEN*/

    }/*THEN*/

  }/*THEN*/

  if (canonical) {

    FreeTAB(par_df);
    Free1D(zinf_prob);
    Free1D(canon);

  }/*THEN*/

  /* replace unidentifiable and saturated estimates with zeroes. */
  if (isTRUE(replace_unidentifiable)) {

    for (int i = 0; i < nparents + 1; i++)
      if (ISNAN(zin[i]))
        zin[i] = 0;
    for (int i = 0; i < nparents + 1; i++)
      if (ISNAN(cn2[i]) || saturated)
        cn2[i] = 0;
    if (!R_FINITE(scalar) || saturated)
      scalar = 1;

  }/*THEN*/

  /* save the results and return. */
  SET_VECTOR_ELT(result, 0, zeroinfl);
  SET_VECTOR_ELT(result, 1, comp2);
  SET_VECTOR_ELT(result, 2, ScalarReal(scalar));
  SET_VECTOR_ELT(result, 3, residuals);
  SET_VECTOR_ELT(result, 4, fitted);

  UNPROTECT(4 + (isTRUE(keep) ? 2 : 1) + canonical);

  return result;

}/*PACKAGE_ZI_RESULT*/

/* whether the node or its parents have missing values. */
static bool locally_incomplete(tabular dt, SEXP node, SEXP parents) {

int nparents = length(parents);
bool incomplete = FALSE;

  incomplete =
    !dt.m.flag[tabular_column(dt, CHAR(STRING_ELT(node, 0)))].complete;
  for (int i = 0; i < nparents; i++)
    incomplete = incomplete ||
      !dt.m.flag[tabular_column(dt, CHAR(STRING_ELT(parents, i)))].complete;

  return incomplete;

}/*LOCALLY_INCOMPLETE*/

/* fit a zero-inflated count node by EM, and return the estimates to R. */
static SEXP zi_parameters(glm_family_e family, SEXP node, SEXP parents,
    SEXP dag, SEXP data, SEXP keep, SEXP replace_unidentifiable,
    SEXP em_max_iter, SEXP em_tol, SEXP one_step) {

int nparents = length(parents), nobs = length(VECTOR_ELT(data, 0));
double *estimates = NULL;
SEXP result;

  estimates = Calloc1D(2 * nparents + 3, sizeof(double));

  /* fit the parameters by EM with the GLM components fitted by IRLS. */
  tabular dt = tabular_from_SEXP(data, 0, 0, R_NilValue);
  sparse_amat sam = sparse_amat_from_SEXP(dag, TRUE);
  em_irls_node(node, sam, dt, estimates, NULL,
    locally_incomplete(dt, node, parents), 0, FALSE, asInteger(em_max_iter),
    asReal(em_tol), isTRUE(one_step), family);
  FreeSparseAMAT(sam);
  FreeTAB(dt);

  result = package_zi_result(family, estimates, node, parents, data, keep,
             replace_unidentifiable, nparents, nobs);

  Free1D(estimates);

  return result;

}/*ZI_PARAMETERS*/

/* zero-inflated hyper-Poisson parameter estimation. */
SEXP zero_inflated_hyperpoisson_parameters(SEXP node, SEXP parents, SEXP dag,
    SEXP data, SEXP keep, SEXP replace_unidentifiable, SEXP em_max_iter,
    SEXP em_tol, SEXP one_step) {

  return zi_parameters(GLM_HYPERPOISSON, node, parents, dag, data, keep,
           replace_unidentifiable, em_max_iter, em_tol, one_step);

}/*ZERO_INFLATED_HYPERPOISSON_PARAMETERS*/

/* zero-inflated negative binomial parameter estimation. */
SEXP zero_inflated_negative_binomial_parameters(SEXP node, SEXP parents,
    SEXP dag, SEXP data, SEXP keep, SEXP replace_unidentifiable,
    SEXP em_max_iter, SEXP em_tol, SEXP one_step) {

  return zi_parameters(GLM_NEGBIN, node, parents, dag, data, keep,
           replace_unidentifiable, em_max_iter, em_tol, one_step);

}/*ZERO_INFLATED_NEGATIVE_BINOMIAL_PARAMETERS*/
