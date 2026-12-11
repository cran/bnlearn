#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../include/globals.h"
#include "../../minimal/common.h"
#include "../../minimal/data.frame.h"
#include "../patterns.h"
#include "../tests.h"

/* user-provided test function, which calls back into R. */
static double ct_custom(SEXP x, SEXP y, SEXP z, SEXP data, SEXP custom_fn,
    SEXP custom_args, double *pvalue) {

double statistic = 0;
int i = 0;
SEXP xi;

  PROTECT(xi = allocVector(STRSXP, 1));

  for (i = 0; i < length(x); i++) {

    /* iterate over the nodes, one at a time... */
    SET_STRING_ELT(xi, 0, STRING_ELT(x, i));
    /* ... compute the test statistic, and fill the p-value array. */
    statistic = custom_test_function(xi, y, z, data, custom_fn, custom_args,
                  pvalue + i);

  }/*FOR*/

  UNPROTECT(1);

  return statistic;

}/*CT_CUSTOM*/

/* conditional independence tests. */
SEXP ctest(SEXP x, SEXP y, SEXP sx, SEXP data, SEXP test, SEXP alpha,
    SEXP extra_args, SEXP learning, SEXP debug) {

int ntests = length(x);
bool debugging = isTRUE(debug);
double a = NUM(alpha);
double *pvalue = NULL, statistic = 0, df = NA_REAL;
const char *t = CHAR(STRING_ELT(test, 0));
test_e test_type = test_to_enum(t);
SEXP xx2, yy2, zz, result;

  /* allocate the return value, with the same length as x. */
  PROTECT(result = allocVector(REALSXP, ntests));
  setAttrib(result, R_NamesSymbol, x);
  pvalue = REAL(result);
  memset(pvalue, '\0', ntests * sizeof(double));

  /* extract the variables, keeping the names to match completeness flags. */
  PROTECT(xx2 = c_dataframe_column(data, x, FALSE, TRUE));
  PROTECT(yy2 = c_dataframe_column(data, y, FALSE, TRUE));
  PROTECT(zz = c_dataframe_column(data, sx, FALSE, TRUE));

  if (IS_DISCRETE_ASYMPTOTIC_TEST(test_type)) {

    /* parametric tests for discrete variables. */
    tabular dtx = tabular_from_SEXP(xx2, 0, 0, R_NilValue);
    tabular dty = tabular_from_SEXP(yy2, 0, 0, R_NilValue);
    tabular dtz = tabular_from_SEXP(zz, 0, 0, R_NilValue);

    statistic = ct_discrete(dtx, dty, dtz, pvalue, &df, test_type);

    FreeTAB(dtx);
    FreeTAB(dty);
    FreeTAB(dtz);

  }/*THEN*/
  else if ((test_type == COR) || (test_type == ZF) || (test_type == MI_G) ||
           (test_type == MI_G_SH)) {

    /* parametric tests for Gaussian variables, the tested one first. */
    tabular dtx = tabular_from_SEXP(xx2, 0, 0, R_NilValue);
    SEXP yz;
    PROTECT(yz = c_dataframe_column_set(data, R_NilValue, y, sx));
    tabular dt = tabular_from_SEXP(yz, 0, 1, R_NilValue);

    statistic = ct_gaustests(dtx, dt, pvalue, &df, test_type);

    FreeTAB(dtx);
    FreeTAB(dt);
    UNPROTECT(1);

  }/*THEN*/
  else if (test_type == MI_CG) {

    /* conditional linear Gaussian mutual information test. */
    tabular dtx = tabular_from_SEXP(xx2, 0, 0, R_NilValue);
    tabular dty = tabular_from_SEXP(yy2, 0, 0, R_NilValue);
    tabular dtz = tabular_from_SEXP(zz, 1, 1, R_NilValue);

    statistic = ct_micg(dtx, dty, dtz, pvalue, &df);

    FreeTAB(dtx);
    FreeTAB(dty);
    FreeTAB(dtz);

  }/*THEN*/
  else if (IS_DISCRETE_PERMUTATION_TEST(test_type)) {

    /* discrete permutation tests. */
    tabular dtx = tabular_from_SEXP(xx2, 0, 0, R_NilValue);
    tabular dty = tabular_from_SEXP(yy2, 0, 0, R_NilValue);
    tabular dtz = tabular_from_SEXP(zz, 0, 0, R_NilValue);

    int B = INT(getListElement(extra_args, "B"));

    statistic = ct_dperm(dtx, dty, dtz, pvalue, &df, test_type, B,
                  IS_SMC(test_type) ? NUM(alpha) : 1);

    FreeTAB(dtx);
    FreeTAB(dty);
    FreeTAB(dtz);

  }/*THEN*/
  else if (IS_CONTINUOUS_PERMUTATION_TEST(test_type)) {

    /* continuous permutation tests, the tested variable first. */
    tabular dtx = tabular_from_SEXP(xx2, 0, 0, R_NilValue);
    SEXP yz;
    PROTECT(yz = c_dataframe_column_set(data, R_NilValue, y, sx));
    tabular dt = tabular_from_SEXP(yz, 0, 1, R_NilValue);

    int B = INT(getListElement(extra_args, "B"));

    statistic = ct_gperm(dtx, dt, pvalue, &df, test_type, B,
                  IS_SMC(test_type) ? NUM(alpha) : 1,
                  tabular_is_complete(dtx) && tabular_is_complete(dt));

    FreeTAB(dtx);
    FreeTAB(dt);
    UNPROTECT(1);

  }/*THEN*/
  else if (test_type == CUSTOM_T) {

    /* user-provided test function. */
    SEXP custom_fn = getListElement(extra_args, "fun");
    SEXP custom_args = getListElement(extra_args, "args");

    statistic = ct_custom(x, y, sx, data, custom_fn, custom_args, pvalue);

  }/*THEN*/

  /* print the outcome of each test. */
  if (debugging && (test_type != ENOTEST)) {

    int nsx = length(sx);
    const char **cond = Calloc1D(nsx, sizeof(char *));

    for (int j = 0; j < nsx; j++)
      cond[j] = CHAR(STRING_ELT(sx, j));
    for (int i = 0; i < ntests; i++)
      debug_test_outcome(CHAR(STRING_ELT(x, i)), CHAR(STRING_ELT(y, 0)), cond,
        nsx, pvalue[i], a);

    Free1D(cond);

  }/*THEN*/

  UNPROTECT(4);

  /* catch-all for unknown tests (after deallocating memory.) */
  if (test_type == ENOTEST)
    error("unknown test statistic '%s'.", t);

  /* increase the test counter. */
  test_counter += ntests;

  if (isTRUE(learning))
    return result;
  else
    return c_create_htest(statistic, test, pvalue[ntests - 1], df, extra_args);

}/*CTEST*/

