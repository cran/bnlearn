#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../include/globals.h"
#include "../../minimal/common.h"
#include "../../minimal/data.frame.h"
#include "../../minimal/strings.h"
#include "../preprocessing.h"

/* transform an array of cutpoints into label strings, like cut() in R. */
static SEXP cutpoints_to_levels(double *cutpoints, int nbreaks) {

int i = 0;
char buf[100];
SEXP levels;

  PROTECT(levels = allocVector(STRSXP, nbreaks));

  for (i = 0; i < nbreaks; i++) {

    snprintf(buf, sizeof(buf), "%s%g,%g]", (i == 0) ? "[" : "(",
      cutpoints[i], cutpoints[i + 1]);

    SET_STRING_ELT(levels, i, mkChar(buf));

  }/*FOR*/

  UNPROTECT(1);

  return levels;

}/*CUTPOINTS_TO_LEVELS*/

/* set the levels, class of a discretized variable, saving cutpoints as well. */
static void make_factor(SEXP factor, double *cutpoints, int nbreaks,
    bool ordered, SEXP attached_cutpoints, int idx) {

SEXP levels, temp;

  PROTECT(levels = cutpoints_to_levels(cutpoints, nbreaks));
  setAttrib(factor, R_LevelsSymbol, levels);
  if (ordered)
    setAttrib(factor, R_ClassSymbol, mkStringVec(2, "ordered", "factor"));
  else
    setAttrib(factor, R_ClassSymbol, mkString("factor"));

  PROTECT(temp = allocVector(REALSXP, nbreaks + 1));
  memcpy(REAL(temp), cutpoints, (nbreaks + 1) * sizeof(double));
  SET_VECTOR_ELT(attached_cutpoints, idx, temp);

  UNPROTECT(2);

}/*MAKE_FACTOR*/

/* discretize a continuous variable using either intervals or quantiles. */
static int marginal_variable(discretization_e m, tabular orig, int j,
    int *factor, int nbreaks, double *cutpoints, bool debugging) {

  if (m == INTERVAL)
    return interval_discretization(orig.ccol[orig.map[j]], factor, nbreaks,
             cutpoints, orig.m.nobs, debugging);
  else
    return quantile_discretization(orig.ccol[orig.map[j]], factor, nbreaks,
             cutpoints, orig.m.nobs, orig.m.flag[j].complete, debugging);

}/*MARGINAL_VARIABLE*/

SEXP marginal_discretize(SEXP data, SEXP method, SEXP breaks, SEXP ordered,
    SEXP debug) {

int j = 0, max_nbreaks = 0, errcode = 0;
int *nbreaks = INTEGER(breaks), *create_ordered = LOGICAL(ordered);
bool debugging = isTRUE(debug);
const char *cur_node = NULL;
double *cutpoints = NULL;
tabular orig = { 0 };
discretization_e m = discretization_to_enum(CHAR(STRING_ELT(method, 0)));
SEXP discretized, new_factor;
SEXP attached_cutpoints;

  if ((m != INTERVAL) && (m != QUANTILE))
    error("unknown marginal discretization method.");

  /* store the data in a data table, including names and completeness flags. */
  orig = tabular_from_SEXP(data, 0, 0, R_NilValue);

  /* set up the return value. */
  PROTECT(discretized = allocVector(VECSXP, orig.m.ncols));
  setAttrib(discretized, R_NamesSymbol, getAttrib(data, R_NamesSymbol));

  for (j = 0; j < orig.m.ncols; j++)
    max_nbreaks = (max_nbreaks > nbreaks[j]) ? max_nbreaks : nbreaks[j];

  /* set up the cutpoints, which will be attached to the return value. */
  PROTECT(attached_cutpoints = allocVector(VECSXP, orig.m.ncols));
  setAttrib(attached_cutpoints, R_NamesSymbol, getAttrib(data, R_NamesSymbol));

  /* cutpoints used in the discretization should be stored to produce the
   * labels for the factor levels. */
  cutpoints = Calloc1D(max_nbreaks + 1, sizeof(double));

  for (j = 0; j < orig.m.ncols; j++) {

    cur_node = orig.m.names[j];

    if (debugging)
      Rprintf("* %s discretization of variable %s.\n",
        m == INTERVAL ? "interval" : "quantile", cur_node);

    if (orig.m.flag[j].discrete) {

      /* leave discrete variables alone, just copy them over. */
      SET_VECTOR_ELT(discretized, j, VECTOR_ELT(data, j));

      if (debugging)
        Rprintf("  > skipping variable %s, already discrete.\n", cur_node);

      continue;

    }/*THEN*/

    /* allocate the factor and save it into the return value. */
    PROTECT(new_factor = allocVector(INTSXP, orig.m.nobs));
    SET_VECTOR_ELT(discretized, j, new_factor);
    UNPROTECT(1);

    errcode = marginal_variable(m, orig, j, INTEGER(new_factor), nbreaks[j],
                cutpoints, debugging);

    /* check whether the discretization was successful. */
    if (errcode) {

      Free1D(cutpoints);
      FreeTAB(orig);
      UNPROTECT(2);

      error("discretizing variable %s into %d levels produced zero-length intervals.",
        cur_node, nbreaks[j]);

    }/*THEN*/

    /* set the levels and the class label, and save the cutpoints. */
    make_factor(new_factor, cutpoints, nbreaks[j], create_ordered[j],
      attached_cutpoints, j);

  }/*FOR*/

  /* make sure the return value is a data frame. */
  PROTECT(discretized = minimal_data_frame(discretized, orig.m.nobs));
  /* attach the cutpoints to make the discretization reproducible. */
  setAttrib(discretized, BN_CutpointsSymbol, attached_cutpoints);

  Free1D(cutpoints);
  FreeTAB(orig);

  UNPROTECT(3);

  return discretized;

}/*MARGINAL_DISCRETIZE*/

SEXP joint_discretize(SEXP data, SEXP method, SEXP breaks, SEXP ordered,
    SEXP initial_discretization, SEXP initial_breaks, SEXP debug) {

int j = 0, max_nbreaks = 0;
int *nbreaks = INTEGER(breaks), *ibreaks = INTEGER(initial_breaks);
int *create_ordered = LOGICAL(ordered);
double **all_cutpoints = NULL;
const char *cur_node = NULL;
bool debugging = isTRUE(debug);
tabular workspace = { 0 };
tabular orig = { 0 };
discretization_e m = discretization_to_enum(CHAR(STRING_ELT(method, 0)));
discretization_e idisc =
  discretization_to_enum(CHAR(STRING_ELT(initial_discretization, 0)));
SEXP discretized, new_factor;
SEXP attached_cutpoints;

  if (m != HARTEMINK)
    error("unknown joint discretization method.");

  /* store the data in a data table, including names and completeness flags. */
  orig = tabular_from_SEXP(data, 0, 0, R_NilValue);

  /* set up the return value. */
  PROTECT(discretized = allocVector(VECSXP, orig.m.ncols));
  setAttrib(discretized, R_NamesSymbol, getAttrib(data, R_NamesSymbol));

  for (j = 0; j < orig.m.ncols; j++)
    max_nbreaks = (max_nbreaks > ibreaks[j]) ? max_nbreaks : ibreaks[j];

  /* set up the cutpoints, which will be attached to the return value. */
  PROTECT(attached_cutpoints = allocVector(VECSXP, orig.m.ncols));
  setAttrib(attached_cutpoints, R_NamesSymbol, getAttrib(data, R_NamesSymbol));

  /* store the transformed data after the initial discretization, and pass
   * that to Hartemink's method to keep the whole thing modular. */
  workspace = empty_tabular(orig.m.nobs, orig.m.ncols, 0);
  meta_copy_names(&(workspace.m), 0, data);

  /* cutpoints used in the discretization should be stored to produce the
   * labels for the factor levels. */
  all_cutpoints =
    (double **)Calloc2D(orig.m.ncols, max_nbreaks + 1, sizeof(double));

  for (j = 0; j < orig.m.ncols; j++) {

    cur_node = orig.m.names[j];

    /* mark discrete variables as fixed, they should not be modified when
     * levels are collapsed later on. */
    if (orig.m.flag[j].discrete) {

      workspace.dcol[j] = orig.dcol[orig.map[j]];
      workspace.nlvl[j] = orig.nlvl[orig.map[j]];
      workspace.m.flag[j].fixed = TRUE;
      SET_VECTOR_ELT(discretized, j, VECTOR_ELT(data, j));

      continue;

    }/*THEN*/

    if (debugging)
      Rprintf("* %s discretization of variable %s.\n",
        idisc == INTERVAL ? "interval" : "quantile", cur_node);

    /* allocate the factor and save it into the return value. */
    PROTECT(new_factor = allocVector(INTSXP, orig.m.nobs));
    SET_VECTOR_ELT(discretized, j, new_factor);
    UNPROTECT(1);
    workspace.dcol[j] = INTEGER(new_factor);

    /* perform the initial discretization using intervals or quantiles, reducing
     * breaks as needed to avoid zero-length intervals. */
    while (marginal_variable(idisc, orig, j, workspace.dcol[j], ibreaks[j],
             all_cutpoints[j], debugging)) {

      if (ibreaks[j] == nbreaks[j]) {

        Free2D(all_cutpoints, orig.m.ncols);
        FreeTAB(workspace);
        FreeTAB(orig);
        UNPROTECT(2);

        error("discretizing node %s produces zero-length intervals even with %d cutpoints.",
          cur_node, nbreaks[j]);

      }/*THEN*/

      if (debugging)
        Rprintf("  > reducing cutpoints from %d to %d.\n",
          ibreaks[j], ibreaks[j] - 1);

      ibreaks[j]--;

    }/*WHILE*/

    workspace.nlvl[j] = ibreaks[j];

  }/*FOR*/

  /* run Hartemink's algorithm to collapse the intervals produced above. */
  hartemink_discretization(workspace, nbreaks, all_cutpoints, debugging);

  /* construct the labels of the levels and set them. */
  for (j = 0; j < workspace.m.ncols; j++) {

    if (orig.m.flag[j].continuous)
      make_factor(VECTOR_ELT(discretized, j), all_cutpoints[j], nbreaks[j],
        create_ordered[j], attached_cutpoints, j);

  }/*FOR*/

  /* make sure the return value is a data frame. */
  PROTECT(discretized = minimal_data_frame(discretized, orig.m.nobs));
  /* attach the cutpoints to make the discretization reproducible. */
  setAttrib(discretized, BN_CutpointsSymbol, attached_cutpoints);

  FreeTAB(orig);
  FreeTAB(workspace);
  Free2D(all_cutpoints, orig.m.ncols);

  UNPROTECT(3);

  return discretized;

}/*JOINT_DISCRETIZE*/
