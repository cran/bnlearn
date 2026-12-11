#ifndef INFERENCE_SAMPLING_HEADER
#define INFERENCE_SAMPLING_HEADER

#include "../fitted/fitted.h"
#include "../core/data.table.h"

/* evidence (fixed nodes) for random generation, indexed by node. */
typedef struct {

  int n;       /* number of fixed values (0 = node not fixed). */
  int *idx;    /* discrete: 1-based level indexes, or NULL. */
  double *val; /* continuous: point (n = 1) or interval (n = 2), or NULL. */

} fixed_node;

/* from rbn.c */
void c_rbn_master(fitted_bn fitted, tabular result, fixed_node *fixed,
    bool debugging);

/* from rinterface/rbn.c */
fixed_node *evidence_from_SEXP(SEXP fix, fitted_bn fitted);
void FreeEvidence(fixed_node *fixed, int nnodes);

/* from likelihood.weighting.c */
double c_lw_weights(fitted_bn bn, tabular dt, double *w, bool debugging);

/* from rinterface/likelihood.weighting.c */
tabular lw_data_from_SEXP(SEXP data, SEXP fitted, SEXP keep);

#endif
