#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../fitted/fitted.h"
#include "../../include/globals.h"
#include "../../minimal/common.h"
#include "../loglikelihood/loglikelihood.h"

/* multi-purpose log-likelihood function for data and a fitted network. */
SEXP loglikelihood_function(SEXP fitted, SEXP data, SEXP by_sample,
    SEXP keep_nodes, SEXP propagate_missing, SEXP debug) {

int ndata = length(VECTOR_ELT(data, 0));
double *loglik = NULL, nparams = 0;
fitted_bn bn = fitted_network_from_SEXP(fitted);
bool by = isTRUE(by_sample), propagate = isTRUE(propagate_missing);
bool debugging = isTRUE(debug);
tabular dt = { 0 };
SEXP keep, loglikelihood;

  /* allocate the return value. */
  if (by) {

    PROTECT(loglikelihood = allocVector(REALSXP, ndata));
    loglik = REAL(loglikelihood);
    memset(loglik, '\0', sizeof(double) * ndata);

  }/*THEN*/
  else {

    PROTECT(loglikelihood = ScalarReal(0));
    loglik = Calloc1D(ndata, sizeof(double));

  }/*ELSE*/

  /* find out which nodes to compute the log-likelihood for. */
  PROTECT(keep = match(keep_nodes, getAttrib(fitted, R_NamesSymbol), 0));
  dt = tabular_from_SEXP(data, 0, 0, keep);

  if (bn.type == DNET || bn.type == ONET || bn.type == DONET) {

    if (debugging)
      Rprintf("> computing the log-likelihood of a discrete network.\n");

    if (by)
      bysample_discrete_loglikelihood(bn, dt, loglik, debugging);
    else
      NUM(loglikelihood) =
        data_discrete_loglikelihood(bn, dt, propagate, debugging);

  }/*THEN*/
  else if (bn.type == GNET) {

    if (debugging)
      Rprintf("> computing the log-likelihood of a Gaussian network.\n");

    if (by)
      bysample_gaussian_loglikelihood(bn, dt, loglik, FALSE, debugging);
    else
      NUM(loglikelihood) =
        data_gaussian_loglikelihood(bn, dt, loglik, propagate, debugging);

  }/*THEN*/
  else if (bn.type == CGNET) {

    if (debugging)
      Rprintf("> computing the log-likelihood of a conditional Gaussian network.\n");

    if (by)
      bysample_clgaussian_loglikelihood(bn, dt, loglik, FALSE, debugging);
    else
      NUM(loglikelihood) =
        data_clgaussian_loglikelihood(bn, dt, loglik, propagate, debugging);

  }/*THEN*/
  else if (bn.type == ZINET) {

    if (debugging)
      Rprintf("> computing the log-likelihood of a zero-inflated network.\n");

    if (by)
      bysample_zeroinflated_loglikelihood(bn, dt, loglik, FALSE, debugging);
    else
      NUM(loglikelihood) =
        data_zeroinflated_loglikelihood(bn, dt, loglik, propagate, debugging);

  }/*THEN*/
  else {

    /* free the working memory before bailing out. */
    FreeTAB(dt);
    if (!by)
      Free1D(loglik);
    FreeFittedBN(bn);

    error("unknown network type, unable to compute the log-likelihood.");

  }/*ELSE*/

  FreeTAB(dt);

  /* compute the number of parameters, only for the nodes we are scoring. */
  for (int i = 0; i < bn.nnodes; i++)
    if (INTEGER(keep)[i] != 0)
      nparams += nparams_fitted_node(bn.ldists[i], bn.node_types[i]);

  /* set the class and the expected attributes. */
  setAttrib(loglikelihood, R_ClassSymbol, mkString("logLik"));
  setAttrib(loglikelihood, BN_NobsSymbol, ScalarReal(ndata));
  setAttrib(loglikelihood, BN_DfSymbol, ScalarReal(nparams));

  if (!by)
    Free1D(loglik);
  FreeFittedBN(bn);
  UNPROTECT(2);

  return loglikelihood;

}/*LOGLIKELIHOOD_FUNCTION*/
