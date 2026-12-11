#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../core/math.functions.h"
#include "../../fitted/fitted.h"
#include "../../include/globals.h"
#include "../../include/sampling.h"
#include "../../minimal/common.h"
#include "../../minimal/data.frame.h"
#include "../../minimal/strings.h"
#include "../../sanitization/data.h"
#include "cpq.common.h"

/* -- particle weights ------------------------------------------------------ */

/* build the tabular passed to c_lw_weights() from the SEXP data. */
tabular lw_data_from_SEXP(SEXP data, SEXP fitted, SEXP keep) {

tabular dt = { 0 };
SEXP keep2;

  /* keep the fixed columns, and bring along their metadata. */
  PROTECT(keep2 = match(keep, getAttrib(fitted, R_NamesSymbol), 0));
  dt = tabular_from_SEXP(data, 0, 0, keep2);
  UNPROTECT(1);

  return dt;

}/*LW_DATA_FROM_SEXP*/

/* -- likelihood weighting (query) ------------------------------------------ */

/* working memory freed on return. */
typedef struct {

  fitted_bn bn;        /* the fitted network to sample from. */
  fixed_node *fixed;   /* the evidence fixed during generation. */
  double *w;           /* likelihood weights, one per generated observation. */

} cpq_scratch;

static void free_scratch(cpq_scratch *sc) {

  Free1D(sc->w);
  if (sc->fixed)
    FreeEvidence(sc->fixed, sc->bn.nnodes);
  FreeFittedBN(sc->bn);

}/*FREE_SCRATCH*/

/* the running probability masses. */
typedef struct {

  double total;        /* accumulated probability mass of the evidence. */
  double matching;     /* accumulated mass of the event and the evidence. */
  double logscale;     /* logarithm of the scale of the accumulated masses. */

} masses;

/* process a batch of observations and accumulate the mass. */
static void ws_batch(const cpq_query *q, cpq_scratch *sc, SEXP buffer, int m,
    masses *acc, int debug) {

int i = 0, *r = NULL;
int event_true = isTRUE(q->target), evidence_true = isTRUE(q->evidence);
double *w = sc->w, logscale = 0;
long double batch_total = 0, batch_matching = 0;
tabular dt = { 0 };
SEXP rsxp = R_NilValue;

  /* reuse the buffer in place. */
  dt = tabular_from_SEXP(buffer, 0, 0, R_NilValue);
  c_rbn_master(sc->bn, dt, sc->fixed, FALSE);
  FreeTAB(dt);

  if (debug)
    Rprintf("* generated %d samples from the bayesian network.\n", m);

  /* evaluate the event, unless it is unconditionally TRUE. */
  if (!event_true) {

    SEXP env = make_data_env(buffer, q->eval_env);
    PROTECT(rsxp = eval(q->target, env));
    if (TYPEOF(rsxp) != LGLSXP)
      error("event must evaluate to a logical vector.");
    if (length(rsxp) != m)
      error("logical vector for event is of length %d instead of %d.",
        length(rsxp), m);
    r = LOGICAL(rsxp);

  }/*THEN*/

  if (evidence_true) {

    /* the weights are all one for an unconditional query. */
    for (i = 0; i < m; i++)
      w[i] = 1;

  }/*THEN*/
  else {

    tabular wt = { 0 };

    add_simulation_metadata(buffer, m);
    wt = lw_data_from_SEXP(buffer, q->fitted,
           getAttrib(q->evidence, R_NamesSymbol));
    logscale = c_lw_weights(sc->bn, wt, w, debug);
    FreeTAB(wt);

  }/*ELSE*/

  /* accumulate the masses over non-missing events. */
  for (i = 0; i < m; i++) {

    int notna = event_true || (r[i] != NA_LOGICAL);
    int match = event_true || (r[i] != NA_LOGICAL && r[i]);

    if (notna)
      batch_total += w[i];
    if (match)
      batch_matching += w[i];

  }/*FOR*/

  /* bring the masses of the batch and the accumulated masses to the same
   * scale, the larger of the two, before adding them up. */
  if ((logscale != R_NegInf) && !ISNAN(logscale)) {

    if (acc->logscale == R_NegInf) {

      acc->logscale = logscale;

    }/*THEN*/
    else if (logscale > acc->logscale) {

      acc->total *= exp(acc->logscale - logscale);
      acc->matching *= exp(acc->logscale - logscale);
      acc->logscale = logscale;

    }/*THEN*/
    else {

      batch_total *= exp(logscale - acc->logscale);
      batch_matching *= exp(logscale - acc->logscale);

    }/*ELSE*/

  }/*THEN*/

  acc->total += (double)batch_total;
  acc->matching += (double)batch_matching;

  if (!event_true)
    UNPROTECT(2);

  if (debug)
    Rprintf("  > event has a probability mass of %.7g out of %.7g "
            "(p = %.7g).\n", (double)batch_matching, (double)batch_total,
            (batch_total == 0) ? 0 : (double)(batch_matching / batch_total));

}/*WS_BATCH*/

/* the batch loop. */
static double ws_loop(const cpq_query *q, cpq_scratch *sc, int n, int batch,
    masses *out, int debug) {

int b = 0, nbatches = n / batch, last = n % batch, nprot = 0;
int nrun = nbatches + (last > 0);
double result = 0;
masses acc;
SEXP buffer_full = R_NilValue, buffer_last = R_NilValue;

  /* no mass has been accumulated yet. */
  acc.total = 0;
  acc.matching = 0;
  acc.logscale = R_NegInf;

  /* reuse one buffer for all the full-size batches ... */
  if (nbatches > 0) {

    PROTECT(buffer_full = fit2df(q->fitted, batch));
    nprot++;

    for (b = 0; b < nbatches; b++)
      ws_batch(q, sc, buffer_full, batch, &acc, debug);

  }/*THEN*/

  /* ... and a smaller one for the final (possibly partial) batch. */
  if (last > 0) {

    PROTECT(buffer_last = fit2df(q->fitted, last));
    nprot++;
    ws_batch(q, sc, buffer_last, last, &acc, debug);

  }/*THEN*/

  /* evidence with probability zero, as in logic sampling. */
  result = (acc.total == 0) ? 0 : acc.matching / acc.total;

  if (debug && (nrun > 1)) {

    Rprintf("* generated a grand total of %d samples.\n", n);
    Rprintf("  > event has a probability mass of %.7g out of %.7g "
            "(p = %.7g).\n", acc.matching, acc.total, result);

  }/*THEN*/

  UNPROTECT(nprot);

  *out = acc;

  return result;

}/*WS_LOOP*/

/* conditional probability query with likelihood weighting. */
SEXP weighting_sampling(SEXP fitted, SEXP event, SEXP evidence, SEXP n,
    SEXP batch, SEXP eval_env, SEXP debug) {

cpq_query q;
cpq_scratch sc = { 0 };
masses acc = { 0 };
double result;
SEXP probability, pooling;

  /* the query to answer. */
  q.fitted = fitted;
  q.target = event;
  q.evidence = evidence;
  q.eval_env = eval_env;

  /* the working memory: network, fixed evidence, and the weights buffer. */
  sc.bn = fitted_network_from_SEXP(fitted);
  sc.fixed = evidence_from_SEXP(evidence, sc.bn);
  sc.w = Calloc1D(INT(batch), sizeof(double));

  result = ws_loop(&q, &sc, INT(n), INT(batch), &acc, isTRUE(debug));
  free_scratch(&sc);

  /* return the masses and their scale as well, to pool separate queries. */
  PROTECT(probability = ScalarReal(result));
  PROTECT(pooling = allocVector(REALSXP, 3));
  REAL(pooling)[0] = acc.matching;
  REAL(pooling)[1] = acc.total;
  REAL(pooling)[2] = acc.logscale;
  setAttrib(probability, BN_MassesSymbol, pooling);

  UNPROTECT(2);

  return probability;

}/*WEIGHTING_SAMPLING*/

/* -- likelihood weighting (distribution) ----------------------------------- */

/* sample observations with the associated likelihood weights. */
SEXP weighting_distribution(SEXP fitted, SEXP nodes, SEXP n, SEXP fix,
    SEXP debug) {

int nsims = INT(n), max_id = 0, nprot = 0;
double *weights = NULL, logscale = 0;
fitted_bn bn = fitted_network_from_SEXP(fitted);
fixed_node *fixed = evidence_from_SEXP(fix, bn);
tabular dt = { 0 };
SEXP result, simulation, wgt, from;

  /* allocate the scratch space for the simulation. */
  PROTECT(simulation = fit2df(fitted, nsims));
  dt = tabular_from_SEXP(simulation, 0, 0, R_NilValue);
  /* generate the random observations. */
  c_rbn_master(bn, dt, fixed, FALSE);
  FreeEvidence(fixed, bn.nnodes);
  /* attach the metadata that c_lw_weights() relies on. */
  add_simulation_metadata(simulation, nsims);
  FreeTAB(dt);

  if (isTRUE(debug))
    Rprintf("* generated %d samples from the bayesian network.\n", nsims);

  /* compute the weights. */
  PROTECT(wgt = allocVector(REALSXP, nsims));
  weights = REAL(wgt);
  from = getAttrib(fix, R_NamesSymbol);
  dt = lw_data_from_SEXP(simulation, fitted, from);
  logscale = c_lw_weights(bn, dt, weights, FALSE);
  FreeTAB(dt);
  FreeFittedBN(bn);

  /* if all weights are NA, the evidence is making it impossible to generate a
   * set of valid random observations. */
  max_id = d_which_max(weights, nsims);

  if (max_id == NA_INTEGER)
    error("all weights are NA, the probability of the evidence is impossible "
          "to compute.");

  /* prepare the return value with all the attributes. */
  PROTECT(result = c_dataframe_column(simulation, nodes, FALSE, TRUE));

  /* if all weights are zero, the evidence has probability zero and no
   * observation is kept, as in logic sampling. */
  if (weights[max_id - 1] == 0) {

    nsims = 0;

    for (int j = 0; j < length(result); j++) {

      SEXP col = VECTOR_ELT(result, j), empty;

      PROTECT(empty = allocVector(TYPEOF(col), 0));
      copyMostAttrib(col, empty);
      SET_VECTOR_ELT(result, j, empty);
      UNPROTECT(1);

    }/*FOR*/

    PROTECT(wgt = allocVector(REALSXP, 0));
    nprot++;

  }/*THEN*/

  /* return the scale of the weights as well, to pool separate simulations. */
  setAttrib(wgt, BN_LogscaleSymbol, ScalarReal(logscale));

  minimal_data_frame(result, nsims);
  setAttrib(result, BN_WeightsSymbol, wgt);
  setAttrib(result, BN_MethodSymbol, mkString("lw"));
  setAttrib(result, R_ClassSymbol, mkStringVec(2, "bn.cpdist", "data.frame"));

  UNPROTECT(3 + nprot);

  return result;

}/*WEIGHTING_DISTRIBUTION*/
