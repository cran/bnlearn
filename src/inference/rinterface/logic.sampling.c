#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/data.table.h"
#include "../../fitted/fitted.h"
#include "../../include/globals.h"
#include "../../include/sampling.h"
#include "../../minimal/data.frame.h"
#include "../../minimal/strings.h"
#include "cpq.common.h"

/* working memory freed on return. */
typedef struct {

  fitted_bn bn;        /* the fitted network to sample from. */
  int *colmap;         /* output column mapping (cpdist only, else NULL). */
  int *rows;           /* rows kept in the current batch (cpdist only). */

} cpq_scratch;

static void free_scratch(cpq_scratch *sc) {

  Free1D(sc->colmap);
  Free1D(sc->rows);
  FreeFittedBN(sc->bn);

}/*FREE_SCRATCH*/

/* -- logic sampling (query) ------------------------------------------------ */

/* the running sample counts. */
typedef struct {

  int total;           /* count of samples matching the evidence. */
  int matching;        /* count of samples matching event and evidence. */

} counts;

/* process one batch of observations. */
static void ls_batch(const cpq_query *q, cpq_scratch *sc, SEXP buffer, int m,
    counts *acc, int debug) {

int i = 0, nprot = 0, *ev = NULL, *evt = NULL;
int batch_total = 0, batch_matching = 0;
int event_true = isTRUE(q->target), evidence_true = isTRUE(q->evidence);
tabular dt = { 0 };
SEXP env = R_NilValue, rsxp = R_NilValue;

  /* reuse the buffer in place; logic sampling never fixes any node. */
  dt = tabular_from_SEXP(buffer, 0, 0, R_NilValue);
  c_rbn_master(sc->bn, dt, NULL, FALSE);
  FreeTAB(dt);

  if (debug)
    Rprintf("* generated %d samples from the bayesian network.\n", m);

  /* build the evaluation environment once for both event and evidence. */
  if (!evidence_true || !event_true) {

    env = make_data_env(buffer, q->eval_env);
    nprot++;

  }/*THEN*/

  /* evaluate the evidence. */
  if (!evidence_true) {

    rsxp = eval(q->evidence, env);
    PROTECT(rsxp);
    nprot++;
    if (TYPEOF(rsxp) != LGLSXP)
      error("evidence must evaluate to a logical vector.");
    if (length(rsxp) != m)
      error("logical vector for evidence is of length %d instead of %d.",
        length(rsxp), m);
    ev = LOGICAL(rsxp);

  }/*THEN*/

  /* evaluate the event. */
  if (!event_true) {

    rsxp = eval(q->target, env);
    PROTECT(rsxp);
    nprot++;
    if (TYPEOF(rsxp) != LGLSXP)
      error("event must evaluate to a logical vector.");
    if (length(rsxp) != m)
      error("logical vector for event is of length %d instead of %d.",
        length(rsxp), m);
    evt = LOGICAL(rsxp);

  }/*THEN*/

  /* count the samples matching the evidence (and not missing on the event) and
   * those matching both */
  for (i = 0; i < m; i++) {

    int fev = evidence_true || (ev[i] != NA_LOGICAL && ev[i]);
    int evt_notna = event_true || (evt[i] != NA_LOGICAL);
    int evt_true = event_true || (evt[i] != NA_LOGICAL && evt[i]);

    if (fev && evt_notna)
      batch_total++;
    if (fev && evt_true)
      batch_matching++;

  }/*FOR*/

  acc->total += batch_total;
  acc->matching += batch_matching;

  if (nprot > 0)
    UNPROTECT(nprot);

  if (debug) {

    double ratio =
      (batch_total == 0) ? 0 : (double)batch_matching / batch_total;

    if (!evidence_true)
      Rprintf("  > evidence matches %d samples out of %d (p = %.7g).\n",
        batch_total, m, (double)batch_total / m);
    else
      Rprintf("  > evidence matches %d samples out of %d (p = 1).\n", m, m);

    if (!event_true)
      Rprintf("  > event matches %d samples out of %d (p = %.7g).\n",
        batch_matching, batch_total, ratio);
    else
      Rprintf("  > event matches %d samples out of %d (p = 1).\n",
        batch_total, batch_total);

  }/*THEN*/

}/*LS_BATCH*/

/* the batch loop. */
static double ls_loop(const cpq_query *q, cpq_scratch *sc, int n, int batch,
    counts *out, int debug) {

int b = 0, nbatches = n / batch, last = n % batch, nprot = 0;
int nrun = nbatches + (last > 0);
double result = 0;
counts acc = { 0, 0 };
SEXP buffer_full = R_NilValue, buffer_last = R_NilValue;

  if (nbatches > 0) {

    PROTECT(buffer_full = fit2df(q->fitted, batch));
    nprot++;

    for (b = 0; b < nbatches; b++)
      ls_batch(q, sc, buffer_full, batch, &acc, debug);

  }/*THEN*/

  if (last > 0) {

    PROTECT(buffer_last = fit2df(q->fitted, last));
    nprot++;
    ls_batch(q, sc, buffer_last, last, &acc, debug);

  }/*THEN*/

  result = (acc.total == 0) ? 0 : (double)acc.matching / acc.total;

  if (debug && (nrun > 1)) {

    Rprintf("* generated a grand total of %d samples.\n", n);
    Rprintf("  > event matches %d samples out of %d (p = %.7g).\n",
      acc.matching, acc.total, result);

  }/*THEN*/

  UNPROTECT(nprot);

  *out = acc;

  return result;

}/*LS_LOOP*/

/* conditional probability query with logic sampling. */
SEXP logic_sampling(SEXP fitted, SEXP event, SEXP evidence, SEXP n, SEXP batch,
    SEXP eval_env, SEXP debug) {

cpq_query q;
cpq_scratch sc = { 0 };
counts acc = { 0 };
double result;
SEXP probability, pooling;

  /* the query to answer. */
  q.fitted = fitted;
  q.target = event;
  q.evidence = evidence;
  q.eval_env = eval_env;

  /* the working memory. */
  sc.bn = fitted_network_from_SEXP(fitted);

  result = ls_loop(&q, &sc, INT(n), INT(batch), &acc, isTRUE(debug));
  free_scratch(&sc);

  /* return the counts as well, to pool separate queries. */
  PROTECT(probability = ScalarReal(result));
  PROTECT(pooling = allocVector(REALSXP, 2));
  REAL(pooling)[0] = acc.matching;
  REAL(pooling)[1] = acc.total;
  setAttrib(probability, BN_MassesSymbol, pooling);

  UNPROTECT(2);

  return probability;

}/*LOGIC_SAMPLING*/

/* -- logic sampling (distribution) ----------------------------------------- */

/* the growing result: target columns, over-allocated, trimmed at end. */
typedef struct {

  SEXP frame;          /* over-allocated result (target columns, n rows). */
  int ncols;           /* number of target columns. */
  int kept;            /* number of matching rows kept so far. */

} builder;

/* generate and process one batch of observations. */
static void ld_batch(const cpq_query *q, cpq_scratch *sc, SEXP buffer, int m,
    builder *acc, int debug) {

int i = 0, oj = 0, len = 0, nprot = 0, nkeep = 0, *ev = NULL;
int evidence_true = isTRUE(q->evidence);
tabular dt = { 0 };
SEXP rsxp = R_NilValue;

  /* reuse the buffer in place; logic sampling never fixes any node. */
  dt = tabular_from_SEXP(buffer, 0, 0, R_NilValue);
  c_rbn_master(sc->bn, dt, NULL, FALSE);
  FreeTAB(dt);

  if (debug)
    Rprintf("* generated %d samples from the bayesian network.\n", m);

  /* evaluate the evidence. */
  if (!evidence_true) {

    SEXP env = make_data_env(buffer, q->eval_env);
    nprot++;
    PROTECT(rsxp = eval(q->evidence, env));
    nprot++;
    if (TYPEOF(rsxp) != LGLSXP)
      error("evidence must evaluate to a logical vector.");
    len = length(rsxp);
    if ((len != 1) && (len != m))
      error("logical vector for evidence is of length %d instead of %d.",
        len, m);
    ev = LOGICAL(rsxp);

  }/*THEN*/

  /* find the rows that match the evidence... */
  for (i = 0; i < m; i++) {

    int keep = evidence_true;

    if (!evidence_true) {

      int ri = ev[(len == 1) ? 0 : i];
      keep = (ri != NA_LOGICAL) && ri;

    }/*THEN*/

    if (keep)
      sc->rows[nkeep++] = i;

  }/*FOR*/

  /* ... and copy them into the accumulator, one column at a time. */
  for (oj = 0; oj < acc->ncols; oj++) {

    SEXP bcol = VECTOR_ELT(buffer, sc->colmap[oj]);
    SEXP ocol = VECTOR_ELT(acc->frame, oj);

    if (TYPEOF(ocol) == REALSXP) {

      double *src = REAL(bcol), *dst = REAL(ocol) + acc->kept;

      for (i = 0; i < nkeep; i++)
        dst[i] = src[sc->rows[i]];

    }/*THEN*/
    else {

      int *src = INTEGER(bcol), *dst = INTEGER(ocol) + acc->kept;

      for (i = 0; i < nkeep; i++)
        dst[i] = src[sc->rows[i]];

    }/*ELSE*/

  }/*FOR*/

  acc->kept += nkeep;

  if (nprot > 0)
    UNPROTECT(nprot);

  if (debug)
    Rprintf("  > evidence matches %d samples out of %d (p = %.7g).\n",
      nkeep, m, (double)nkeep / m);

}/*LD_BATCH*/

/* the batch loop. */
static SEXP ld_loop(const cpq_query *q, cpq_scratch *sc, int n, int batch,
    int debug) {

int b = 0, i = 0, oj = 0, nbatches = n / batch, last = n % batch, nprot = 0;
int nrun = nbatches + (last > 0);
builder acc;
SEXP buffer_full = R_NilValue, buffer_last = R_NilValue;
SEXP names, result;

  /* the result object, to be grown as we go. */
  acc.frame = R_NilValue;
  acc.ncols = length(q->target);
  acc.kept = 0;

  /* over-allocated accumulator: the target columns at n rows. */
  PROTECT(acc.frame = allocVector(VECSXP, acc.ncols));
  nprot++;
  for (oj = 0; oj < acc.ncols; oj++)
    SET_VECTOR_ELT(acc.frame, oj,
      fitnode2df(q->fitted, STRING_ELT(q->target, oj), n));

  /* map each accumulator column to its column in the generated data. */
  names = getAttrib(q->fitted, R_NamesSymbol);
  for (oj = 0; oj < acc.ncols; oj++)
    for (i = 0; i < length(names); i++)
      if (strcmp(CHAR(STRING_ELT(names, i)),
            CHAR(STRING_ELT(q->target, oj))) == 0) {

        sc->colmap[oj] = i;
        break;

      }/*THEN*/

  /* reuse one buffer for the full-size batches, and a smaller one for the
   * final partial batch. */
  if (nbatches > 0) {

    PROTECT(buffer_full = fit2df(q->fitted, batch));
    nprot++;

    for (b = 0; b < nbatches; b++)
      ld_batch(q, sc, buffer_full, batch, &acc, debug);

  }/*THEN*/

  if (last > 0) {

    PROTECT(buffer_last = fit2df(q->fitted, last));
    nprot++;
    ld_batch(q, sc, buffer_last, last, &acc, debug);

  }/*THEN*/

  /* trim the accumulator to the rows actually kept. */
  PROTECT(result = allocVector(VECSXP, acc.ncols));
  nprot++;

  for (oj = 0; oj < acc.ncols; oj++) {

    SEXP ocol = VECTOR_ELT(acc.frame, oj), tcol;

    PROTECT(tcol = allocVector(TYPEOF(ocol), acc.kept));
    if (TYPEOF(ocol) == REALSXP)
      for (i = 0; i < acc.kept; i++)
        REAL(tcol)[i] = REAL(ocol)[i];
    else
      for (i = 0; i < acc.kept; i++)
        INTEGER(tcol)[i] = INTEGER(ocol)[i];
    copyMostAttrib(ocol, tcol);
    SET_VECTOR_ELT(result, oj, tcol);
    UNPROTECT(1);

  }/*FOR*/

  setAttrib(result, R_NamesSymbol, q->target);
  minimal_data_frame(result, acc.kept);
  setAttrib(result, BN_MethodSymbol, mkString("ls"));
  setAttrib(result, R_ClassSymbol, mkStringVec(2, "bn.cpdist", "data.frame"));

  if (debug && (nrun > 1)) {

    Rprintf("* generated a grand total of %d samples.\n", n);
    Rprintf("  > evidence matches %d samples out of %d (p = %.7g).\n",
      acc.kept, n, (double)acc.kept / n);

  }/*THEN*/

  UNPROTECT(nprot);

  return result;

}/*LD_LOOP*/

/* sample from a conditional distribution with logic sampling. */
SEXP logic_distribution(SEXP fitted, SEXP nodes, SEXP evidence, SEXP n,
    SEXP batch, SEXP eval_env, SEXP debug) {

cpq_query q;
cpq_scratch sc = { 0 };
SEXP result;

  /* the query to answer. */
  q.fitted = fitted;
  q.target = nodes;
  q.evidence = evidence;
  q.eval_env = eval_env;

  /* the working memory. */
  sc.bn = fitted_network_from_SEXP(fitted);
  sc.colmap = Calloc1D(length(nodes), sizeof(int));
  sc.rows = Calloc1D(INT(batch), sizeof(int));

  result = ld_loop(&q, &sc, INT(n), INT(batch), isTRUE(debug));
  free_scratch(&sc);

  return result;

}/*LOGIC_DISTRIBUTION*/
