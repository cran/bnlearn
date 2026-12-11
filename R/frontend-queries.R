
# perform conditional probability queries.
cpquery = function(fitted, event, evidence, cluster, method = "ls", ...,
    debug = FALSE) {

  check.fit(fitted)
  check.logical(debug)
  if (missing(event))
    stop("the expression describing the event is missing.")
  if (missing(evidence))
    stop("the expression describing the evidence is missing.")
  check.label(method, choices = cpq.algorithms, labels = cpq.labels,
    argname = "query method", see = "cpquery")
  cluster = check.cluster(cluster)

  if (!is.null(cluster)) {

    # disable debugging, the slaves do not cat() here.
    if (debug) {

      warning("disabling debugging output for parallel computing.")
      debug = FALSE

    }#THEN

  }#THEN

  extra.args = check.cpq.args(fitted = fitted, event = NULL,
                 extra.args = list(...), method = method, action = "cpquery")

  # deparse the expression for the event before passing it to the backend.
  event = substitute(event)

  # recheck event and evidence after deparsing.
  if (!(is.language(event) || identical(event, TRUE)))
    stop("event must be an unevaluated expression or TRUE.")
  if (method == "ls") {

    if (missing(evidence))
      stop("the expression describing the evidence is missing.")

    # deparse evidence expression before passing it to the backend.
    evidence = substitute(evidence)
    # check event and evidence one last time.
    if (!(is.language(evidence) || identical(evidence, TRUE)))
      stop("evidence must be an unevaluated expression or TRUE.")

  }#THEN
  else if (method == "lw") {

    evidence = check.evidence(check.evidence.evaluation(evidence), fitted)

  }#THEN

  # special-case unconditional queries.
  if (isTRUE(event))
    return(1)

  # evaluate event and evidence in the environment cpquery() was called from,
  # to avoid scoping errors when they are built programmatically.
  conditional.probability.query(fitted = fitted, event = event,
    evidence = evidence, method = method, extra = extra.args, cluster = cluster,
    eval.env = parent.frame(), debug = debug)

}#CPQUERY

