
# sanitize the extra arguments passed to the conditional probability algorithms.
check.cpq.args = function(fitted, event, extra.args, method, action) {

  if (has.argument(method, "n", cpq.extra.args))
    extra.args[["n"]] = check.particles(extra.args[["n"]], fitted = fitted)

  if (has.argument(method, "batch", cpq.extra.args)) {

    if (!is.null(extra.args[["batch"]]) &&
        (action == "cpdist") && (method == "lw")) {

      extra.args[["batch"]] = NULL
      warning(" 'batch' will be ignored for speed and memory efficiency.")

    }#THEN
    else {

      extra.args[["batch"]] =
        check.batching(extra.args[["batch"]], sample.size = extra.args[["n"]])

    }#ELSE

  }#THEN

  if (has.argument(method, "query.nodes", cpq.extra.args)) {

    if (!is.null(extra.args[["query.nodes"]])) {

      check.nodes(extra.args[["query.nodes"]], graph = fitted)

      # make sure the nodes to be simulated are included.
      if (action == "cpdist")
        extra.args[["query.nodes"]] =
          unique(c(event, extra.args[["query.nodes"]]))

    }#THEN

  }#THEN

  # warn about and remove unused arguments.
  extra.args = check.unused.args(extra.args, cpq.extra.args[[method]])

  return(extra.args)

}#CHECK.CPQ.ARGS

# check that evidence in list format can be evaluated at all.
check.evidence.evaluation = function(evidence) {

  if (missing(evidence))
    stop("evidence must be a list with elements named after the nodes in the graph.")

  value = try(evidence, silent = TRUE)

  if (is(value, "try-error"))
    stop("evidence must be a list with elements named after the nodes in the ",
      "graph, but evaluating it failed with: ",
      conditionMessage(attr(value, "condition")))

  return(value)

}#CHECK.EVIDENCE.EVALUATION

# check evidence in list format.
check.evidence = function(evidence, graph, ideal.only = FALSE,
    counterfactual = FALSE) {

  # check whether evidence is there.
  if (missing(evidence))
    stop("evidence must be a list with elements named after the nodes in the graph.")
  # if evidence is TRUE there's nothing to check.
  if (identical(evidence, TRUE))
    return(TRUE)
  # check whether evidence is a named list.
  if (!is(evidence, "list") || is.null(names(evidence)))
    stop("evidence must be a list with elements named after the nodes in the graph.")
  # check the node labels in evidence (disallowing exogenous nodes).
  check.nodes(names(evidence), graph = graph)
  if (is(graph, "scm"))
    roles = graph$roles
  else if (is(graph, "bn"))
    roles = graph$learning$roles
  else if (is(graph, "bn.fit"))
    roles = attr(graph, "roles")
  else
    roles = NULL

  if (!is.null(roles))
    if (any(names(evidence) %in% roles$exogenous))
      stop("evidence cannot include exogenous nodes.")

  # for counterfactual queries, switch from factual to counterfactual nodes with
  # a warning (and some manual label switching when lacking better options).
  if (counterfactual) {

    factual.evidence = intersect(names(evidence), roles$factual)
    if (length(factual.evidence) > 0) {

      # the labels of the corresponding counterfactual nodes.
      if (is(graph, "scm"))
        counterfactual.evidence = sapply(factual.evidence,
          function(f) graph$nodes[[f]]$counterfactual, USE.NAMES = FALSE)
      else
        counterfactual.evidence = .ctf(factual.evidence)

      warning("evidence contains factual nodes ", sQuote(factual.evidence),
              ", applying to ", sQuote(counterfactual.evidence), " instead.")

      for (i in seq_along(factual.evidence))
        names(evidence)[names(evidence) == factual.evidence[i]] =
          counterfactual.evidence[i]

    }#THEN

  }#THEN

  # nothing else to check without a fitted network.
  if (is(graph, c("bn", "scm")))
    return(evidence)

  # check the evidence is appropriate for the nodes.
  for (fixed in names(evidence)) {

    # extract the node and the evidence.
    cur = graph[[fixed]]
    ev = evidence[[fixed]]

    # if only ideal interventions are allowed, the evidence for each node
    # will have length equal to 1.
    if (ideal.only)
      if (length(ev) > 1)
        stop("only ideal interventions are allowed for node '", fixed,
             "', but multiple values are provided.")

    # duplicated values do not make sense in most situations.
    if (any(duplicated(ev))) {

      ev = unique(ev)
      warning("duplicated values in the evidence for node '", fixed, "'.")

    }#THEN

    if (is(cur, c("bn.fit.dnode", "bn.fit.onode"))) {

      if (is.factor(ev))
        evidence[[fixed]] = ev = as.character(ev)

      if (!is.string.vector(ev) || any(ev %notin% dimnames(cur$prob)[[1]]))
        stop("the evidence for node '", fixed, "' must be valid levels.")

    }#THEN
    else if (is(cur, c("bn.fit.gnode", "bn.fit.cgnode", "bn.fit.zihpnode",
                       "bn.fit.zinbnode"))) {

      # for continuous nodes evidence must be real numbers.
      if (!is.real.vector(ev) || (length(ev) %notin% 1:2))
        stop("the evidence for node '", fixed, "' must be a real number or a finite interval.")
      storage.mode(ev) = "double"
      # make sure interval boundaries are in the right order.
      evidence[[fixed]] = sort(ev)

    }#THEN

  }#FOR

  return(evidence)

}#CHECK.EVIDENCE

# check the number of particles in Monte Carlo inference.
check.particles = function(n, fitted) {

  if (!is.null(n)) {

    if (!is.positive.integer(n))
      stop("the number of observations to be sampled must be a positive integer number.")

  }#THEN
  else {

    # this is a rule of thumb, the error of the estimate has no closed-form
    # expression (Koller & Friedman).
    if (!is(fitted, "bn.fit.gnet"))
      n = 5000 * max(1, round(log10(nparams.fitted(fitted))))
    else
      n = 500 * nparams.fitted(fitted)

  }#ELSE

  return(n)

}#CHECK.PARTICLES

# check batch size against sample size.
check.batching = function(batch, sample.size) {

  if (!is.null(batch)) {

    if (!is.positive.integer(batch))
      stop("the number of observations to be sampled must be a positive integer number.")

    if (batch > sample.size) {

      warning("cannot generate a batch bigger than the whole generated data set.")
      warning("batch size will be ignored.")

    }#THEN

  }#THEN
  else {

    # perform small simulations in a single batch, and split larger ones.
    batch = min(sample.size, 10^4)

  }#ELSE

  return(batch)

}#CHECK.BATCHING

