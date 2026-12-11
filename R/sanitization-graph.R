
# check nodes (not necessarily from a bn object).
check.nodes = function(nodes, graph = NULL, min.nodes = 1, max.nodes = Inf) {

  # a node is needed.
  if (missing(nodes))
    stop("no node specified.")
  # nodes must be a vector of character strings.
  if (!is.string.vector(nodes))
    stop("nodes must be a vector of character strings, the labels of the nodes.")
  # empty-string labels cannot identify a node.
  if (any(nzchar(nodes) == 0))
    stop("node labels must not be blank.")
  # no duplicates allowed.
  if (any(duplicated(nodes)))
     stop("node labels must be unique.")
  # required maximum number of nodes.
  if (length(nodes) > max.nodes)
    stop("at most ", max.nodes, " node(s) needed.")
  # required minimum number of nodes (usually 1).
  if (length(nodes) < min.nodes)
    stop("at least ", min.nodes, " node(s) needed.")
  # node must be a valid node label.
  if (!is.null(graph)) {

    if (is(graph, c("bn", "scm")))
      invalid.nodes = nodes %notin% names(graph$nodes)
    else if (is(graph, "bn.fit"))
      invalid.nodes = nodes %notin% names(graph)
    else if (is(graph, c("bn.fit.dnode", "bn.fit.onode", "bn.fit.gnode", "bn.fit.cgnode")))
      invalid.nodes = nodes %notin% c(graph$node, graph$parents)
    else if (is.character(graph))
      invalid.nodes = nodes %notin% graph

    if (any(invalid.nodes))
        stop("invalid node(s) ",
          sQuote(nodes[invalid.nodes]), ".")

  }#THEN

}#CHECK.NODES

# check an arc set.
check.arcs = function(arcs, nodes) {

  # sanitize the set of arcs.
  if (is(arcs, "matrix") || is(arcs, "data.frame")) {

     if (dim(arcs)[2] != 2)
       stop("arc sets must have two columns.")
     if (!all(sapply(arcs, class) == "character"))
       stop("node labels in arc sets must be character strings.")

     if (is.data.frame(arcs))
       arcs = as.matrix(cbind(as.character(arcs[, 1]),
         as.character(arcs[, 2])))

     # be sure to set the column names.
     dimnames(arcs) = list(c(), c("from", "to"))

  }#THEN
  else if (is.character(arcs)) {

    # if there is an even number of labels fit them into a 2-column matrix.
    if ((length(arcs) %% 2) != 0)
      stop("arc sets must have two columns.")

    arcs = matrix(arcs, ncol = 2, byrow = TRUE,
              dimnames = list(c(), c("from", "to")))

  }#THEN
  else {

     stop("an arc set must be a matrix or data.frame with two columns.")

  }#ELSE

  # nodes must be valid node labels.
  if (any(arcs %notin% nodes))
    stop("node(s) ", sQuote(unique(arcs[arcs %notin% nodes])),
         " not present in the graph.")

  # remove duplicate arcs.
  arcs = arcs.unique(arcs, nodes, warn = TRUE)

  # check there are no loops among the arcs.
  loop = (arcs[, "from"] == arcs[, "to"])

  if (any(loop))
    stop("arcs from a node to itself are not allowed: ",
         arcs.to.string(arcs[loop, , drop = FALSE]), ".")

  return(arcs)

}#CHECK.ARCS

# check node groups and partitions.
check.node.groups = function(groups, graph = NULL) {

  # check the node labels.
  if (is.list(groups)) {

    vname = deparse(substitute(groups))

    if (length(groups) == 0)
      stop("no ", vname, " specified.")
    if (!all(sapply(groups, is.character)))
      stop("node labels in '", vname, "' must be character strings.")
    if (!all(sapply(groups, length) > 0))
      stop("all ", vname, " must contain at least one node label.")

    check.nodes(unlist(groups), graph = graph)

  }#THEN
  else {

    check.nodes(groups, graph = graph)

  }#ELSE

}#CHECK.NODE.GROUPS

# check whether a graph is completely directed (has no undirected arcs).
is.completely.directed = function(x) {

  if (nrow(x$arcs) == 0)
    return(TRUE)

  .Call(call_completely_directed,
        arcs = x$arcs,
        nnodes = names(x$nodes))

}#IS.COMPLETELY.DIRECTED

# generic is.acyclic backend (calls the right one for the graph at hand).
is.acyclic = function(arcs, nodes, return.nodes = FALSE, directed = FALSE,
    debug = FALSE) {

  .Call(call_is_acyclic,
        arcs = arcs,
        nodes = nodes,
        return.nodes = return.nodes,
        directed = directed,
        debug = debug)

}#IS.ACYCLIC

# check whether a graph is a CPDAG.
valid.cpdag.backend = function(x, debug = FALSE) {

  # a CPDAG should be acyclic.
  if (!is.acyclic(arcs = x$arcs, nodes = names(x$nodes), directed = TRUE)) {

    if (debug)
      cat("@ the graph contains cycles.\n")

    return(FALSE)

  }#THEN

  ## all connected components should be chordal.
  if (!all(connected.components(x, debug = debug)$chordal)) {

    if (debug)
      cat("@ not all connected components are chordal.\n")

    return(FALSE)

  }#THEN

  # the v-structures and the compelled arcs must be the same as those
  # identified by cpdag.backend(); the skeleton will always be the same since
  # cpdag.backend() only changes arc directions.
  if (!isTRUE(equal.backend.bn(x, cpdag.backend(x = x)))) {

    if (debug)
      cat("@ the v-structures and/or the compelled arcs are different.\n")

    return(FALSE)

  }#THEN

  return(TRUE)

}#VALID.CPDAG.BACKEND

# check the label of arc operations used to perturb graphs.
check.perturb.ops = function(ops) {

  if (missing(ops) || !is.string.vector(ops))
    stop("'ops' must be a vector of strings, one or more of 'set', 'drop', 'reverse'.")
  if (any(ops %notin% c("set", "drop", "reverse")))
    stop("'ops' must be a subset of c('set', 'drop', 'reverse').")

  # deduplicate op labels, to avoid biasing their sampling.
  ops = unique(ops)

  return(ops)

}#CHECK.PERTURB.OPS
