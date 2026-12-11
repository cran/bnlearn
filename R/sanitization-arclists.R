
# build a valid whitelist.
build.whitelist = function(whitelist, nodes, data, algo, criterion) {

  # no whitelist, nothing to do.
  if (missing(whitelist) || is.null(whitelist))
    return(NULL)

  if (is(whitelist, c("matrix", "data.frame"))) {

    if (dim(whitelist)[2] != 2)
      stop("whitelist must have two columns.")

    if (is.data.frame(whitelist))
      whitelist = as.matrix(cbind(as.character(whitelist[, 1]),
        as.character(whitelist[, 2])))

  }#THEN
  else if (is.character(whitelist)) {

    if (length(whitelist) != 2)
      stop("whitelist must have two columns.")

    whitelist = matrix(whitelist, ncol = 2, byrow = TRUE)

  }#THEN
  else {

    stop("whitelist must be a matrix or data.frame with two columns.")

  }#ELSE

  # drop duplicate rows.
  whitelist = arcs.unique(whitelist, nodes, warn = TRUE)
  # add column names for easy reference.
  colnames(whitelist) = c("from", "to")

  # check all the names in the whitelist against the column names of x.
  if (any(unique(as.vector(whitelist)) %notin% nodes))
    stop("unknown node label present in the whitelist.")
  # arcs from a node to itself cannot be included in any graph.
  loops = (whitelist[, "from"] == whitelist[, "to"])
  if (any(loops))
    stop("arcs from a node to itself are not allowed in the whitelist: ",
      arcs.to.string(whitelist[loops, , drop = FALSE]), ".")
  # check that whitelisted arcs do not violate parametric assumptions.
  whitelist = check.arcs.against.assumptions(whitelist, data, criterion)

  if (algo %in% score.based.algorithms) {

    # the whitelist should contain only directed arcs.
    if (any(which.undirected(whitelist, nodes = nodes)))
      stop("score-based algorithms do not support whitelisting both directions of an arc.")

  }#THEN
  else if (algo %in% mim.based.algorithms) {

    # all arcs in the whitelist are treated as undirected, because these
    # algorithms operate in the space of undirected graphs.
    whitelist = arcs.unique(arcs.rbind(whitelist, whitelist,
                  reverse2 = TRUE), nodes)

  }#THEN

  # if the whitelist itself contains cycles, no acyclic graph can be learned.
  if (!is.acyclic(whitelist, nodes = nodes,
         directed = (algo %in% c(constraint.based.algorithms, "aracne"))))
    stop("this whitelist does not allow an acyclic graph.")

  return(whitelist)

}#BUILD.WHITELIST

check.arcs.against.assumptions = function(arcs, data, criterion) {

  # only conditional Gaussian networks restrict the directions of the arcs.
  if (criterion %notin% c(available.mixedcg.tests, available.mixedcg.scores,
                        available.cgbn.fits, "bn.fit.cgnet"))
    return(arcs)

  nodes = names(data)
  narcs = nrow(arcs)

  # nothing to check in an empty arc set.
  if (narcs == 0) {

    dimnames(arcs) = list(NULL, c("from", "to"))
    return(arcs)

  }#THEN

  # only look at the nodes in the arcs, unless they are most of the nodes.
  pos = match(arcs, nodes)

  if (2 * narcs < length(nodes)) {

    used = which(tabulate(pos, nbins = length(nodes)) > 0L)
    discrete = logical(length(nodes))
    discrete[used] = !vapply(.subset(data, used), is.double, logical(1))

  }#THEN
  else {

    discrete = !vapply(data, is.double, logical(1))

  }#ELSE

  # arcs cannot point from continuous nodes to discrete nodes.
  illegal = !discrete[pos[seq_len(narcs)]] & discrete[pos[narcs + seq_len(narcs)]]

  if (any(illegal)) {

    undirected = which.undirected(arcs, nodes)

    # directed arcs are an error, undirected arcs just lose that direction.
    for (i in which(illegal)) {

      if (!undirected[i])
        stop("arc ", arcs[i, 1], " -> ", arcs[i, 2],
             " violates the assumptions of the model.")

      warning("the direction ", arcs[i, 1], " -> ", arcs[i, 2], " of ",
        arcs[i, 1], " - ", arcs[i, 2],
        " violates the assumptions of the model and will be ignored.")

    }#FOR

    arcs = arcs[!illegal, , drop = FALSE]

  }#THEN

  dimnames(arcs) = list(NULL, c("from", "to"))

  return(arcs)

}#CHECK.ARCS.AGAINST.ASSUMPTIONS

list.illegal.arcs = function(nodes, data, criterion) {

  # only conditional Gaussian networks have illegal arcs.
  if (criterion %notin% c(available.mixedcg.tests, available.mixedcg.scores,
                        available.cgbn.fits, "bn.fit.cgnet"))
    return(NULL)

  # discrete variables are factors in the data and discrete or ordinal nodes in a
  # fitted network.
  if (is.data.frame(data))
    discrete = !vapply(data, is.double, logical(1))
  else
    discrete = vapply(unclass(data), inherits, logical(1),
                 c("bn.fit.dnode", "bn.fit.onode"))

  dpar = nodes[discrete]
  gpar = nodes[!discrete]

  # arcs cannot point from continuous nodes to discrete nodes; tiers.backend()
  # does not handle empty tiers.
  if ((length(dpar) == 0) || (length(gpar) == 0))
    return(matrix(character(0), nrow = 0, ncol = 2,
             dimnames = list(NULL, c("from", "to"))))

  return(tiers.backend(list(dpar, gpar)))

}#LIST.ILLEGAL.ARCS

# build a valid blacklist.
build.blacklist = function(blacklist, whitelist, nodes, algo) {

  if (missing(blacklist))
    blacklist = NULL

  if (!is.null(blacklist)) {

    if (is(blacklist, c("matrix", "data.frame"))) {

      if (dim(blacklist)[2] != 2)
        stop("blacklist must have two columns.")

      if (is.data.frame(blacklist))
        blacklist = as.matrix(cbind(as.character(blacklist[, 1]),
          as.character(blacklist[, 2])))

    }#THEN
    else if (is.character(blacklist)) {

      if (length(blacklist) != 2)
        stop("blacklist must have two columns.")

      blacklist = matrix(blacklist, ncol = 2, byrow = TRUE)

    }#THEN
    else {

      stop("blacklist must be a matrix or data.frame with two columns.")

    }#ELSE

    # check all the names in the blacklist against the column names of x.
    if (any(unique(as.vector(blacklist)) %notin% nodes))
      stop("unknown node label present in the blacklist.")

    if (algo %in% mim.based.algorithms) {

      # all arcs in the blacklist are treated as undirected, because these
      # algorithms operate in the space of undirected graphs.
      blacklist = arcs.rbind(blacklist, blacklist, reverse2 = TRUE)

    }#THEN

    # drop duplicate rows.
    blacklist = arcs.unique(blacklist, nodes)

  }#THEN

  # update blacklist to agree with whitelist.
  # NOTE: whitelist and blacklist relationship is the same as hosts.allow
  # and hosts.deny.
  if (!is.null(whitelist)) {

    # if x -> y is whitelisted but y -> x is not, it is to be blacklisted.
    to.add = apply(whitelist, 1, function(x)
               is.whitelisted(whitelist, x[c(2, 1)]))
    blacklist = arcs.rbind(blacklist, whitelist[!to.add, c(2, 1)])

    # if x -> y is whitelisted, it is to be removed from the blacklist.
    if (!is.null(blacklist)) {

      blacklist = blacklist[!apply(blacklist, 1,
        function(x){ is.whitelisted(whitelist, x) }),]

      # also drop duplicate rows.
      blacklist = arcs.unique(matrix(blacklist, ncol = 2, byrow = FALSE), nodes)

    }#THEN

  }#THEN

  # set the column names.
  if (!is.null(blacklist))
    colnames(blacklist) = c("from", "to")

  return(blacklist)

}#BUILD.BLACKLIST


# check the arcs against the whitelist and the blacklist.
check.arcs.vs.lists = function(arcs, whitelist, blacklist) {

  blacklisted = rep(FALSE, nrow(arcs))
  missing = logical(0)

  if (!is.null(blacklist) && (nrow(arcs) > 0)) {

    # undirected arcs are blacklisted only if both directions are.
    undirected = which.undirected(arcs)
    blacklisted = which.listed(arcs, blacklist) &
      (!undirected | which.listed(arcs[, 2:1, drop = FALSE], blacklist))

  }#THEN

  if (!is.null(whitelist)) {

    # whitelisting both directions allows either of them.
    present = which.listed(whitelist, arcs)
    reversed = which.listed(whitelist[, 2:1, drop = FALSE], arcs) &
      which.listed(whitelist[, 2:1, drop = FALSE], whitelist)
    missing = !(present | reversed)

  }#THEN

  return(list(whitelist = missing, blacklist = blacklisted))

}#CHECK.ARCS.VS.LISTS
