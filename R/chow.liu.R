
chow.liu.backend = function(data, nodes, estimator, whitelist, blacklist,
    conditional = NULL, debug = FALSE) {

  # fix the whitelist and the blacklist to keep the C side simple.
  if (!is.null(blacklist)) {

    # arcs must be blacklisted in both directions, so keep only
    # the undirected ones.
    blacklist = blacklist[which.undirected(blacklist, nodes), , drop = TRUE]
    # keep only one direction for each blacklisted arc.
    blacklist = pdag2dag.backend(blacklist, nodes)

  }#THEN

  if (!is.null(whitelist)) {

    # keep only one direction for each whitelisted arc.
    whitelist = pdag2dag.backend(whitelist, nodes)

    # the chow-liu algorithm selects exactly length(nodes) - 1 arcs, so the
    # whitelist cannot contain more.
    if (nrow(whitelist) > length(nodes) - 1)
      stop("too many whitelisted arcs, there can be only ", length(nodes) - 1, ".")

  }#THEN

  .Call(call_chow_liu,
        data = data,
        nodes = nodes,
        estimator = estimator,
        whitelist = whitelist,
        blacklist = blacklist,
        conditional = conditional,
        debug = debug)

}#CHOW.LIU.BACKEND

