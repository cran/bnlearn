# do a partial ordering of the nodes of a graph.
topological.ordering = function(x, start, reverse = FALSE,
    debug = FALSE) {

  if (missing(start))
    roots = root.leaf.nodes(x, leaf = reverse)
  else
    roots = start

  to.do = .Call(call_topological_ordering,
                bn = x,
                root.nodes = roots,
                reverse = reverse,
                debug = debug)

  if (missing(start))
    return(names(sort(to.do)))
  else
    return(names(sort(to.do[to.do > 0])))

}#TOPOLOGICAL.ORDERING

# use the Logic Sampling (LS) algorithm as described in "Bayesian Artificial
# Intelligence", Korb & Nicholson, chap 3.6.1.
rbn.backend = function(x, n, debug = FALSE) {

  .Call(call_rbn_master,
        fitted = x,
        n = as.integer(n),
        debug = debug)

}#RBN.BACKEND

