
# reconstruct the equivalence class of a network.
cpdag.backend = function(x, moral = FALSE, fix = FALSE, wlbl = TRUE,
    debug = FALSE) {

  nodes = names(x$nodes)

  # reset wlbl if x contains no whitelist and no blacklist.
  if ((is.null(x$learning$whitelist)) && (is.null(x$learning$blacklist)))
    wlbl = FALSE

  amat = .Call(call_cpdag,
               arcs = x$arcs,
               nodes = nodes,
               moral = moral,
               fix = fix,
               wlbl = wlbl,
               whitelist = x$learning$whitelist,
               blacklist = x$learning$blacklist,
               illegal = x$learning$illegal,
               debug = debug)

  # update the arcs of the network.
  x$arcs = amat2arcs(amat, nodes)
  # update the network structure.
  x$nodes = cache.structure(nodes, arcs = x$arcs)

  return(x)

}#CPDAG.BACKEND

# backend to get a DAG out of a CPDAG.
cpdag.extension = function(x, debug = FALSE) {

  nodes = names(x$nodes)

  # update the arcs of the network with a consistent extension.
  x$arcs = .Call(call_pdag_extension,
                 arcs = x$arcs,
                 nodes = nodes,
                 debug = debug)
  # update the network structure.
  x$nodes = cache.structure(nodes, arcs = x$arcs)

  return(x)

}#CPDAG.EXTENSION

# produce all possible extensions of a CPDAG.
cextend.all.backend = function(x, debug = FALSE) {

  # if all arcs are directed, there is nothing to extend.
  nodes = names(x$nodes)
  undirected = which.undirected(x$arcs, nodes)

  if (!any(undirected))
    return(x)

  # drop all directed arcs.
  ug = empty.graph.backend(nodes)
  ug$arcs = x$arcs[undirected, , drop = FALSE]
  ug$nodes = cache.structure(nodes, arcs = ug$arcs)

  # drop all isolated nodes, which are irrelevant to the algorithm.
  isolated = (sapply(names(ug$nodes), .degree, x = ug) == 0)
  ug = subgraph.backend(ug, names(which(!isolated)))

  # reset the recursion depth limit to allow the expansion.
  recursion.depth.limit = options("expressions")
  if (recursion.depth.limit < length(ug$nodes)) {

    # the largest valid value is 500000.
    options("expressions" = min(length(ug$nodes) + 50, 500000))
    on.exit(options("expressions" = recursion.depth.limit))

  }#THEN

  # produce all possible combinations of directions of the undirected arcs.
  extensions = uccg.all.extensions(ug, debug = debug)

  # put back the directed arcs.
  extensions = lapply(extensions, function(ext) {

    dag = empty.graph.backend(nodes)
    dag$arcs = rbind(ext, x$arcs[!undirected, , drop = FALSE])
    dag$nodes = cache.structure(nodes, arcs = dag$arcs)

    return(dag)

  })

  return(extensions)

}#CEXTEND.ALL.BACKEND

# produce all consistent extensions of a PDAG or MPDAG.
cextend.all.pdag.backend = function(x, debug = FALSE) {

  nodes = names(x$nodes)

  # reject non-extendable inputs immediately (C6).
  if (!is.completely.directed(cpdag.extension(x))) {

    if (debug)
      cat("* 'x' has no consistent extension.\n")

    stop("'x' is not an extendable PDAG: it has no consistent extension.")

  }#THEN

  # the whitelist and blacklist are already encoded in the directed arcs, so
  # just close the PDAG under Meek's rules keeping them all fixed (C2).
  mpdag = cpdag.backend(x, fix = TRUE, wlbl = FALSE)
  amat = arcs2amat(mpdag$arcs, nodes)

  if (debug) {

    cat("* maximally-oriented PDAG (MPDAG):\n")
    print(amat2arcs(amat, nodes))

  }#THEN

  # split the maximal PDAG into buckets and classify the directed arcs (C3).
  buckets = pdag.buckets(amat, nodes, debug = debug)

  # enumerate the AMOs of the buckets with the S+ restriction (C4).
  amos = pdag.buckets.amos(buckets, nodes, debug = debug)

  if (debug)
    cat("* enumerated", length(amos), "bucket AMO(s).\n")

  # re-attach the between-bucket directed arcs (C5).
  extensions = lapply(amos, function(amo) {

    dag = empty.graph.backend(nodes)
    dag$arcs = rbind(amo, buckets$between.arcs)
    dag$nodes = cache.structure(nodes, arcs = dag$arcs)

    return(dag)

  })

  if (debug)
    cat("* produced", length(extensions), "consistent extension(s).\n")

  if (length(extensions) == 1)
    return(extensions[[1]])
  else
    return(extensions)

}#CEXTEND.ALL.PDAG.BACKEND

# split a maximally-oriented PDAG into its buckets, the connected components of
# the undirected subgraph.
pdag.buckets = function(amat, nodes, debug = FALSE) {

  n = length(nodes)

  # undirected adjacency: an edge is present iff both directions are set.
  und = (amat == 1L) & (t(amat) == 1L)

  # label the connected components of the undirected subgraph by breadth-first
  # search, so that every node (isolated ones included) gets a bucket id.
  comp = integer(n)
  k = 0L
  for (s in seq_len(n)) {

    if (comp[s] != 0L)
      next

    k = k + 1L
    comp[s] = k
    queue = s

    while (length(queue) > 0) {

      v = queue[1]
      queue = queue[-1]
      reached = which(und[v, ] & (comp == 0L))
      comp[reached] = k
      queue = c(queue, reached)

    }#WHILE

  }#FOR

  names(comp) = nodes

  # the node set of each bucket.
  bucket.nodes = lapply(seq_len(k), function(i) nodes[comp == i])

  # classify the directed arcs by whether their endpoints share a bucket.
  dir.idx = which((amat == 1L) & (t(amat) == 0L), arr.ind = TRUE)
  same = comp[dir.idx[, 1]] == comp[dir.idx[, 2]]
  to.arcs = function(idx)
    matrix(c(nodes[idx[, 1]], nodes[idx[, 2]]), ncol = 2,
      dimnames = list(NULL, c("from", "to")))
  within.arcs = to.arcs(dir.idx[same, , drop = FALSE])
  between.arcs = to.arcs(dir.idx[!same, , drop = FALSE])

  # the undirected edges, each listed once (from < to).
  und.idx = which(und & upper.tri(und), arr.ind = TRUE)
  undirected.arcs = to.arcs(und.idx)

  if (debug) {

    cat("* found", k, "bucket(s):\n")
    for (i in seq_len(k))
      cat("  >", bucket.nodes[[i]], "\n")
    cat("* within-bucket directed arcs:", nrow(within.arcs), "\n")
    cat("* between-bucket directed arcs:", nrow(between.arcs), "\n")

  }#THEN

  return(list(components = comp, bucket.nodes = bucket.nodes,
    within.arcs = within.arcs, between.arcs = between.arcs,
    undirected.arcs = undirected.arcs))

}#PDAG.BUCKETS

# enumerate the AMOs of the buckets of an MPDAG with the S+ restriction to
# return a list of arc sets (the directed within-bucket edges).
pdag.buckets.amos = function(buckets, nodes, debug = FALSE) {

  empty.arcs = matrix(character(0), ncol = 2,
                 dimnames = list(NULL, c("from", "to")))

  # the skeleton of the buckets.
  edges = rbind(buckets$undirected.arcs, buckets$within.arcs)

  # isolated nodes and singleton buckets contribute a single empty AMO each.
  active = intersect(nodes, unique(as.vector(edges)))
  if (length(active) == 0)
    return(list(empty.arcs))

  # neighbours in the skeleton and within-bucket parents of each active node.
  nbr = sapply(active, function(v) character(0), simplify = FALSE)
  for (r in seq_len(nrow(edges))) {

    nbr[[edges[r, 1]]] = c(nbr[[edges[r, 1]]], edges[r, 2])
    nbr[[edges[r, 2]]] = c(nbr[[edges[r, 2]]], edges[r, 1])

  }#FOR
  nbr = lapply(nbr, unique)

  parents = sapply(active, function(v) character(0), simplify = FALSE)
  for (r in seq_len(nrow(buckets$within.arcs)))
    parents[[buckets$within.arcs[r, 2]]] =
      c(parents[[buckets$within.arcs[r, 2]]], buckets$within.arcs[r, 1])

  # orient every skeleton edge by the position of its endpoints in the ordering.
  orient.by = function(ordering) {

    pos = structure(seq_along(ordering), names = ordering)
    oriented = edges
    swap = pos[edges[, 1]] > pos[edges[, 2]]
    oriented[swap, ] = edges[swap, c(2, 1)]
    dimnames(oriented) = list(NULL, c("from", "to"))

    return(oriented)

  }#ORIENT.BY

  # nodes reachable from 'start' using only skeleton edges among 'allowed'.
  reachable = function(start, allowed) {

    seen = start
    queue = start

    while (length(queue) > 0) {

      v = queue[1]
      queue = queue[-1]
      fresh = setdiff(intersect(nbr[[v]], allowed), seen)
      seen = c(seen, fresh)
      queue = c(queue, fresh)

    }#WHILE

    return(setdiff(seen, start))

  }#REACHABLE

  # track the recursion state and the results.
  n = length(active)
  state = new.env()
  state$A = vector(n + 1, mode = "list")
  state$A[[1]] = active
  state$tau = character(0)
  state$results = vector(0, mode = "list")

  # locate the label set that currently contains node w.
  index.of = function(w)
    which(vapply(state$A, function(s) w %in% s, logical(1)))

  recurse = function() {

    # a complete ordering: orient the within-bucket edges and store the AMO.
    if (length(state$tau) == n) {

      state$results = c(state$results, list(orient.by(state$tau)))
      return(invisible(NULL))

    }#THEN

    # the highest-label set, restricted to the nodes with no unvisited parent.
    i = max(which(lengths(state$A) > 0))
    Splus = state$A[[i]][vapply(state$A[[i]],
              function(v) all(parents[[v]] %in% state$tau), logical(1))]

    if (length(Splus) == 0)
      stop("no S+ node is available: 'x' is not an extendable MPDAG.")

    v = Splus[1]
    x = v
    R = character(0)

    repeat {

      # add x to the ordering and raise the label of its unvisited neighbours.
      state$A[[i]] = setdiff(state$A[[i]], x)
      state$tau = c(state$tau, x)

      if (debug)
        cat("  @ considering ordering:", state$tau, "\n")

      for (w in setdiff(nbr[[x]], state$tau)) {

        j = index.of(w)
        state$A[[j]] = setdiff(state$A[[j]], w)
        state$A[[j + 1]] = c(state$A[[j + 1]], w)

      }#FOR

      recurse()

      # undo: lower the labels back and remove x from the ordering.
      for (w in setdiff(nbr[[x]], state$tau)) {

        j = index.of(w)
        state$A[[j]] = setdiff(state$A[[j]], w)
        state$A[[j - 1]] = c(state$A[[j - 1]], w)

      }#FOR

      state$A[[i]] = c(state$A[[i]], x)
      state$tau = setdiff(state$tau, x)

      # explore the other first-node choices reachable from v within S+ only
      # (choices outside S+ or unreachable from v would duplicate AMOs).
      if (x == v)
        R = reachable(v, Splus)

      if (length(R) == 0)
        break

      x = R[length(R)]
      R = R[-length(R)]

    }#REPEAT

  }#RECURSE

  recurse()

  return(state$results)

}#PDAG.BUCKETS.AMOS

# enumerate all possible extensions of an undirected, connected chordal graph.
uccg.all.extensions = function (ug, state, generate = TRUE, debug = FALSE) {

  n = nnodes(ug)

  # initialize the global state at the top of the recursion.
  if (missing(state)) {

    state = new.env()
    state$A = vector(n, mode = "list")
    state$A[[1]] = nodes(ug)

    state$tau = character(0)

    state$count = 0
    state$AMOs = vector(0, mode = "list")

  }#THEN

  # tau contains a complete ordering, produce the directed extension.
  if (length(state$tau) == n) {

    state$count = state$count + 1

    if (debug)
      cat("  @ found consistent extension #", state$count, "!\n")

    if (generate) {

      state$AMOs =
        c(state$AMOs, list(pdag2dag.backend(ug$arcs, ordering = state$tau)))

    }#THEN

    return(NULL)

  }#THEN

  # actual recursive exploration.
  i = max(which(sapply(state$A, length) > 0))
  v = state$A[[i]][1]
  x = v

  repeat {

    # add node x to the node ordering, and remove it from the candidates.
    state$A[[i]] = setdiff(state$A[[i]], x)
    state$tau = c(state$tau, x)

    if (debug)
      cat("* considering ordering:", state$tau, "\n")

    for (w in setdiff(ug$nodes[[x]]$nbr, state$tau)) {

      j = which(sapply(state$A, `%in%`, x = w))
      state$A[[j]] = setdiff(state$A[[j]], w)
      state$A[[j + 1]] = c(state$A[[j + 1]], w)

    }#FOR

    # recurse.
    uccg.all.extensions(ug, state, generate = generate, debug = debug)

    # remove node x from the node ordering.
    for (w in setdiff(ug$nodes[[x]]$nbr, state$tau)) {

      j = which(sapply(state$A, `%in%`, x = w))
      state$A[[j]] = setdiff(state$A[[j]], w)
      state$A[[j - 1]] = c(state$A[[j - 1]], w)

    }#FOR

    state$A[[i]] = c(state$A[[i]], x)
    state$tau = setdiff(state$tau, x)

    # update the node search space.
    if (x == v) {

      subg = subgraph.backend(ug, state$A[[i]])
      R = sapply(setdiff(names(subg$nodes), v), path.exists, x = subg, from = v)

      if (length(R) == 0)
        R = character(0)
      else
        R = names(which(R))

    }#THEN

    if (length(R) == 0)
      break
    else {

      x = R[length(R)]
      R = R[-length(R)]

    }#ELSE

  }#REPEAT

  if (generate)
    return(state$AMOs)
  else
    return(state$count)

}#UCCG.ALL.EXTENSIONS
