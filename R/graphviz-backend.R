
# unified backend for the graphviz calls.
graphviz.backend = function(nodes, arcs, highlight, groups, arc.weights,
    layout = "dot", shape = "rectangle", fontsize = 12, main, sub,
    render = TRUE) {

  # sanitize the layout (to be passed to layoutGraph).
  check.label(layout, choices = graphviz.layouts, argname = "graph layout")
  # sanitize node shapes.
  if (!is.string(shape))
    stop("node shape must be a character string.")
  if (shape %notin% graphviz.node.shapes)
    stop("valid node shapes are: ", sQuote(graphviz.node.shapes), ".")
  # sanitize arc weights.
  if (!missing(arc.weights)) {

    if (!is.numeric(arc.weights))
      stop("arc weights must be numeric values.")
    if (length(arc.weights) != nrow(arcs))
      stop("mismatch between the number of weights and the number of arcs.")

  }#THEN
  # sanitize the font size of the node labels).
  if (!is.positive(fontsize))
    stop("fontsize must be a positive number.")
  # sanitize the title and the subtitle.
  if (!missing(main) && !is.null(main) && !is.string(main))
    stop("'main' must be a character string.")
  if (!missing(sub) && !is.null(sub) && !is.string(sub))
    stop("'sub' must be a character string.")

  # sanitize the nodes/arcs to highlight and their graphical parameters.
  highlight = check.highlight(highlight, nodes = nodes)
  highlighting = !is.null(highlight)

  # arcs that are not in the graph cannot be highlighted.
  if (highlighting && ("arcs" %in% names(highlight))) {

    missing.arcs = !which.listed(highlight$arcs, arcs)

    if (any(missing.arcs)) {

      warning("arcs to highlight not present in the graph: ",
        arcs.to.string(highlight$arcs[missing.arcs, , drop = FALSE]), ".")

      highlight$arcs = highlight$arcs[!missing.arcs, , drop = FALSE]

      if (nrow(highlight$arcs) == 0)
        highlight$arcs = NULL

    }#THEN

  }#THEN

  # create the graphNEL object from the bn object.
  graph.obj = new("graphNEL", nodes = nodes, edgeL = arcs2alist(arcs, nodes),
                edgemode = 'directed')

  # set the title and the subtitle.
  if (!missing(main))
    graph::graphRenderInfo(graph.obj)[["main"]] = main
  if (!missing(sub))
    graph::graphRenderInfo(graph.obj)[["sub"]] = sub

  # set graph layout and global parameters.
  if (shape %in% c("ellipse", "rectangle")) {

    # nodes have elliptic/rectangular shapes whose width is determined by the
    # length of the respective labels.
    attrs = list(node = list(fixedsize = FALSE))
    node.attrs = list(shape = rep(shape, length(nodes)))
    names(node.attrs$shape) = nodes

  }#THEN
  else if (shape == "circle") {

    # nodes have circular shapes.
    attrs = node.attrs = list()

  }#THEN
  else {

    stop("unknown node shape '", shape, "'.")

  }#ELSE

  # create subgraphs from the node groups.
  if (!missing(groups) && !is.null(groups)) {

    # check the node groups.
    check.node.groups(groups, graph = nodes)

    subGList = lapply(groups, function(g) {
      list(graph = graph::subGraph(g, graph.obj), cluster = TRUE)
    })

  }#THEN
  else {

    subGList = NULL

  }#ELSE

  graph.plot = Rgraphviz::layoutGraph(graph.obj, subGList = subGList,
                 attrs = attrs, nodeAttrs = node.attrs, layoutType = layout)

  # change the font size of the node labels.
  graph::nodeRenderInfo(graph.plot)[["fontsize"]] = fontsize

  # default arcs to solid lines of width 1; otherwise, when we set it for some
  # arcs via weights or highlight the remaining arcs have it set to NA.
  graph::edgeRenderInfo(graph.plot)[["lty"]] = "solid"
  graph::edgeRenderInfo(graph.plot)[["lwd"]] = 1

  # kill the arrowheads of undirected arcs.
  u = names(which(graph::edgeRenderInfo(graph.plot)[['direction']] == "both"))

  graph::edgeRenderInfo(graph.plot)[["arrowhead"]][u] = "none"
  graph::edgeRenderInfo(graph.plot)[["arrowtail"]][u] = "none"

  # change arc line width according to arc weights.
  if (!missing(arc.weights) && (length(arc.weights) > 0)) {

    to.weight = apply(arcs, 1, paste, collapse = "~")

    for (i in 1:length(to.weight)) {

      # plot an arc as a dotted line if it has a negative weight
      # (i.e. its removal would improve the goodness of fit).
      if (arc.weights[i] > 0)
        graph::edgeRenderInfo(graph.plot)[["lwd"]][to.weight[i]] = arc.weights[i]
      else
        graph::edgeRenderInfo(graph.plot)[["lty"]][to.weight[i]] = "dashed"

    }#THEN

  }#THEN

  # apply the requested highlighting.
  if (highlighting) {

    if ("nodes" %in% names(highlight)) {

      graph::nodeRenderInfo(graph.plot)[["col"]][highlight$nodes] = highlight$col
      graph::nodeRenderInfo(graph.plot)[["fill"]][highlight$nodes] = highlight$fill
      graph::nodeRenderInfo(graph.plot)[["textCol"]][highlight$nodes] = highlight$textCol

    }#THEN

    if ("arcs" %in% names(highlight)) {

      to.highlight = apply(highlight$arcs, 1, paste, collapse = "~")

      graph::edgeRenderInfo(graph.plot)[["col"]][to.highlight] = highlight$col

      if ("lwd" %in% names(highlight))
        graph::edgeRenderInfo(graph.plot)[["lwd"]][to.highlight] = highlight$lwd

      # note that this overrides the changes made according to arc weights.
      if ("lty" %in% names(highlight))
        graph::edgeRenderInfo(graph.plot)[["lty"]][to.highlight] = highlight$lty

    }#THEN

  }#THEN

  if (render) {

    draw.edges = NULL

    if (nrow(arcs) == 0) {

      # use a NOP function to render arcs, the default renderEdges() raises an
      # error if the graph is empty.
      draw.edges = function(x) { }

    }#THEN
    else if (highlighting && ("arcs" %in% names(highlight))) {

      # draw the highlighted arcs last, so that they are on top of the others.
      draw.edges = function(x) {

        all.arcs = graph::edgeNames(x,
                     recipEdges = graph::graphRenderInfo(x)[["recipEdges"]])
        splines = graph::edgeRenderInfo(x)[["splines"]]
        col = graph::edgeRenderInfo(x)[["col"]]
        lwd = graph::edgeRenderInfo(x)[["lwd"]]
        lty = graph::edgeRenderInfo(x)[["lty"]]
        arrowhead = graph::edgeRenderInfo(x)[["arrowhead"]]
        arrowtail = graph::edgeRenderInfo(x)[["arrowtail"]]

        # arrow length, scaled on the node sizes as in Rgraphviz.
        lw = graph::nodeRenderInfo(x)[["lWidth"]]
        rw = graph::nodeRenderInfo(x)[["rWidth"]]
        height = graph::nodeRenderInfo(x)[["height"]]
        min.dim = min(max(rw + lw), max(height))
        arrow.length =
          par("pin")[1] / diff(par("usr")[1:2]) * min.dim / (1.5 * pi)

        # first the arcs that are not highlighted, then the highlighted ones
        # (undirected arcs appear only once in the arc names).
        on.top = intersect(to.highlight, all.arcs)

        for (arc in c(setdiff(all.arcs, on.top), on.top)) {

          # line types may be given as numbers stored in character strings.
          arc.lty = lty[[arc]]
          if (!is.na(suppressWarnings(as.numeric(arc.lty))))
            arc.lty = as.numeric(arc.lty)

          segments = splines[[arc]]

          for (s in segments) {

            xy = Rgraphviz::bezierPoints(s)
            lines(xy[, 1], xy[, 2], col = col[[arc]], lwd = lwd[[arc]],
              lty = arc.lty)

          }#FOR

          # any arrowhead other than "none" is drawn as an open arrow.
          if (arrowhead[[arc]] != "none") {

            xy = Rgraphviz::bezierPoints(segments[[length(segments)]])
            xy = xy[nrow(xy) - 1:0, , drop = FALSE]
            arrows(xy[1, 1], xy[1, 2], xy[2, 1], xy[2, 2],
              length = arrow.length, col = col[[arc]], lwd = lwd[[arc]],
              lty = arc.lty)

          }#THEN

          if (arrowtail[[arc]] != "none") {

            xy = Rgraphviz::bezierPoints(segments[[1]])[1:2, , drop = FALSE]
            arrows(xy[2, 1], xy[2, 2], xy[1, 1], xy[1, 2],
              length = arrow.length, col = col[[arc]], lwd = lwd[[arc]],
              lty = arc.lty)

          }#THEN

        }#FOR

      }#DRAW.EDGES

    }#THEN

    # do the actual plotting.
    if (!is.null(draw.edges))
      Rgraphviz::renderGraph(graph.plot, drawEdges = draw.edges)
    else
      Rgraphviz::renderGraph(graph.plot)

  }#THEN

  # return (invisibly) the graph object, to allow further customizations.
  invisible(graph.plot)

}#GRAPHVIZ.BACKEND

