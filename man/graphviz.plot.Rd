\name{graphviz.plot}
\alias{graphviz.plot}
\title{Advanced Bayesian network plots}
\description{

  Plot the graph associated with a Bayesian network using the \pkg{Rgraphviz}
  package.

}
\usage{
graphviz.plot(x, highlight, groups, layout = "dot",
  shape = "rectangle", fontsize = 12, main, sub,
  render = TRUE)
}
\arguments{
  \item{x}{an object of class \code{bn}, \code{bn.fit} or \code{scm}.}
  \item{highlight}{a list. See below.}
  \item{groups}{a list of character vectors, each containing the labels of a
    group of nodes that should be plotted close to each other. Each node can
    appear in one group only.}
  \item{layout}{a character string, the layout argument that will be passed to
    \pkg{Rgraphviz}. Possible values are \code{"dot"}, \code{"neato"},
    \code{"twopi"}, \code{"circo"} and \code{"fdp"}. See the
    \pkg{Rgraphviz} documentation for details.}
  \item{shape}{a character string, the shape of the nodes. Can be
    \code{"circle"}, \code{"ellipse"} or \code{"rectangle"}.}
  \item{fontsize}{a positive number, the font size for the node labels.}
  \item{main}{a character string, the main title of the graph. It is plotted at
    the top of the graph.}
  \item{sub}{a character string, a subtitle which is plotted at the bottom of
    the graph.}
  \item{render}{a boolean value. If \code{TRUE}, \code{graphviz.plot()} actually
    draws the figure in addition to returning the corresponding \code{graph}
    object. If \code{FALSE}, no figure is produced.}
}
\details{

  The \code{highlight} argument is a list with at least one of the following
  elements:

  \itemize{

    \item \code{nodes}: a character vector, the labels of the nodes to be
      highlighted.
    \item \code{arcs}: the arcs to be highlighted (a matrix or a data frame
      with two columns, optionally labelled \code{from} and \code{to}). Arcs
      that are not present in the graph are ignored with a warning.

  }

  and optionally one or more of the following graphical parameters:

  \itemize{

    \item \code{col}: an integer or character string (the highlight colour for
      the arcs and the node frames). The default value is \code{red}.
    \item \code{textCol}: an integer or character string (the highlight colour
      for the labels of the nodes). The default value is \code{black}.
    \item \code{fill}: an integer or character string (the colour used as a
      background colour for the nodes). The default value is \code{transparent}.
    \item \code{lwd}: a positive number (the line width of highlighted arcs).
      It overrides the line width settings in \code{strength.plot()}. The
      default value is to use the global settings of \pkg{Rgraphviz}.
    \item \code{lty}: the line type of highlighted arcs. Possible values are
      0, 1, 2, 3, 4, 5, 6, "blank", "solid", "dashed", "dotted", "dotdash",
      "longdash" and "twodash". The default value is to use the global
      settings of \pkg{Rgraphviz}.

  }

  Note that all these parameters take a single value, which is then applied to
  all highlighted nodes and arcs.

  Undirected arcs are plotted without arrowheads.

}
\value{

  \code{graphviz.plot()} invisibly returns the \code{graphNEL} object produced
  from the network passed as the \code{x} argument. It can be further modified
  using the \pkg{graph} and \pkg{Rgraphviz} packages.

}
\examples{
\dontrun{
dag = model2network("[A][C][F][B|A][D|A:C][E|B:F]")

graphviz.plot(dag)
# highlight a node, its parents and the arcs between them.
graphviz.plot(dag, shape = "ellipse",
  highlight = list(nodes = c("A", "C", "D"),
                arcs = incoming.arcs(dag, "D"), col = "tomato", lwd = 3))
# keep related nodes close to each other.
graphviz.plot(dag, groups = list(c("A", "B"), c("C", "D")),
  main = "learning.test", sub = "the true network structure")
}}
\seealso{\code{\link{plot.bn}}, \code{\link{graphviz.chart}},
  \code{\link{strength.plot}}, \code{\link{graphviz.compare}}.}
\author{Marco Scutari}
\keyword{interfaces to other packages}
\keyword{plots}
