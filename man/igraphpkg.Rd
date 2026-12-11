\name{igraph integration}
\alias{igraph integration}
\alias{as.bn.igraph}
\alias{as.igraph}
\alias{as.igraph.bn}
\alias{as.igraph.bn.fit}
\title{Import and export networks from the igraph package}
\description{

  Convert \code{bn} and \code{bn.fit} objects to \code{igraph} objects and vice
  versa.

}
\usage{
\method{as.bn}{igraph}(x, ..., check.cycles = TRUE)
\method{as.igraph}{bn}(x, ...)
\method{as.igraph}{bn.fit}(x, ...)
}
\arguments{
  \item{x}{an object of class \code{bn} or \code{bn.fit} (for
    \code{as.igraph()}) or an object of class \code{igraph} with named vertices
    (for \code{as.bn()}).}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
  \item{check.cycles}{a boolean value. If \code{FALSE}, the returned network
    will not be checked for cycles.}
}
\details{

  \code{as.igraph()} returns a directed graph in which each undirected arc is
  represented by two edges with opposite directions. The parameters of
  \code{bn.fit} objects are not exported.

  \code{as.bn()} takes the node labels from the \code{name} attribute of the
  vertices and disregards all other vertex and edge attributes. The edges of
  an undirected \code{igraph} object, and pairs of edges with opposite
  directions, are imported as undirected arcs. Edges linking a vertex to
  itself are not allowed, and repeated edges are imported as a single arc
  with a warning.

}
\value{

  \code{as.igraph()} returns an object of class \code{igraph}; \code{as.bn()}
  returns an object of class \code{bn}.

}
\examples{
\dontrun{
data(learning.test)
fitted = bn.fit(hc(learning.test), learning.test)
graph = as.igraph(fitted)
plot(graph, edge.arrow.mode = 2L * !igraph::which_mutual(graph))
dag = as.bn(graph)}}
\seealso{\code{\link{graph integration}}.}
\author{Marco Scutari}
\keyword{utilities}
\keyword{interfaces to other packages}
