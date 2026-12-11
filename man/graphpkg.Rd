\name{graph integration}
\alias{graph integration}
\alias{as.bn.graphNEL}
\alias{as.bn.graphAM}
\alias{as.graphNEL}
\alias{as.graphAM}
\alias{as.graphNEL.bn}
\alias{as.graphNEL.bn.fit}
\alias{as.graphAM.bn}
\alias{as.graphAM.bn.fit}
\title{Import and export networks from the graph package}
\description{

  Convert \code{bn} and \code{bn.fit} objects to \code{graphNEL} and
  \code{graphAM} objects and vice versa.

}
\usage{
\method{as.bn}{graphNEL}(x, ..., check.cycles = TRUE)
\method{as.bn}{graphAM}(x, ..., check.cycles = TRUE)
\method{as.graphNEL}{bn}(x)
\method{as.graphNEL}{bn.fit}(x)
\method{as.graphAM}{bn}(x)
\method{as.graphAM}{bn.fit}(x)
}
\arguments{
  \item{x}{an object of class \code{graphNEL} or \code{graphAM} (for
    \code{as.bn()}), or an object of class \code{bn} or \code{bn.fit} (for
    \code{as.graphNEL()} and \code{as.graphAM()}).}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
  \item{check.cycles}{a boolean value. If \code{FALSE}, the returned network
    will not be checked for cycles.}
}
\details{

  \code{as.graphNEL()} and \code{as.graphAM()} only export the structure of
  the network: the parameters of \code{bn.fit} objects are not carried over.
  Undirected arcs are exported as two edges with opposite directions. Hence
  converting a network to either class and back with \code{as.bn()} returns
  the original network structure.

  \code{as.bn()} imports undirected graphs as networks with undirected arcs,
  and disregards edge weights and other attributes. Graphs in which a node is
  linked to itself cannot be imported.

}
\value{

  \code{as.bn()} returns an object of class \code{bn}; \code{as.graphNEL()}
  and \code{as.graphAM()} return an object of class \code{graphNEL} and
  \code{graphAM}, respectively.

}
\examples{
\dontrun{
library(graph)
fitted = bn.fit(hc(learning.test), learning.test)
dag = bn.net(fitted)

exported = as.graphNEL(fitted)
all.equal(as.bn(exported), dag)
exported = as.graphAM(dag)
all.equal(as.bn(exported), dag)
}}
\seealso{\code{\link{igraph integration}}, \code{\link{gRain integration}},
  \code{\link{pcalg integration}}, \code{\link{lm integration}}.}
\author{Marco Scutari}
\keyword{utilities}
\keyword{interfaces to other packages}
