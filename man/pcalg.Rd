\name{pcalg integration}
\alias{pcalg integration}
\alias{as.bn.pcAlgo}
\title{Import networks from the pcalg package}
\description{

  Convert \code{pcAlgo} objects to \code{bn} objects.

}
\usage{
\method{as.bn}{pcAlgo}(x, ..., check.cycles = TRUE)
}
\arguments{
  \item{x}{an object of class \code{pcAlgo}, such as those returned by the
    \code{pc()} and \code{skeleton()} functions in \pkg{pcalg}.}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
  \item{check.cycles}{a boolean value. If \code{FALSE}, the returned network
    will not be checked for cycles.}
}
\details{

  The nodes and the arcs are taken from the graph stored in \code{x}, which
  requires the \pkg{graph} package; edges that are not directed are imported
  as undirected arcs. The information on how the graph was learned (the
  conditional independence test, its significance threshold) is not imported.

}
\value{

  An object of class \code{bn}.

}
\examples{
\dontrun{
library(pcalg)
data(gaussian.test)
suff.stat = list(C = cor(gaussian.test), n = nrow(gaussian.test))
pc.fit = pc(suff.stat, indepTest = gaussCItest, alpha = 0.05,
           labels = names(gaussian.test))
cpdag = as.bn(pc.fit)
all.equal(cpdag, pc.stable(gaussian.test))
}}
\seealso{\code{\link{graph integration}}, \code{\link{pc.stable}}.}
\author{Marco Scutari}
\keyword{utilities}
\keyword{interfaces to other packages}
