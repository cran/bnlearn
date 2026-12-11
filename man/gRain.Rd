\name{gRain integration}
\alias{gRain integration}
\alias{as.bn.fit}
\alias{as.bn.fit.grain}
\alias{as.bn.grain}
\alias{as.grain}
\alias{as.grain.bn.fit}
\title{Import and export networks from the gRain package}
\description{

  Convert \code{bn.fit} objects to \code{grain} objects and vice versa.

}
\usage{
\method{as.bn.fit}{grain}(x, including.evidence = FALSE, ...)
\method{as.grain}{bn.fit}(x)
\method{as.bn}{grain}(x, ...)
}
\arguments{
  \item{x}{an object of class \code{grain} (for \code{as.bn.fit()} and
    \code{as.bn()}) or \code{bn.fit} (for \cr \code{as.grain()}).}
  \item{including.evidence}{a boolean value. If \code{FALSE}, the \code{grain}
    object is converted without considering any evidence that has been set into
    it. If \code{TRUE}, the conditional probability tables in the \code{bn.fit}
    object are those obtained after propagating the evidence; nodes with hard
    evidence have a zero-one probability distribution. See below for details.}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
}
\details{

  \code{as.grain()} only supports discrete networks. Converting a network to a
  \code{grain} object and back with \code{as.bn.fit()} returns the original
  network.

  If \code{including.evidence} is \code{TRUE}, \code{as.bn.fit()} keeps the
  structure of the network and replaces the distribution of each node with its
  distribution conditional on the evidence. The resulting network reproduces
  the distributions of the individual nodes given the evidence. It reproduces
  their joint distribution only if the evidence does not make the ancestors of
  the evidence nodes dependent on each other, as is the case for evidence on
  root nodes: such dependencies cannot be represented without adding arcs.

}
\note{

  Conditional probability tables in \code{grain} objects must be completely
  specified; on the other hand, \code{bn.fit} allows \code{NA} values for
  unobserved parents' configurations. Such \code{bn.fit} objects will be
  converted to \code{grain} objects by replacing the missing conditional
  probability distributions with uniform distributions, with a warning.

  See \code{\link{bn.fit}} for how to avoid them.

  Ordinal nodes will be treated as categorical by \code{as.grain()}, with a
  warning.

}
\value{

  An object of class \code{grain} (for \code{as.grain()}), \code{bn.fit} (for
  \code{as.bn.fit()}) or \code{bn} (for \code{as.bn()}).

}
\examples{
\dontrun{
library(gRain)
fitted = bn.fit(hc(learning.test), learning.test)
junction = as.grain(fitted)
all.equal(fitted, as.bn.fit(junction))

# carry over the evidence set in the junction tree.
junction = setEvidence(junction, nodes = "A", states = "a")
as.bn.fit(junction, including.evidence = TRUE)$A
}}
\seealso{\code{\link{graph integration}}, \code{\link{igraph integration}}.}
\author{Marco Scutari}
\keyword{utilities}
\keyword{interfaces to other packages}
