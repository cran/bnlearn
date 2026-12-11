\name{lm integration}
\alias{lm integration}
\alias{as.lm}
\alias{as.lm.bn}
\alias{as.lm.bn.fit}
\alias{as.lm.bn.fit.gnode}
\title{Produce lm objects from Bayesian networks}
\description{

  Take a \code{bn} object or \code{bn.fit} object encoding a Gaussian network
  and fit all the local distributions using \code{lm()}. This allows using
  all the functions provided by R for \code{lm} objects (\code{summary()},
  \code{anova()}, etc.) to investigate the network.

}
\usage{
as.lm(x, ...)
\method{as.lm}{bn}(x, data, ...)
\method{as.lm}{bn.fit}(x, data, ...)
\method{as.lm}{bn.fit.gnode}(x, data, ...)
}
\arguments{
  \item{x}{an object of class \code{bn}, \code{bn.fit} or \code{bn.fit.gnode}.}
  \item{data}{a data frame containing the variables in the model, which must
    be continuous if \code{x} is an object of class \code{bn} or
    \code{bn.fit}. Missing values are allowed.}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
}
\details{

  Each model is the regression of a node on its parents, fitted on
  \code{data}. If \code{x} is a \code{bn.fit} or \code{bn.fit.gnode} object,
  only its structure is used: the parameters it contains are disregarded, and
  \code{data} does not need to be the data it was fitted from.

  Observations with missing values in a node or in its parents are dropped
  by \code{lm()} when fitting the model for that node.

}
\value{

  If \code{x} is an object of class \code{bn} or \code{bn.fit}, \code{as.lm()}
  returns a list of \code{lm} objects, one for each node in \code{x}. If
  \code{x} is an object of class \code{bn.fit.gnode}, \code{as.lm()} returns
  a single \code{lm} object.

}
\examples{
data(gaussian.test)
dag = hc(gaussian.test)
fitted = bn.fit(dag, gaussian.test)
as.lm(dag, gaussian.test)
as.lm(fitted, gaussian.test)
as.lm(fitted$F, gaussian.test)
}
\seealso{\code{\link{bn.fit}}, \code{\link{gbn2mvnorm}},
  \code{\link{graph integration}}.}
\author{Marco Scutari}
\keyword{interfaces to other packages}
