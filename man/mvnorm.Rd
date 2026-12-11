\name{multivariate normal distribution}
\alias{mvnorm2gbn}
\alias{gbn2mvnorm}
\title{Gaussian Bayesian networks and multivariate normals}
\description{

  Convert a Gaussian Bayesian network into the multivariate normal distribution
  that is its global distribution, and vice versa.

}
\usage{
gbn2mvnorm(fitted)
mvnorm2gbn(dag, mu, sigma)
}
\arguments{
  \item{fitted}{an object of class \code{bn.fit} containing a Gaussian Bayesian
    network.}
  \item{dag}{an object of class \code{bn}, the structure of the network that
    will be returned.}
  \item{mu}{a numeric vector, the expectation of the multivariate normal. If
    none is specified, it is assumed to be zero with a warning.}
  \item{sigma}{a square numeric matrix, the covariance matrix of the
    multivariate normal.}
}
\details{

  \code{mvnorm2gbn()} computes the local distribution of each node as its
  regression on its parents in \code{dag}. If \code{sigma} is the covariance
  matrix of a Gaussian Bayesian network with that structure, as in the case
  of the matrix returned by \code{gbn2mvnorm()}, the network is recovered
  exactly; otherwise the result is the closest network with that structure.

  If \code{mu} and \code{sigma} have names, they are matched to the nodes by
  name; otherwise they are assumed to be in the same order as the nodes of
  \code{dag}.

}
\value{

  \code{gbn2mvnorm()} returns a list with elements \code{"mu"} (the vector of
  expectations) and \code{"sigma"} (the covariance matrix).

  \code{mvnorm2gbn()} returns an object of class \code{bn.fit}.

}
\references{

  Pourahmadi M (2011). "Covariance Estimation: The GLM and Regularization
    Perspectives." \emph{Statistical Science}, \strong{26}(3):369--387.

}
\examples{
data(gaussian.test)
dag = model2network("[A][B][E][G][C|A:B][D|B][F|A:D:E:G]")
bn = bn.fit(dag, gaussian.test)
mvn = gbn2mvnorm(bn)
bn2 = mvnorm2gbn(dag, mu = mvn$mu, sigma = mvn$sigma)
all.equal(bn, bn2)
}
\author{Marco Scutari}
\seealso{\code{\link{bn.fit}}, \code{\link{custom.fit}},
  \code{\link{lm integration}}.}
\keyword{parameter learning}
