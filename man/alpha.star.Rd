\name{alpha.star}
\alias{alpha.star}
\title{Estimate the optimal imaginary sample size for BDe(u)}
\description{

  Estimate the optimal imaginary sample size for the BDe score, given a network
  structure and a data set, assuming a uniform prior.

}
\usage{
  alpha.star(x, data, debug = FALSE)
}
\arguments{
  \item{x}{an object of class \code{bn}, a completely directed graph.}
  \item{data}{a data frame containing the variables in the model, which must
    all be discrete (factors or ordered factors) and must not contain missing
    values.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\note{

  The estimator is only defined for discrete Bayesian networks learned from
  complete data. The optimal imaginary sample size depends on the network
  structure, which in turn depends on the imaginary sample size if it is learned
  by maximising BDe. Hence the two can be estimated iteratively, as in the
  example below.

}
\value{

  \code{alpha.star()} returns a positive number, the estimated optimal imaginary
  sample size value. A warning is generated if it is smaller than 1.

}
\examples{
data(learning.test)
# start from a network structure that does not depend on the imaginary sample
# size...
dag = hc(learning.test, score = "bic")
# ... and alternate between estimating the imaginary sample size and learning
# the network structure.
for (i in 1:3) {

  iss = alpha.star(dag, learning.test)
  dag = hc(learning.test, score = "bde", iss = iss)

}#FOR
iss
}
\references{

  Steck H (2008). "Learning the Bayesian Network Structure: Dirichlet Prior
    versus Data." \emph{Proceedings of the 24th Conference on Uncertainty in
    Artificial Intelligence}, 511--518.

}
\seealso{\code{\link{score}}, \code{\link{network scores}},
  \code{\link{hc}}.}
\author{Marco Scutari}
\keyword{structure learning}
\keyword{network scores}
