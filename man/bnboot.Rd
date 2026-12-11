\name{bn.boot}
\alias{bn.boot}
\title{Nonparametric bootstrap of Bayesian networks}
\description{

  Apply a user-specified function to the Bayesian network structures learned
  from bootstrap samples of the original data.

}
\usage{
bn.boot(data, statistic, R = 200, m = nrow(data), algorithm,
  algorithm.args = list(), statistic.args = list(), cluster,
  shuffle = TRUE, debug = FALSE)
}
\arguments{
  \item{data}{a data frame containing the variables in the model. Missing
    values are allowed if the learning algorithm supports them.}
  \item{statistic}{a function or a character string (the name of a function)
    to be applied to each bootstrap replicate.}
  \item{R}{a positive integer, the number of bootstrap replicates.}
  \item{m}{a positive integer, the size of each bootstrap replicate.}
  \item{algorithm}{a character string, the learning algorithm to be applied
    to the bootstrap replicates. See \code{\link{structure learning}} and the
    documentation of each algorithm for details.}
  \item{algorithm.args}{a list of arguments to be passed to the learning
    algorithm.}
  \item{statistic.args}{a list of arguments to be passed to the function
    specified by \code{statistic}.}
  \item{cluster}{an optional cluster object from package \pkg{parallel}. If
    specified, debugging output is disabled.}
  \item{shuffle}{a boolean value. If \code{TRUE}, the columns in the data are
    permuted in each bootstrap sample to enforce the fact that the ordering of
    the variables in the data should be an invariant.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  The first argument of the \code{statistic} function is the \code{bn} object
  encoding the network structure learned from the bootstrap sample. The
  arguments specified in \code{statistic.args} are extracted from the list and
  passed to \code{statistic} as subsequent arguments.

}
\value{

  A list with \code{R} elements, the values returned by \code{statistic} for
  each bootstrap replicate.

}
\note{

  If \code{shuffle} is \code{TRUE}, the nodes in the \code{bn} object passed
  to \code{statistic} are in a different order in each bootstrap replicate.
  Hence, \code{statistic} should not rely on the ordering of the nodes.

}
\references{

  Friedman N, Goldszmidt M, Wyner A (1999). "Data Analysis with Bayesian
    Networks: A Bootstrap Approach." \emph{Proceedings of the 15th Conference on
    Uncertainty in Artificial Intelligence}, 196--205.

}
\examples{
data(learning.test)
bn.boot(data = learning.test, R = 2, m = 500, algorithm = "gs",
  statistic = arcs)
}
\author{Marco Scutari}
\seealso{\code{\link{boot.strength}}, \code{\link{bn.cv}}, \code{\link{rbn}}.}
\keyword{resampling}
