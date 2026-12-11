\name{structural.em}
\alias{em-based algorithms}
\alias{structural.em}
\title{Structure learning from missing data}
\description{

  Learn the structure of a Bayesian network from a data set containing missing
  values using Structural EM.

}
\usage{
structural.em(x, maximize = "hc", maximize.args = list(), fit,
    fit.args = list(), impute, impute.args = list(), return.all = FALSE,
    start, max.iter = 5, debug = FALSE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model, with missing
    values.}
  \item{maximize}{a character string, the score-based algorithm to be used in
    the \dQuote{maximisation} step. Possible values are \code{"hc"} and
    \code{"tabu"}. See \code{\link{structure learning}} for details.}
  \item{maximize.args}{a list of arguments to be passed to the algorithm
    specified by \code{maximize}, such as \code{restart} for hill-climbing or
    \code{tabu} for tabu search. The data, the starting network and
    \code{debug} cannot be set through it.}
  \item{fit}{a character string, the label of the parameter estimator to be used
    in the \dQuote{maximisation} step. The default is the maximum likelihood
    estimator for the type of data in \code{x}. See \code{\link{bn.fit}} for
    details.}
  \item{fit.args}{a list of arguments to be passed to the parameter
    estimator specified by \code{fit}.}
  \item{impute}{a character string, the imputation method to be used in the
    \dQuote{expectation} step. The default value is \code{"bayes-lw"}. See
    \code{\link{impute}} for details.}
  \item{impute.args}{a list of arguments to be passed to the imputation method
    specified by \code{impute}.}
  \item{return.all}{a boolean value. See below for details.}
  \item{start}{an object of class \code{bn} or \code{bn.fit}, the network used
    to perform the first imputation and as a starting point for the score-based
    algorithm specified by \code{maximize}. A \code{bn} object must be
    completely directed, and its parameters are learned with \code{fit}. If none
    is specified, an empty network is used.}
  \item{max.iter}{a positive integer, the maximum number of iterations. The
    algorithm stops earlier if the parameters learned in two consecutive
    iterations are the same.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\note{

  If at least one of the variables in the data \code{x} does not contain any
  observed value, the \code{start} network must be specified, and it must be a
  \code{bn.fit} object. Otherwise, \code{structural.em()} is unable to complete
  the first \emph{maximisation} step because it cannot fit the corresponding
  local distribution(s).

  Note that the default imputation method, \code{"bayes-lw"}, is based on a
  stochastic simulation: each call to \code{structural.em()} may produce a
  different model.

  \code{impute = "exact"} is only available for discrete and Gaussian
  networks.

}
\value{

  If \code{return.all} is \code{FALSE}, \code{structural.em()} returns an object
  of class \code{bn}. See \code{\link{bn-class}} for details.

  If \code{return.all} is \code{TRUE}, \code{structural.em()} returns a list
  with three elements named \code{dag} (an object of class \code{bn}),
  \code{imputed} (a data frame containing the imputed data from the last
  iteration) and \code{fitted} (an object of class \code{bn.fit}, again from
  the last iteration; see \code{\link{bn.fit-class}} for details).

  In both cases the return value is invisible.

}
\references{

  Friedman N (1997). "Learning Belief Networks in the Presence of Missing Values
    and Hidden Variables." \emph{Proceedings of the 14th International
    Conference on Machine Learning}, 125--133.

}
\examples{
data(learning.test)

# learn with incomplete data.
incomplete.data = learning.test
incomplete.data[1:100, 1] = NA
incomplete.data[101:200, 2] = NA
incomplete.data[1:200, 5] = NA
structural.em(incomplete.data)

\dontrun{
# learn with a latent variable.
incomplete.data = learning.test
incomplete.data[seq(nrow(incomplete.data)), 1] = NA
start = bn.fit(empty.graph(names(learning.test)), learning.test)
wl = data.frame(from = c("A", "A"), to = c("B", "D"))
structural.em(incomplete.data, start = start,
  maximize.args = list(whitelist = wl))
}
}
\author{Marco Scutari}
\seealso{\code{\link{score-based algorithms}}, \code{\link{bn.fit}},
  \code{\link{impute}}.}
\keyword{structure learning}
\keyword{missing data}
