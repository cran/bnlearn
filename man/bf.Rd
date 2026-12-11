\name{BF}
\alias{BF}
\title{Bayes factor between two network structures}
\description{

  Compute the Bayes factor between the structures of two Bayesian networks.

}
\usage{
BF(num, den, data, score, ..., log = TRUE)
}
\arguments{
  \item{num, den}{two objects of class \code{bn}, corresponding to the numerator
    and the denominator models in the Bayes factor. They must be completely
    directed graphs with the same nodes.}
  \item{data}{a data frame containing the data to be used to compute the Bayes
    factor. Missing values are allowed if the score supports them.}
  \item{score}{a character string, the label of a posterior network score, of
    a BIC score (including the extended BIC), of a penalised node-average
    likelihood score or \code{"custom-score"} for the custom score. If none is
    specified, the default score is the \emph{Bayesian Dirichlet equivalent}
    score (\code{"bde"}) for discrete networks and the \emph{Bayesian Gaussian
    score} (\code{"bge"}) for Gaussian networks. Other kinds of Bayesian
    networks are currently supported by using their BIC score to approximate
    their marginal log-likelihoods. If the data contain missing values, the
    default is the penalised node-average likelihood (\code{"pnal"} or the
    equivalent score for other kinds of networks). See
    \code{\link{network scores}} for details.}
  \item{\dots}{additional tuning parameters for the network score. See
    \code{\link{score}} for details.}
  \item{log}{a boolean value. If \code{TRUE}, the Bayes factor is given as
    log(BF).}
}
\note{

  The Bayes factor for two network structures, by definition, is the ratio of
  the respective marginal likelihoods. If we assume the \code{uniform} prior
  over all possible DAGs, it is equivalent to the ratio of the corresponding
  posterior probabilities. However, note that it is possible to specify
  different priors using the \dQuote{\code{...}} arguments of \code{BF()}. In
  that case, the value returned by the function will not be the standard Bayes
  factor, and a warning is generated.

  BIC and penalised node-average likelihood scores only provide an
  approximation of the Bayes factor.

}
\value{

  A single numeric value, the Bayes factor of the two network structures
  \code{num} and \code{den}. It is on the log scale unless \code{log} is
  \code{FALSE}.

}
\references{

  Kass RE, Raftery AE (1995). "Bayes Factors." \emph{Journal of the American
    Statistical Association}, \strong{90}(430):773--795.

}
\examples{
data(learning.test)

dag1 = model2network("[A][B][F][C|B][E|B][D|A:B:C]")
dag2 = model2network("[A][C][B|A][D|A][E|D][F|A:C:E]")
BF(dag1, dag2, learning.test, score = "bds", iss = 1)
# with the default score, and on the natural scale.
BF(dag1, dag2, learning.test)
BF(dag1, dag2, learning.test, log = FALSE)
}
\seealso{\code{\link{score}}, \code{\link{network scores}},
  \code{\link{compare}}, \code{\link{bf.strength}}.}
\author{Marco Scutari}
\keyword{network scores}
\keyword{structure learning}
