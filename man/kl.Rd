\name{information theoretic quantities}
\alias{H}
\alias{KL}
\title{Entropy and Kullback-Leibler divergence of fitted Bayesian networks}
\description{

  Compute Shannon's entropy of a fitted Bayesian network and the
  Kullback-Leibler divergence between two fitted Bayesian networks.

}
\usage{
H(P)
KL(P, Q)
}
\arguments{
  \item{P, Q}{objects of class \code{bn.fit}. In \code{KL()}, \code{P} is the
    reference distribution.}
}
\details{

  \code{KL(P, Q)} is the Kullback-Leibler divergence of \code{Q} from
  \code{P}; it is not symmetric. The two networks must contain the same
  nodes and be of the same type (and, for discrete nodes, have the same
  levels), but they may have different structures.

  Both quantities are computed with natural logarithms. Discrete and
  conditional Gaussian networks require the \pkg{gRain} package.

}
\note{

  In the case of Gaussian and conditional Gaussian networks, the entropy can
  be negative. If \code{P} is singular the divergence is \code{Inf}; if
  \code{Q} is singular and \code{P} is not, it is \code{-Inf}. In discrete
  networks, the divergence is \code{Inf} if \code{Q} assigns probability zero
  to a configuration that has a positive probability in \code{P}.

  If any of the parameters of the two networks are \code{NA}s, the entropy
  and the divergence will also be \code{NA}.

  Zero-inflated networks are not supported at the moment.

}
\value{

  \code{H()} and \code{KL()} return a single numeric value.

}
\examples{
\dontrun{
# discrete networks
dag = model2network("[A][C][F][B|A][D|A:C][E|B:F]")
fitted1 = bn.fit(dag, learning.test, method = "mle")
fitted2 = bn.fit(dag, learning.test, method = "bayes", iss = 20)

H(fitted1)
H(fitted2)

KL(fitted1, fitted1)
KL(fitted2, fitted2)
KL(fitted1, fitted2)
}

# continuous, singular networks.
dag = model2network("[A][B][E][G][C|A:B][D|B][F|A:D:E:G]")
singular = fitted1 = bn.fit(dag, gaussian.test)
singular$A = list(coef = coef(fitted1[["A"]]) + runif(1), sd = 0)

H(singular)
H(fitted1)

KL(singular, fitted1)
KL(fitted1, singular)
}
\references{

  Cover TM, Thomas JA (2006). \emph{Elements of Information Theory}.
    Wiley-Interscience, 2nd edition.

  Scutari M (2024). "Entropy and the Kullback-Leibler Divergence for Bayesian
    Networks: Computational Complexity and Efficient Implementation."
    \emph{Algorithms}, \strong{17}(1):24.

}
\seealso{\code{\link{bn.fit}}, \code{\link{gRain integration}}.}
\author{Marco Scutari}
\keyword{parameter learning}
\keyword{inference}
