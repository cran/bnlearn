\name{score}
\alias{score}
\alias{score,bn-method}
\alias{score,bn.naive-method}
\alias{score,bn.tan-method}
\alias{logLik.bn}
\alias{AIC.bn}
\alias{BIC.bn}
\title{Score of a Bayesian network}
\description{

  Compute the score of a Bayesian network.

}
\usage{
\S4method{score}{bn}(x, data, type, ..., by.node = FALSE, debug = FALSE)
\S4method{score}{bn.naive}(x, data, type, ..., by.node = FALSE, debug = FALSE)
\S4method{score}{bn.tan}(x, data, type, ..., by.node = FALSE, debug = FALSE)

\method{logLik}{bn}(object, data, ...)
\method{AIC}{bn}(object, data, ..., k = 1)
\method{BIC}{bn}(object, data, ...)
}
\arguments{
  \item{x, object}{an object of class \code{bn}.}
  \item{data}{a data frame containing the data used to compute the score.}
  \item{type}{a character string, the label of a network score. If none is
    specified, the default score is the \emph{Bayesian Information Criterion}
    for complete data and the \emph{penalised node-average likelihood} for data
    containing missing values. See \code{\link{network scores}} for details.}
  \item{by.node}{a boolean value. If \code{TRUE} and the score is decomposable,
    the function returns the score terms corresponding to each node. Otherwise,
    it returns their sum (the overall score of \code{x}).}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{\dots}{additional tuning parameters for the score. See below. For
    \code{logLik()}, \code{AIC()} and \code{BIC()}, they are passed to
    \code{score()}.}
  \item{k}{a numeric value, the penalty coefficient to be used; the default
    \code{k = 1} gives the expression used to compute AIC.}
}
\details{

  Additional arguments of the \code{score()} function:

  \itemize{

    \item \code{iss}: the imaginary sample size used by the Bayesian Dirichlet
      scores (\code{"bde"}, \code{"mbde"}, \code{"bds"}). It is also known
      as the \dQuote{equivalent sample size}. The default value is equal to
      \code{1}.
    \item \code{iss.mu}: the imaginary sample size for the normal component of
      the normal-Wishart prior in the Bayesian Gaussian score (\code{"bge"}).
      The default value is \code{1}.
    \item \code{iss.w}: the imaginary sample size for the Wishart component of
      the normal-Wishart prior in the Bayesian Gaussian score (\code{"bge"}).
      The default value is \code{ncol(data) + 2}.
    \item \code{nu}: the mean vector of the normal component of the
      normal-Wishart prior in the Bayesian Gaussian score (\code{"bge"}). The
      default value is equal to \code{colMeans(data)}.
    \item \code{exp}: a list of indexes of experimental observations (those that
      have been artificially manipulated). Each element of the list must be
      named after one of the nodes and contain a numeric vector with the indexes
      of the observations whose values have been manipulated for that node.
    \item \code{k}: the penalty coefficient to be used by the AIC, BIC and
      penalised node-average log-likelihood scores. The default value is
      \code{1} for AIC, \code{log(nrow(data)) / 2} for BIC and
      \code{nrow(data) ^ 0.75 / nnodes(x)} for the node-average
      log-likelihood scores. In the latter, the penalty is divided by the
      sample size like the log-likelihood, so \code{k} has the same scale as
      in AIC and BIC.
    \item \code{gamma}: the additional penalty in the extended BIC scores. The
      default value is \code{0.5}.
    \item \code{prior}: the prior distribution to be used with the various
      Bayesian Dirichlet scores (\code{"bde"}, \code{"mbde"}, \code{"bds"},
      \code{"bdj"}) and the Bayesian Gaussian score (\code{"bge"}). Possible
      values are:
      \itemize{

        \item \code{"uniform"} (the default).
        \item \code{"vsp"}: the Bayesian variable selection prior, which puts a
          probability of inclusion on parents.
        \item \code{"marginal"}: an independent marginal uniform for each arc.
        \item \code{"cs"}: the Castelo & Siebes prior, which puts an independent
          prior probability on each arc and direction.

      }
    \item \code{beta}: the parameter associated with \code{prior}.

      \itemize{

        \item If \code{prior} is \code{"uniform"}, \code{beta} is ignored.
        \item If \code{prior} is \code{"vsp"}, \code{beta} is the probability of
          inclusion of an additional parent. The default value is
          \code{1 / (ncol(data) - 1)}.
        \item If \code{prior} is \code{"marginal"}, \code{beta} is the
          probability of inclusion of an arc. Each direction has a probability
          of inclusion
          of \code{beta / 2} and the probability that the arc is not included is
          therefore \code{1 - beta}. The default value is \code{0.5}, so that
          arc inclusion and arc exclusion have the same probability.
        \item If \code{prior} is \code{"cs"}, \code{beta} is a data frame with
          columns \code{from}, \code{to} and \code{prob} specifying the prior
          probability for a set of arcs. A uniform probability distribution is
          assumed for the remaining arcs.

      }
    \item \code{em.max.iter}: the maximum number of expectation-maximisation
      iterations used to fit the local distributions of the zero-inflated count
      scores. The default value is \code{100}.
    \item \code{em.tol}: the relative convergence tolerance (on both the
      log-likelihood and the parameters) of the expectation-maximisation
      iteration used by the zero-inflated count scores. The default value is
      \code{1e-8}.
    \item \code{m.step}: the type of maximisation step in that
      expectation-maximisation, either \code{"full"} (the default) to re-fit
      each generalised linear model component to convergence at every iteration
      or \code{"one-step"} to take a single iteratively reweighted least
      squares step per iteration (a cheaper generalised-EM update).
    \item \code{newdata}: the test set whose predictive likelihood will be
      computed by \code{"pred-loglik"}, \code{"pred-loglik-g"} or
      \code{"pred-loglik-cg"}. It should be a data frame with the same variables
      as \code{data}.
    \item \code{fun}: the function that computes the score component for a
      single node in the \code{"custom-score"} score. \code{fun} must have
      arguments \code{node}, \code{parents}, \code{data} and \code{args}, in
      this order.
      In other words, it must have signature \code{function(node, parents, data,
      args)}. \code{node} will contain the label of the node to be scored (a
      character string); \code{parents} will contain the labels of its parents
      (a character vector); \code{data} will contain the complete data set,
      with all the variables (a data frame); and \code{args} will be a list
      containing any additional arguments to the score.
    \item \code{args}: a list containing the optional arguments to \code{fun},
      for tuning \code{"custom-score"} score functions.

  }

  If \code{x} was learned with a score-based or hybrid algorithm, the tuning
  parameters stored in it take the place of the defaults above when they are
  not specified.

  Partially directed graphs are accepted if the score is score equivalent and
  they can be extended into a directed acyclic graph, whose score is returned.

}
\note{

  AIC and BIC are computed as \code{logLik(x) - k * nparams(x)}, that is, the
  classic definition rescaled by -2. Therefore, higher values are better, and
  for large sample sizes, BIC converges to log(BDe).

  \code{logLik()}, \code{AIC()} and \code{BIC()} choose the score from the
  type of the data, except for networks learned with a zero-inflated count
  score: for those they use the corresponding zero-inflated hyper-Poisson or
  negative binomial score.

  When using the Castelo & Siebes prior in structure learning, the prior
  probabilities associated with an arc are bounded away from zero and one by
  shrinking them towards the uniform distribution as per Hausser and Strimmer
  (2009) with a lambda equal to \code{3 * sqrt(.Machine$double.eps)}. This
  dramatically improves structure learning, which is less likely to get stuck
  when starting from an empty graph. As an alternative to prior probabilities,
  a blacklist can be used to prevent arcs from being included in the network,
  and a whitelist can be used to force the inclusion of particular arcs.
  \code{beta} is not modified when the prior is used from functions other than
  those implementing score-based and hybrid structure learning.

}
\value{

  For \code{score()} with \code{by.node = TRUE}, a vector of numeric values, the
  individual node contributions to the score of the Bayesian network.
  Otherwise, a single numeric value, the score of the Bayesian network.
  \code{logLik()}, \code{AIC()} and \code{BIC()} return the corresponding
  score, in the same way.

}
\references{

  Hausser J, Strimmer K (2009). "Entropy Inference and the James-Stein
    Estimator, with Application to Nonlinear Gene Association Networks."
    \emph{Journal of Machine Learning Research}, \strong{10}:1469--1484.

}
\examples{
data(learning.test)
dag = hc(learning.test)
score(dag, learning.test, type = "bde")

## let's see score equivalence in action!
dag2 = set.arc(dag, "B", "A")
score(dag2, learning.test, type = "bde")

## the K2 score, on the other hand, is not score equivalent.
score(dag, learning.test, type = "k2")
score(dag2, learning.test, type = "k2")

## BDe with a prior.
beta = data.frame(from = c("A", "D"), to = c("B", "F"),
         prob = c(0.2, 0.5), stringsAsFactors = FALSE)
score(dag, learning.test, type = "bde", prior = "cs", beta = beta)

## equivalent to logLik(dag, learning.test)
score(dag, learning.test, type = "loglik")

## equivalent to AIC(dag, learning.test)
score(dag, learning.test, type = "aic")

## custom score, computing BIC manually.
my.bic = function(node, parents, data, args) {

  n = nrow(data)

  if (length(parents) == 0) {

    counts = table(data[, node])
    nparams = dim(counts) - 1
    sum(counts * log(counts / n)) - nparams * log(n) / 2

  }#THEN
  else {

    counts = table(data[, node], configs(data[, parents, drop = FALSE]))
    nparams = ncol(counts) * (nrow(counts) - 1)
    sum(counts * log(prop.table(counts, 2))) - nparams * log(n) / 2

  }#ELSE

}#MY.BIC
score(dag, learning.test, type = "custom-score", fun = my.bic, by.node = TRUE)
score(dag, learning.test, type = "bic", by.node = TRUE)
}
\seealso{\code{\link{network scores}}, \code{\link{arc.strength}},
  \code{\link{alpha.star}}.}
\author{Marco Scutari}
\keyword{network scores}
