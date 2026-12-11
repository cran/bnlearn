\name{asia}
\docType{data}
\alias{asia}
\title{Asia (synthetic) data set by Lauritzen and Spiegelhalter}
\description{

  Synthetic data set on lung diseases and Asia travel from Lauritzen and
  Spiegelhalter (1988).

}
\usage{
data(asia)
}
\format{

  The \code{asia} data set contains 5000 observations of the following 8
  variables:
  \itemize{

    \item \code{A} (\emph{visit to Asia}): a two-level factor with levels
      \code{no} and \code{yes}.
    \item \code{S} (\emph{smoking}): a two-level factor with levels \code{no}
      and \code{yes}.
    \item \code{T} (\emph{tuberculosis}): a two-level factor with levels
      \code{no} and \code{yes}.
    \item \code{L} (\emph{lung cancer}): a two-level factor with levels
      \code{no} and \code{yes}.
    \item \code{B} (\emph{bronchitis}): a two-level factor with levels
      \code{no} and \code{yes}.
    \item \code{E} (\emph{either tuberculosis or lung cancer}): a two-level
      factor with levels \code{no} and \code{yes}.
    \item \code{X} (\emph{positive chest X-ray}): a two-level factor with
      levels \code{no} and \code{yes}.
    \item \code{D} (\emph{dyspnoea}): a two-level factor with levels \code{no}
      and \code{yes}.

  }

}
\note{

  Lauritzen and Spiegelhalter (1988) motivate this example as follows:

  \dQuote{Shortness-of-breath (dyspnoea) may be due to tuberculosis, lung
  cancer or bronchitis, or none of them, or more than one of them. A recent
  visit to Asia increases the chances of tuberculosis, while smoking is known
  to be a risk factor for both lung cancer and bronchitis. The results of a
  single chest X-ray do not discriminate between lung cancer and tuberculosis,
  as neither does the presence or absence of dyspnoea.}

  Standard learning algorithms are not able to recover the true structure of
  the network for two reasons: the presence of a node (\code{E}) with
  conditional probabilities equal to both 0 and 1; and the small number of
  observations (42) with a visit to Asia, which makes it difficult to detect
  the arc between \code{A} and \code{T}.

  The complete BN can be downloaded from
  \url{https://www.bnlearn.com/bnrepository/}.

}
\source{

  Lauritzen SL, Spiegelhalter DJ (1988). "Local Computations with Probabilities
    on Graphical Structures and Their Application to Expert Systems (with
    discussion)." \emph{Journal of the Royal Statistical Society: Series B},
    \strong{50}(2):157--224.

}
\examples{
# load the data.
data(asia)
# create and plot the network structure.
dag = model2network("[A][S][T|A][L|S][B|S][D|B:E][E|T:L][X|E]")
\dontrun{graphviz.plot(dag)}
# learn the parameters of the network from the data.
fitted = bn.fit(dag, asia)
# E is a deterministic function of T and L.
fitted$E
}
\keyword{datasets}
