\name{arc.strength}
\alias{arc.strength}
\alias{boot.strength}
\alias{custom.strength}
\alias{bf.strength}
\alias{mean.bn.strength}
\alias{averaged.network}
\alias{inclusion.threshold}
\title{Measure arc strength}
\description{

  Measure the strength of the probabilistic relationships expressed by the arcs
  of a Bayesian network, and use model averaging to build a network containing
  only the significant arcs.

}
\usage{
# strength of the arcs present in x.
arc.strength(x, data, criterion, ..., debug = FALSE)
# strength of all possible arcs, as learned from bootstrapped data.
boot.strength(data, cluster, R = 200, m = nrow(data),
  algorithm, algorithm.args = list(), cpdag = TRUE, shuffle = TRUE,
  debug = FALSE)
# strength of all possible arcs, from a list of custom networks.
custom.strength(networks, nodes, weights, cpdag = TRUE, debug = FALSE)
# strength of all possible arcs, computed using Bayes factors.
bf.strength(x, data, score, ..., debug = FALSE)

# average arc strengths.
\method{mean}{bn.strength}(x, ..., weights)

# averaged network structure.
averaged.network(strength, threshold)
# strength threshold for inclusion in the averaged network structure.
inclusion.threshold(strength)
}
\arguments{
  \item{x}{an object of class \code{bn.strength} (for \code{mean()}) or of
    class \code{bn} (for all other functions). In the latter case, the graph
    must be completely directed.}
  \item{networks}{a list, containing objects of class \code{bn}, objects of
    class \code{bn.fit} or arc sets (matrices with two columns, optionally
    labelled "from" and "to"); or an object of class \code{bn.kcv} or
    \code{bn.kcv.list} from \code{bn.cv()}.}
  \item{data}{a data frame containing the data the Bayesian network was
    learned from (for \code{arc.strength()}) or that will be used to compute
    the arc strengths (for \cr \code{boot.strength()} and \code{bf.strength()}).
    Missing values are allowed if the criterion, the score or the learning
    algorithm supports them.}
  \item{cluster}{an optional cluster object from package \pkg{parallel}. If
    specified, debugging output is disabled.}
  \item{strength}{an object of class \code{bn.strength}. See below.}
  \item{threshold}{a numeric value between \code{0} and \code{1}, the minimum
    strength required for an arc to be included in the averaged network. The
    default value is the \code{threshold} attribute of the \code{strength}
    argument.}
  \item{nodes}{a vector of character strings, the labels of the nodes in the
    network. It is ignored, with a warning, if \code{networks} is an object
    of class \code{bn.kcv} or \code{bn.kcv.list}.}
  \item{criterion, score}{a character string. For \code{arc.strength()}, the
    label of a score function or an independence test; see
    \code{\link{network scores}} and \code{\link{independence tests}} for
    details. If none is specified, the default is the score or the test used
    to learn \code{x}, or the default test for the data if \code{x} was not
    learned from data. For \code{bf.strength()}, the label of a posterior
    network score, of a BIC score, of a penalised node-average likelihood
    score or \code{"custom-score"}; see \code{\link{BF}} for details and for
    the default.}
  \item{R}{a positive integer, the number of bootstrap replicates.}
  \item{m}{a positive integer, the size of each bootstrap replicate.}
  \item{weights}{a vector of non-negative numbers, to be used as weights when
    averaging arc strengths (in \code{mean()}) or network structures (in
    \code{custom.strength()}) to compute strength coefficients. They are
    rescaled to sum to one. If none are specified, weights are assumed to be
    uniform.}
  \item{cpdag}{a boolean value. If \code{TRUE}, the CPDAG representing the
    equivalence class is used instead of the network structure itself, while
    preserving the directions of whitelisted and blacklisted arcs. It should
    make it easier to identify score-equivalent arcs.}
  \item{shuffle}{a boolean value. If \code{TRUE}, the columns in the data are
    permuted in each bootstrap sample to enforce the fact that the ordering of
    the variables in the data should be an invariant.}
  \item{algorithm}{a character string, the learning algorithm to be
    applied to the bootstrap replicates. See \code{\link{structure learning}}
    and the documentation of each algorithm for details.}
  \item{algorithm.args}{a list of arguments to be passed to the learning
    algorithm.}
  \item{\dots}{in \code{arc.strength()}, the additional tuning parameters for
    the network score (if \code{criterion} is the label of a score function,
    see \code{\link{score}} for details) or for the conditional independence
    test (if \code{criterion} is the label of a test, see below). In
    \code{bf.strength()}, the additional tuning parameters for the network
    score. In \code{mean()}, additional objects of class \code{bn.strength} to
    average.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  \code{arc.strength()} computes a measure of confidence or strength for each
  arc, while keeping fixed the rest of the network structure.

  If \code{criterion} is a conditional independence test, the strength is a
  p-value (so the lower the value, the stronger the relationship). The
  conditional independence test would be that used to drop the arc from the
  network. The possible additional arguments are \code{alpha}, which sets the
  significance threshold that is used in \code{strength.plot()} (the default
  is the value used to learn \code{x}, or \code{0.05}); \code{B}, the number
  of permutations to be generated for each permutation test; and \code{fun}
  and \code{args} for the custom test (\code{"custom-test"}).

  If \code{criterion} is the label of a score function, the strength is
  measured by the score gain/loss which would be caused by the arc's removal.
  In other words, it is the difference between the score of the network
  in which the arc is not present and the score of the network in which the arc
  is present. Negative values correspond to decreases in the network score,
  and positive values correspond to increases in the network score (the stronger
  the relationship, the more negative the difference). There may be additional
  arguments depending on the chosen score, see \code{\link{score}} for details.
  The significance threshold is set to \code{0}.

  \code{boot.strength()} estimates the strength of each arc as its empirical
  frequency over a set of networks learned from bootstrap samples. It computes
  the probability of each arc (modulo its direction) and the probabilities of
  each arc's directions conditional on the arc being present in the graph (in
  either direction). The significance threshold is computed automatically from
  the strength estimates.

  \code{bf.strength()} estimates the strength of each arc using Bayes factors
  to estimate the probabilities of all possible states of an arc given the rest
  of the network. The significance threshold is set to \code{1}.

  \code{inclusion.threshold()} computes a threshold from the strength estimates.

  \code{custom.strength()} takes a list of networks and estimates arc strength
  in the same way as \cr \code{boot.strength()}.

  \code{mean()} averages objects of class \code{bn.strength} that contain the
  same arcs and that have been computed in the same way (all from a score, all
  from a test, all from \code{bf.strength()} or all from
  \code{boot.strength()} and \code{custom.strength()}). In the last case, the
  significance threshold is computed again from the averaged strengths.

  Model averaging is supported for objects of class \code{bn.strength} returned
  by \code{boot.strength()}, \code{custom.strength()} and
  \code{bf.strength()}. The returned network contains the arcs whose
  strength is greater than the \code{threshold} attribute of the
  \code{bn.strength} object passed to \code{averaged.network()}, or than the
  \code{threshold} argument if specified; arcs with a strength equal to
  \code{1} are always included. Each arc is included in the direction that has
  a probability of at least 0.5.

}
\note{

  \code{averaged.network()} typically returns a completely directed graph; an
  arc can be undirected if and only if the probability of each of its directions
  is exactly 0.5. This may happen, for example, if the arc is undirected in all
  the networks being averaged.

  \code{averaged.network()} returns the averaged network in which arcs are
  included starting from the strongest. Arcs that would introduce cycles are not
  included, with a warning.

  \code{bf.strength()} requires the \pkg{Rmpfr} package.

}
\value{

  \code{arc.strength()}, \code{boot.strength()}, \code{custom.strength()},
  \code{bf.strength()} and \code{mean()} return an object of class
  \code{bn.strength}; \code{boot.strength()}, \code{custom.strength()} and
  \code{bf.strength()} also include information about the relative
  probabilities of arc directions.

  \code{averaged.network()} returns an object of class \code{bn}.

  \code{inclusion.threshold()} returns a number between \code{0} and \code{1}.

  See \code{\link{bn.strength-class}} and \code{\link{bn-class}} for details.

}
\references{

  \bold{for model averaging and bootstrap strength (confidence):}

  Friedman N, Goldszmidt M, Wyner A (1999). "Data Analysis with Bayesian
    Networks: A Bootstrap Approach." \emph{Proceedings of the 15th Conference on
    Uncertainty in Artificial Intelligence}, 196--205.

  \bold{for the computation of the bootstrap strength (confidence) significance
    threshold:}

  Scutari M, Nagarajan R (2013). "Identifying Significant Edges in Graphical
    Models of Molecular Networks." \emph{Artificial Intelligence in Medicine},
    \strong{57}(3):207--217.

}
\examples{
data(learning.test)
dag = hc(learning.test)
# strength as a score difference, and as the p-value of a test.
arc.strength(dag, learning.test)
arc.strength(dag, learning.test, criterion = "x2")

# strength from bootstrap resampling, and the resulting averaged network.
arcs = boot.strength(learning.test, algorithm = "hc")
arcs[(arcs$strength > 0.85) & (arcs$direction >= 0.5), ]
inclusion.threshold(arcs)
averaged.network(arcs)
averaged.network(arcs, threshold = 0.85)

# strength from a list of networks learned from different starting points.
start = random.graph(nodes = names(learning.test), num = 50)
netlist = lapply(start, function(net) {
  hc(learning.test, score = "bde", iss = 10, start = net) })
arcs = custom.strength(netlist, nodes = names(learning.test),
         cpdag = FALSE)
arcs[(arcs$strength > 0.85) & (arcs$direction >= 0.5), ]
modelstring(averaged.network(arcs))

\dontrun{
# strength from Bayes factors.
bf.strength(dag, learning.test, score = "bds", prior = "marginal")
}}
\seealso{\code{\link{strength.plot}}, \code{\link{score}},
  \code{\link{ci.test}}, \code{\link{BF}}, \code{\link{bn.boot}},
  \code{\link{bn.cv}}.}
\author{Marco Scutari}
\keyword{network scores}
\keyword{independence tests}
\keyword{structure learning}
\keyword{resampling}
