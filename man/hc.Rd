\name{score-based algorithms}
\alias{score-based algorithms}
\alias{hc}
\alias{tabu}
\title{Score-based structure learning algorithms}
\description{

  Learn the structure of a Bayesian network using a hill-climbing (HC) or a
  Tabu (TABU) greedy search.

}
\usage{
hc(x, start, whitelist, blacklist, score, ...,
  debug = FALSE, restart = 0, perturb = 1, max.iter = Inf, maxp = Inf,
  optimized = TRUE)
tabu(x, start, whitelist, blacklist, score, ...,
  debug = FALSE, tabu = 10, max.tabu = tabu, restart = 0, perturb = 1,
  max.iter = Inf, maxp = Inf, optimized = TRUE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model. Missing values
    are allowed. See below.}
  \item{start}{an object of class \code{bn}, the directed acyclic graph used
    to initialise the algorithm. If none is specified, an empty one (that is,
    without any arc) is used.}
  \item{whitelist}{a data frame with two columns (optionally labelled "from" and
    "to"), containing a set of arcs to be included in the graph.}
  \item{blacklist}{a data frame with two columns (optionally labelled "from" and
    "to"), containing a set of arcs not to be included in the graph.}
  \item{score}{a character string, the label of the network score to be used in
    the algorithm. If none is specified, the default score is the \emph{Bayesian
    Information Criterion} for complete data and the \emph{penalised
    node-average likelihood} for data containing missing values. See
    \code{\link{network scores}} for details.}
  \item{\dots}{additional tuning parameters for the network score. See
    \code{\link{score}} for details.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{restart}{a non-negative integer, the number of random restarts.}
  \item{tabu}{a positive integer, the length of the tabu list used in
    \code{tabu()}.}
  \item{max.tabu}{a positive integer, the number of iterations tabu search
    can perform without improving the best network score. It cannot be greater
    than \code{tabu}.}
  \item{perturb}{a positive integer, the number of arcs that are randomly
    inserted, removed or reversed at every random restart.}
  \item{max.iter}{a positive integer (or \code{Inf}), the maximum number of
    iterations.}
  \item{maxp}{the maximum number of parents allowed for the nodes in any network
    that is considered in the search. It may be a single positive integer (or
    \code{Inf}), which then applies to all the nodes; or a vector with one value
    for each node, matched against the nodes by name or, if unnamed, assigned in
    the order in which the nodes appear in the data. The default value is
    \code{Inf}, no limit.}
  \item{optimized}{a boolean value. If \code{TRUE} (the default), score caching
    and score equivalence are used to speed up structure learning.}
}
\details{

  The search starts from \code{start}, after adding the arcs in the
  \code{whitelist} and removing those in the \code{blacklist}; \code{start}
  must contain the same variables as \code{x} and satisfy \code{maxp}.

  Random restarts apply to both algorithms. \code{hc()} restarts from a
  perturbed copy of the network at which it stopped, keeping the best of the
  networks found; \code{tabu()} restarts from a perturbed copy of the best
  network found so far.

  If \code{x} contains missing values, only the scores that support them can
  be used (see \code{\link{network scores}}).

}
\note{

  See \code{\link{structure learning}} for a complete list of structure learning
  algorithms with the respective references.

}
\value{

  An object of class \code{bn}, returned invisibly; the network is always a
  directed acyclic graph. See \code{\link{bn-class}} for details.

}
\examples{
data(learning.test)

dag = hc(learning.test)
dag
# a different score, with random restarts.
dag = hc(learning.test, score = "bde", iss = 10, restart = 5, perturb = 2)
# tabu search, with a longer tabu list.
dag = tabu(learning.test, tabu = 50)
# whitelist, blacklist and a limit on the number of parents.
dag = hc(learning.test, whitelist = data.frame(from = "A", to = "B"),
        blacklist = data.frame(from = "B", to = "E"), maxp = 2)
modelstring(dag)
# start from a given network.
start = model2network("[A][B][C][D][E][F|A]")
dag = tabu(learning.test, start = start)
}
\author{Marco Scutari}
\seealso{\code{\link{network scores}},
  \code{\link{constraint-based algorithms}}, \code{\link{hybrid algorithms}},
  \code{\link{pairwise mutual information algorithms}},
  \code{\link{causal discovery algorithms}},
  \code{\link{whitelists and blacklists}}, \code{\link{alpha.star}}.}
\keyword{structure learning}
