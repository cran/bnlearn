\name{hybrid algorithms}
\alias{hybrid algorithms}
\alias{rsmax2}
\alias{mmhc}
\alias{h2pc}
\title{Hybrid structure learning algorithms}
\description{

  Learn the structure of a Bayesian network with Max-Min Hill Climbing (MMHC),
  Hybrid HPC (H2PC), and the more general 2-phase Restricted Maximisation
  (RSMAX2) hybrid algorithms.

}
\usage{
rsmax2(x, whitelist, blacklist, restrict = "si.hiton.pc",
  maximize = "hc", restrict.args = list(), maximize.args = list(),
  debug = FALSE)
mmhc(x, whitelist, blacklist, restrict.args = list(),
  maximize.args = list(), debug = FALSE)
h2pc(x, whitelist, blacklist, restrict.args = list(),
  maximize.args = list(), debug = FALSE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model. Missing values
    are allowed.}
  \item{whitelist}{a data frame with two columns (optionally labelled "from" and
    "to"), containing a set of arcs to be included in the graph.}
  \item{blacklist}{a data frame with two columns (optionally labelled "from" and
    "to"), containing a set of arcs not to be included in the graph.}
  \item{restrict}{a character string, the constraint-based or pairwise
    mutual information algorithm to be used in the \dQuote{restrict} phase.
    See \code{\link{structure learning}} and the documentation of each
    algorithm for details.}
  \item{maximize}{a character string, the score-based algorithm to be used in
    the \dQuote{maximise} phase. Possible values are \code{"hc"} and
    \code{"tabu"}. See \code{\link{structure learning}} for details.}
  \item{restrict.args}{a list of arguments to be passed to the algorithm
    specified by \code{restrict}, such as \code{test} or \code{alpha}.}
  \item{maximize.args}{a list of arguments to be passed to the algorithm
    specified by \code{maximize}, such as \code{score}, \code{restart} for
    hill-climbing or \code{tabu} for tabu search.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  The restrict phase learns the skeleton of the network; the maximise phase
  then searches for the network with the best score among those whose arcs
  are in that skeleton.

  The \code{whitelist} and the \code{blacklist} are applied in the restrict
  phase, and then carried over to the maximise phase; see
  \code{\link{whitelists and blacklists}}. They cannot be set through
  \code{restrict.args} and \code{maximize.args}: they are ignored with a
  warning, like any argument that is not valid for the respective algorithm.

}
\note{

  \code{mmhc()} is simply \code{rsmax2()} with \code{restrict} set to
  \code{"mmpc"} and \code{maximize} set to \code{"hc"}. Similarly,
  \code{h2pc()} is simply \code{rsmax2()} with \code{restrict} set to
  \code{"hpc"} and \code{maximize} set to \code{"hc"}.

  See \code{\link{structure learning}} for a complete list of structure learning
  algorithms with the respective references.

}
\value{

  An object of class \code{bn}, returned invisibly; the network is always a
  directed acyclic graph. See \code{\link{bn-class}} for details.

}
\examples{
data(learning.test)

dag = mmhc(learning.test)
dag
# tune the two phases separately.
dag = h2pc(learning.test, restrict.args = list(test = "x2", alpha = 0.01),
        maximize.args = list(score = "bde", iss = 10))
# choose the algorithms used in the two phases.
dag = rsmax2(learning.test, restrict = "pc.stable", maximize = "tabu",
        maximize.args = list(tabu = 50))
dag = rsmax2(learning.test, restrict = "aracne",
        blacklist = data.frame(from = "A", to = "B"))
modelstring(dag)
}
\author{Marco Scutari}
\seealso{\code{\link{pairwise mutual information algorithms}},
  \code{\link{score-based algorithms}},
  \code{\link{constraint-based algorithms}},
  \code{\link{causal discovery algorithms}},
  \code{\link{whitelists and blacklists}}.}
\keyword{structure learning}
