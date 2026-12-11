\name{constraint-based algorithms}
\alias{constraint-based algorithms}
\alias{pc.stable}
\alias{gs}
\alias{iamb}
\alias{inter.iamb}
\alias{iamb.fdr}
\alias{mmpc}
\alias{si.hiton.pc}
\alias{hpc}
\title{Constraint-based structure learning algorithms}
\description{

  Learn the equivalence class of a directed acyclic graph (DAG) from data using
  the PC (in its stable version), Grow-Shrink (GS), Incremental Association
  (IAMB), Interleaved Incremental Association (Inter-IAMB), Incremental
  Association with FDR (IAMB-FDR), Max-Min Parents and Children (MMPC),
  Semi-Interleaved HITON-PC or Hybrid Parents and Children (HPC)
  constraint-based algorithms.
}
\usage{
pc.stable(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = FALSE)
gs(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = FALSE)
iamb(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = FALSE)
inter.iamb(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = FALSE)
iamb.fdr(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = FALSE)
mmpc(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = TRUE)
si.hiton.pc(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = TRUE)
hpc(x, cluster, whitelist, blacklist, test,
  alpha = 0.05, ..., max.sx, debug = FALSE, undirected = TRUE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model. Missing values
    are allowed.}
  \item{cluster}{an optional cluster object from package \pkg{parallel}. If
    specified, debugging output is disabled.}
  \item{whitelist}{a data frame with two columns (optionally labelled "from"
    and "to"), containing a set of arcs to be included in the graph.}
  \item{blacklist}{a data frame with two columns (optionally labelled "from"
    and "to"), containing a set of arcs not to be included in the graph.}
  \item{test}{a character string, the label of the conditional independence
    test to be used in the algorithm. If none is specified, the default test
    for the type of the data is used. See \code{\link{independence tests}} for
    details.}
  \item{alpha}{a numeric value between \code{0} and \code{1}, the target
    nominal type I error rate.}
  \item{\dots}{optional arguments to be passed to the test specified by
    \code{test}. See \code{\link{ci.test}} for details.}
  \item{max.sx}{a positive integer, the maximum allowed size of the conditioning
    sets used in conditional independence tests. The default is that there is
    no size limit; values equal to or larger than the number of variables are
    ignored with a warning.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{undirected}{a boolean value. If \code{TRUE}, no attempt will be made to
    determine the orientation of the arcs; the returned (undirected) graph
    will represent the underlying structure of the Bayesian network. This is
    the default for \code{mmpc()}, \code{si.hiton.pc()} and \code{hpc()}, which
    learn the skeleton of the network; the other algorithms learn arc
    directions by default.}
}
\note{

  Note that even when \code{undirected} is set to \code{FALSE}, there is no
  guarantee that all arcs in the returned network will be directed; some arc
  directions are impossible to learn just from data due to Markov equivalence.
  \code{\link{cextend}} provides a consistent extension of partially directed
  networks into directed acyclic graphs, which can then be used (for instance)
  for parameter learning.

  See \code{\link{structure learning}} for a complete list of structure learning
  algorithms with the respective references. All algorithms accept incomplete
  data and handle it by computing individual conditional independence tests
  on locally complete observations.

}
\value{

  An object of class \code{bn}, returned invisibly.
  See \code{\link{bn-class}} for details.

}
\examples{
data(learning.test)

# learn the equivalence class of the network.
cpdag = pc.stable(learning.test)
cpdag
# learn the skeleton, and then the arc directions as well.
skeleton = mmpc(learning.test)
skeleton
cpdag = mmpc(learning.test, undirected = FALSE)
cpdag
# use a different test and a stricter threshold.
cpdag = gs(learning.test, test = "x2", alpha = 0.01)
cpdag
# extend the equivalence class into a DAG.
cextend(cpdag)
}
\author{Marco Scutari}
\seealso{\code{\link{independence tests}},
  \code{\link{pairwise mutual information algorithms}},
  \code{\link{score-based algorithms}}, \code{\link{hybrid algorithms}},
  \code{\link{causal discovery algorithms}},
  \code{\link{whitelists and blacklists}}, \code{\link{cextend}}.}
\keyword{structure learning}
