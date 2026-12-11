\name{single-node local discovery}
\alias{single-node local discovery}
\alias{learn.mb}
\alias{learn.nbr}
\title{Discover the structure around a single node}
\description{

  Learn the Markov blanket or the neighbourhood centred on a node.

}
\usage{
learn.mb(x, node, method, whitelist, blacklist, start,
  test, alpha = 0.05, ..., max.sx, debug = FALSE)
learn.nbr(x, node, method, whitelist, blacklist,
  test, alpha = 0.05, ..., max.sx, debug = FALSE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model. Missing values
    are allowed.}
  \item{node}{a character string, the label of the node whose local structure
    is being learned.}
  \item{method}{a character string, the label of a structure learning
    algorithm: \code{"gs"}, \code{"iamb"}, \code{"inter.iamb"} or
    \code{"iamb.fdr"} for \code{learn.mb()}; \code{"pc.stable"},
    \code{"mmpc"}, \code{"si.hiton.pc"} or \code{"hpc"} for
    \code{learn.nbr()}. See \code{\link{structure learning}} for details.}
  \item{whitelist}{a vector of character strings, the labels of the nodes
    that are always included in the Markov blanket or in the neighbourhood.}
  \item{blacklist}{a vector of character strings, the labels of the nodes
    that are never included in the Markov blanket or in the neighbourhood.}
  \item{start}{a vector of character strings, the labels of the nodes to be
    included in the Markov blanket before the learning process (in
    \code{learn.mb()}). Note that the nodes in \code{start} can be removed from
    the Markov blanket by the learning algorithm, unlike the nodes included due
    to whitelisting.}
  \item{test}{a character string, the label of the conditional independence test
    to be used in the algorithm. If none is specified, the default test
    for the type of the data is used. See \code{\link{independence tests}} for
    details.}
  \item{alpha}{a numeric value between \code{0} and \code{1}, the target
    nominal type I error rate.}
  \item{\dots}{optional arguments to be passed to the test specified by
    \code{test}. See \code{\link{ci.test}} for details.}
  \item{max.sx}{a positive integer, the maximum allowed size of the conditioning
    sets used in conditional independence tests. The default is that there is
    no size limit.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  A node that is both whitelisted and blacklisted is treated as whitelisted.
  Blacklisted nodes are disregarded altogether: they are not used in the
  conditional independence tests either. \code{node} cannot be whitelisted
  or blacklisted.

}
\note{

  All algorithms used by \code{learn.mb()} and \code{learn.nbr()} accept
  incomplete data, which they handle by computing individual conditional
  independence tests on locally complete observations.

}
\value{

  A vector of character strings, the labels of the nodes in the Markov blanket
  (for \code{learn.mb()}) or in the neighbourhood (for \code{learn.nbr()}).

}
\examples{
data(learning.test)
learn.mb(learning.test, node = "D", method = "iamb")
learn.mb(learning.test, node = "D", method = "iamb", blacklist = c("A", "F"))

data(gaussian.test)
learn.nbr(gaussian.test, node = "F", method = "si.hiton.pc", whitelist = "D")
learn.nbr(gaussian.test, node = "F", method = "mmpc", blacklist = "G")
}
\author{Marco Scutari}
\seealso{\code{\link{constraint-based algorithms}}, \code{\link{mb}},
  \code{\link{nbr}}, \code{\link{whitelists and blacklists}}.}
\keyword{local learning}
