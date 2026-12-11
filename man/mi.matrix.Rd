\name{pairwise mutual information algorithms}
\alias{pairwise mutual information algorithms}
\alias{local discovery algorithms}
\alias{aracne}
\alias{chow.liu}
\title{Pairwise mutual information structure learning algorithms}
\description{

  ARACNE and Chow-Liu learn simple network structures from data using pairwise
  mutual information coefficients.

}
\usage{
aracne(x, whitelist, blacklist, mi, debug = FALSE)
chow.liu(x, whitelist, blacklist, mi, debug = FALSE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model, which must be
    either all discrete or all continuous. Missing values are allowed.}
  \item{whitelist}{a data frame with two columns (optionally labelled "from"
    and "to"), containing a set of arcs to be included in the graph, in both
    directions.}
  \item{blacklist}{a data frame with two columns (optionally labelled "from"
    and "to"), containing a set of arcs not to be included in the graph, in
    either direction.}
  \item{mi}{a character string, the estimator used for the pairwise (that is,
    unconditional) mutual information coefficients in the ARACNE and Chow-Liu
    algorithms. Possible values are \code{"mi"} (discrete mutual information,
    the default for discrete data) and \code{"mi-g"} (Gaussian mutual
    information, the default for continuous data).}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  Both algorithms learn an undirected graph from the mutual information
  between each pair of variables, which is estimated from the observations
  that are complete for that pair.

  \code{chow.liu()} learns the tree spanning all the nodes that has the
  largest total mutual information. Whitelisted arcs are included first, so
  they cannot be more than the number of nodes minus one or form a cycle; and
  an error is returned if the blacklist does not allow a spanning tree.

  \code{aracne()} starts from the complete graph and removes an arc if, for
  some third node, its mutual information is smaller than those of the two
  arcs that link its endpoints to that node. No threshold is applied to the
  mutual information.

  Arcs are whitelisted and blacklisted in both directions even if only one
  is specified, see \code{\link{whitelists and blacklists}}.

}
\note{

  See \code{\link{structure learning}} for a complete list of structure learning
  algorithms with the respective references.

}
\value{

  An object of class \code{bn}, returned invisibly; the graph is always
  undirected. See \code{\link{bn-class}} for details.

}
\examples{
data(learning.test)

tree = chow.liu(learning.test)
tree
ug = aracne(learning.test, blacklist = data.frame(from = "A", to = "B"))
arcs(ug)

data(gaussian.test)
chow.liu(gaussian.test, whitelist = data.frame(from = "A", to = "G"))
}
\author{Marco Scutari}
\seealso{\code{\link{constraint-based algorithms}},
  \code{\link{score-based algorithms}}, \code{\link{hybrid algorithms}},
  \code{\link{causal discovery algorithms}}.}
\keyword{local learning}
