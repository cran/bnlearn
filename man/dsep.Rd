\name{dsep}
\alias{dsep}
\title{Test d-separation}
\description{

  Check whether two nodes are d-separated.

}
\usage{
dsep(bn, x, y, z)
}
\arguments{
  \item{bn}{an object of class \code{bn} or \code{bn.fit}.}
  \item{x, y}{a character string, the label of a node.}
  \item{z}{an optional vector of character strings, the labels of the
    (candidate) d-separating nodes. The default value is the empty set.}
}
\details{

  If \code{bn} contains undirected arcs, it is taken to be a CPDAG and it is
  replaced by one of its consistent extensions (see \code{\link{cextend}})
  before testing d-separation, which is the same for all the networks in an
  equivalence class.

}
\value{

  \code{dsep()} returns \code{TRUE} if \code{x} and \code{y} are
  d-separated by \code{z}, and \code{FALSE} otherwise. If either \code{x} or
  \code{y} is in \code{z}, it returns \code{TRUE}.

}
\references{

  Koller D, Friedman N (2009). \emph{Probabilistic Graphical Models: Principles
    and Techniques}. MIT Press.

}
\examples{
bn = model2network("[A][C|A][B|C]")
dsep(bn, "A", "B", "C")
bn = model2network("[A][C][B|A:C]")
dsep(bn, "A", "B", "C")
}
\seealso{\code{\link{cpdag}}, \code{\link{mb}}.}
\author{Marco Scutari}
\keyword{graphs}
