\name{node ordering utilities}
\alias{node ordering utilities}
\alias{node.ordering}
\title{Topological ordering of the nodes}
\description{

  Find a topological ordering of the nodes of a network.

}
\usage{
node.ordering(x, debug = FALSE)
}
\arguments{
  \item{x}{an object of class \code{bn} or \code{bn.fit}.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  The ordering is such that each node follows all its parents. Root nodes
  come first, followed by the nodes whose parents are all root nodes, and so
  on; nodes at the same depth are listed in the order in which they appear
  in \code{x}.

}
\value{

  \code{node.ordering()} returns a vector of character strings, an ordered set
  of node labels.

}
\note{

  \code{node.ordering()} supports only completely directed, acyclic graphs.

}
\examples{
dag = random.graph(LETTERS[1:10])
ord = node.ordering(dag)
ord
}
\seealso{\code{\link{ordering2blacklist}}, \code{\link{pdag2dag}}.}
\author{Marco Scutari}
\keyword{convenience functions}
\keyword{graphs}
