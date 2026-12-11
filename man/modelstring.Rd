\name{model string utilities}
\alias{model string utilities}
\alias{modelstring}
\alias{modelstring<-}
\alias{model2network}
\alias{as.character.bn}
\alias{as.bn}
\alias{as.bn.character}
\title{Build a model string from a Bayesian network and vice versa}
\description{

  Build a model string from a Bayesian network and vice versa.

}
\usage{
modelstring(x)
modelstring(x, debug = FALSE) <- value

model2network(string, ordering, debug = FALSE)

\method{as.character}{bn}(x, ...)
\method{as.bn}{character}(x, ...)
}
\arguments{
  \item{x}{an object of class \code{bn}. \code{modelstring()} (but not its
    replacement form) also accepts objects of class \code{bn.fit}. The graph
    must be completely directed.}
  \item{string}{a character string describing the Bayesian network.}
  \item{ordering}{the labels of all the nodes in the graph; their order is the
    node ordering used in the construction of the \code{bn} object. If
    none is specified, the nodes are sorted alphabetically.}
  \item{value}{a character string, the same as \code{string}; it must contain
    the same nodes as \code{x}.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
}
\details{

  The strings returned by \code{modelstring()} have the same format as the ones
  returned by the \code{modelstring()} function in package \pkg{deal}; network
  structures may be easily exported to and imported from that package (via the
  \code{model2network()} function).

  The format of the model strings is as follows. The local structure of each
  node is enclosed in square brackets ("\code{[]}"); the first string is that
  node's label. The parents of the node (if any) are listed after a vertical
  bar ("\code{|}") and separated by colons ("\code{:}"). All nodes (including
  isolated and root nodes) must be listed, exactly once. Whitespace is not
  removed and is part of the labels.

  \code{model2network()} returns an error if the string describes a graph
  with cycles or with nodes that are parents of each other, or if a parent
  is not listed as a node.

  The replacement form of \code{modelstring()} returns a network with the
  same nodes as \code{x}, in the same order, and the arcs described by
  \code{value}; any information on how \code{x} was learned is discarded.

  Nodes and parents appear in a model string following the order of the
  nodes in the network, so two networks with the same arcs may have
  different model strings; use \code{\link[=all.equal.bn]{all.equal()}} to
  compare them.

}
\value{

  \code{model2network()}, \code{as.bn()} and the replacement form of
  \code{modelstring()} return an object of class \code{bn};
  \code{modelstring()} and \code{as.character.bn()} return a character string.

}
\examples{
data(learning.test)
dag = hc(learning.test)
dag
modelstring(dag)
dag2 = model2network(modelstring(dag))
dag2
all.equal(dag, dag2)
}
\seealso{\code{\link{empty.graph}}, \code{\link{arcs}}.}
\author{Marco Scutari}
\keyword{convenience functions}
