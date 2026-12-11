\name{node operations}
\alias{node operations}
\alias{add.node}
\alias{remove.node}
\alias{rename.nodes}
\alias{nodes<-}
\alias{nodes<-,bn-method}
\alias{nodes<-,bn.fit-method}
\alias{nodes<-,bn.naive-method}
\alias{nodes<-,bn.tan-method}
\title{Manipulate nodes in a graph}
\description{

  Add, remove and rename nodes in a graph.

}
\usage{
# add and remove nodes.
add.node(x, node)
remove.node(x, node)

# re-label nodes.
rename.nodes(x, names)
\S4method{nodes}{bn}(object) <- value
\S4method{nodes}{bn.fit}(object) <- value
}
\arguments{
  \item{x}{an object of class \code{bn} (for \code{add.node()} and
    \code{remove.node()}) or an object of class \code{bn} or \code{bn.fit} (for
    \code{rename.nodes()}).}
  \item{object}{an object of class \code{bn} or \code{bn.fit}.}
  \item{node}{a character string, the label of a node.}
  \item{value, names}{a vector of character strings, the new set of labels
    that will be used to rename the nodes: one for each node, all different,
    in the same order as the current labels.}
}
\details{

  \code{add.node()} adds a new (isolated) node to an existing \code{bn} object.

  \code{remove.node()} removes a node from a \code{bn} object, along with the
  arcs incident on it and with the arcs that involve it in the whitelist and
  in the blacklist of \code{x}. Network classifiers are returned as plain
  \code{bn} objects.

  \code{rename.nodes()} replaces the node labels with new ones, relabelling the
  whole node set, including the information on how the network was learned
  and, for \code{bn.fit} objects, the parameters. The assignment method for
  \code{nodes()} is an alias of \code{rename.nodes()}.

}
\value{

  \code{add.node()} and \code{remove.node()} return an updated object of class
  \code{bn}. \code{rename.nodes()} and the assignment method for \code{nodes()}
  return an object of the same class as \code{x}.

}
\examples{
dag = random.graph(LETTERS[1:5])
add.node(dag, "Z")
remove.node(dag, "A")

nodes(dag)
nodes(dag) = LETTERS[6:10]
nodes(dag)
}
\seealso{\code{\link{nodes}}, \code{\link{subgraph}},
  \code{\link{arc operations}}.}
\author{Marco Scutari}
\keyword{graphs}
