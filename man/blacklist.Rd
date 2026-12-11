\name{utilities for whitelists and blacklists}
\alias{whitelist}
\alias{blacklist}
\alias{ordering2blacklist}
\alias{tiers2blacklist}
\alias{set2blacklist}
\title{Get or create whitelists and blacklists}
\description{

  Extract whitelists and blacklists from an object of class \code{bn}, or create
  them for use in structure learning.

}
\usage{
whitelist(x)
blacklist(x)

ordering2blacklist(nodes)
tiers2blacklist(tiers)
set2blacklist(set)
}
\arguments{
  \item{x}{an object of class \code{bn}.}
  \item{nodes}{a vector of character strings, the labels of the nodes; or an
    object of class \code{bn} or \code{bn.fit}, which must be a completely
    directed graph.}
  \item{set}{a vector of character strings, the labels of the nodes.}
  \item{tiers}{a vector of character strings or a list of character vectors,
    see below. Each node label can appear only once.}
}
\details{

  \code{ordering2blacklist()} takes a vector of character strings (the labels
  of the nodes), which specifies a complete node ordering; or an object of
  class \code{bn} or \code{bn.fit}, in which case the node ordering is derived
  from the graph. In both cases, \code{ordering2blacklist()} returns a
  blacklist containing all the possible arcs that violate the specified node
  ordering.

  \code{tiers2blacklist()} takes (again) a vector of character strings (the
  labels of the nodes), which specifies a complete node ordering, or a list of
  character vectors, which specifies a partial node ordering. In the latter
  case, all arcs going from a node in one list element (sometimes known as
  a \emph{tier}) to a node in previous elements are blacklisted. Arcs between
  nodes in the same element are not blacklisted.

  \code{set2blacklist()} creates a blacklist containing all the arcs between any
  two of the nodes whose labels are passed as the argument \code{set}. The
  blacklist is empty if \code{set} contains fewer than two nodes.

}
\note{

  \code{blacklist()} returns the blacklist that was actually used to learn
  \code{x}, which may contain more arcs than the blacklist passed to the
  learning algorithm. For instance, it includes the reverse of each arc that
  is whitelisted in a single direction. See
  \code{\link{whitelists and blacklists}} for details.

}
\value{

  \code{whitelist()} and \code{blacklist()} return a two-column matrix of
  character strings, whose columns are labelled \code{from} and \code{to}, if a
  whitelist or a blacklist has been used to learn the \code{bn} object passed as
  their argument; and an empty matrix with the same columns otherwise. Functions
  that modify the arcs of the network (such as \code{set.arc()},
  \code{drop.arc()}, \code{reverse.arc()}, \code{set.edge()},
  \code{drop.edge()}, \code{arcs<-}, \code{amat<-}, \code{parents<-} and
  \code{children<-}) remove from the whitelist the arcs they drop, and from the
  blacklist the arcs they add.

  \code{ordering2blacklist()}, \code{tiers2blacklist()} and
  \code{set2blacklist()} return a sanitised \code{blacklist} (a two-column
  matrix, whose columns are labelled \code{from} and \code{to}).

}
\examples{
tiers2blacklist(list(LETTERS[1:3], LETTERS[4:6]))
set2blacklist(LETTERS[1:3])
ordering2blacklist(LETTERS[1:6])
# the node ordering can also be taken from a network.
ordering2blacklist(model2network("[A][B|A][C|B]"))

# extract the whitelist and the blacklist used to learn a network.
data(learning.test)
dag = hc(learning.test, whitelist = data.frame(from = "A", to = "F"),
        blacklist = data.frame(from = "C", to = "A"))
whitelist(dag)
blacklist(dag)
}
\seealso{\code{\link{whitelists and blacklists}},
  \code{\link{structure learning}}, \code{\link{node.ordering}},
  \code{\link{arc operations}}.}
\author{Marco Scutari}
\keyword{convenience functions}
\keyword{structure learning}
