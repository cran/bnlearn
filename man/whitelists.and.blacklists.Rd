\name{whitelists-blacklists}
\alias{whitelists-blacklists}
\alias{whitelists and blacklists}
\title{Whitelists and blacklists in structure learning}
\description{

  How whitelists and blacklists are used in structure learning.

}
\details{

  Whitelists and blacklists are sets of arcs, specified as a data frame or a
  matrix with two columns (optionally labelled "from" and "to") containing
  node labels; a single arc can be given as a character vector of two labels.
  Duplicated arcs are removed with a warning.

  Any arc whitelisted and blacklisted at the same time is assumed to be
  whitelisted, and is thus removed from the blacklist.

  The following are errors: node labels that are not in the data; an arc from
  a node to itself in the whitelist; whitelisted arcs that form a cycle; and,
  in conditional Gaussian networks, a whitelisted arc from a continuous node
  to a discrete node.

}
\section{Constraint-based Algorithms}{

  Constraint-based algorithms support arc whitelisting and blacklisting as
  follows:

  \itemize{

    \item Blacklisted arcs are never present in the learned graph.
    \item Arcs whitelisted in one direction only (that is,
      \eqn{A \rightarrow B}{A -> B} is whitelisted but
      \eqn{B \rightarrow A}{B -> A} is not) have the respective reverse arcs
      blacklisted, and are always present in the learned graph.
    \item Arcs whitelisted in both directions (that is, both
      \eqn{A \rightarrow B}{A -> B} and \eqn{B \rightarrow A}{B -> A} are
      whitelisted) are present in the learned graph, but their direction is set
      by the learning algorithm.

  }

  Algorithms that learn the skeleton of the network (\code{mmpc()},
  \code{si.hiton.pc()} and \code{hpc()} with \code{undirected = TRUE}, the
  default) disregard arc directions: an arc is excluded only if it is
  blacklisted in both directions, and whitelisted arcs are returned as
  undirected arcs.

}
\section{Score-based Algorithms}{

  Score-based algorithms support arc whitelisting and blacklisting as follows:

  \itemize{

    \item Blacklisted arcs are never present in the learned graph.
    \item Arcs can only be whitelisted in a single direction, and are always
      present in the learned graph; it is not possible to whitelist arcs in both
      directions.

  }

}
\section{Hybrid Algorithms}{

  Hybrid algorithms use constraint-based (or pairwise mutual information)
  algorithms in the \emph{restrict phase} and score-based algorithms in the
  \emph{maximise phase}. Hence, whitelists and blacklists are supported as
  follows:

  \itemize{

    \item Whitelists and blacklists should be specified for the algorithm used
      in the restrict phase.
    \item If the whitelist contains any undirected arc, its consistent extension
      is used instead in the maximise phase.

  }

}
\section{Pairwise Mutual Information Algorithms}{

  In algorithms that learn undirected graphs, such as ARACNE and Chow-Liu, arcs
  are treated as being whitelisted or blacklisted in both directions, even if
  only one direction is listed in the whitelist or blacklist. Again, blacklisted
  arcs are never present in the learned graph and whitelisted arcs are
  guaranteed to be present in the learned graph.

}
\section{Causal Discovery Algorithms}{

  In DirectLiNGAM, blacklisted arcs are never present in the learned graph.
  Arcs whitelisted in one direction are present with that direction; arcs
  whitelisted in both directions are present, with the direction set by the
  learning algorithm.

}
\examples{
data(learning.test)

wl = data.frame(from = "A", to = "F")
bl = data.frame(from = c("A", "B"), to = c("B", "A"))
dag = hc(learning.test, whitelist = wl, blacklist = bl)
arcs(dag)
dag$learning$whitelist
dag$learning$blacklist
}
\seealso{\code{\link{structure learning}}, \code{\link{structural.em}},
  \code{\link{tree.bayes}}, \code{\link{learn.mb}}, \code{\link{whitelist}}.}
\keyword{package}
