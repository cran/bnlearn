\name{cpdag}
\alias{cpdag}
\alias{cextend}
\alias{cextend.all}
\alias{moral}
\alias{colliders}
\alias{shielded.colliders}
\alias{unshielded.colliders}
\alias{vstructs}
\title{Equivalence classes, moral graphs and consistent extensions}
\description{

  Find the equivalence class and the v-structures of a Bayesian network,
  construct its moral graph, or create a consistent extension of an
  equivalence class.

}
\usage{
cpdag(x, wlbl = FALSE, debug = FALSE)
cextend(x, strict = TRUE, debug = FALSE)
moral(x, debug = FALSE)

cextend.all(x, debug = FALSE)

colliders(x, arcs = FALSE, debug = FALSE)
shielded.colliders(x, arcs = FALSE, debug = FALSE)
unshielded.colliders(x, arcs = FALSE, debug = FALSE)
vstructs(x, arcs = FALSE, debug = FALSE)
}
\arguments{
  \item{x}{an object of class \code{bn} or \code{bn.fit} (with the exception of
    \code{cextend()} and \cr \code{cextend.all()}, which only accept objects of
    class \code{bn}).}
  \item{arcs}{a boolean value. If \code{TRUE}, the arcs that are part of at
    least one v-structure are returned instead of the v-structures themselves.}
  \item{wlbl}{a boolean value. If \code{TRUE}, arcs whose directions have been
    fixed by a whitelist or a blacklist are preserved when constructing the
    CPDAG. The network must then contain all the whitelisted arcs and none of
    the blacklisted arcs.}
  \item{strict}{a boolean value. If no consistent extension is possible and
    \code{strict} is \code{TRUE}, an error is generated. Otherwise, a partially
    extended graph is returned with a warning.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  Note that arcs whose directions are dictated by the parametric assumptions of
  the network are preserved as directed arcs in \code{cpdag()}. This means that,
  in a conditional Gaussian network, arcs from discrete nodes to continuous
  nodes will be treated as whitelisted in their only valid direction.

  \code{cextend.all()} returns all possible consistent extensions of a CPDAG,
  whereas \code{cextend()} returns only one. \code{cextend.all()} also accepts a
  PDAG or an MPDAG (a partially directed graph carrying background knowledge, in
  which some directed arcs are not compelled), in which case it enumerates the
  consistent extensions that agree with the given arc directions; it stops with
  an error if no such extension exists. \code{cextend.all()} requires the
  \pkg{igraph} package.

  A collider is a node \code{Z} with two incoming arcs \code{X -> Z <- Y}. It
  is shielded if \code{X} and \code{Y} are connected by an arc and unshielded
  otherwise; unshielded colliders are also known as v-structures.
  \code{colliders()} returns both kinds, \code{shielded.colliders()} and
  \code{unshielded.colliders()} one each, and \code{vstructs()} is the same as
  \code{unshielded.colliders()}.

  \code{cpdag()} returns an error if the network contains cycles.
  \code{cextend()} and \code{cextend.all()} return a warning if \code{x} is a
  skeleton, that is, if it was learned without attempting to learn arc
  directions.

}
\value{

  \code{cpdag()} returns an object of class \code{bn}, representing the
  equivalence class. \code{moral()} on the other hand returns the moral graph,
  an undirected graph. See \code{\link{bn-class}} for details.

  \code{cextend()} returns an object of class \code{bn}, representing a DAG that
  is the consistent extension of \code{x}.

  \code{cextend.all()} returns \code{x} itself if it contains no undirected
  arcs, and a list of objects of class \code{bn} otherwise.

  \code{vstructs()}, \code{colliders()}, \code{shielded.colliders()} and
  \code{unshielded.colliders()} return a matrix with three columns (\code{X},
  \code{Z} and \code{Y}, with the collider in the middle) or with two columns
  (\code{from} and \code{to}, the arcs that are part of the colliders),
  according to the value of the \code{arcs} argument.

}
\references{

  Dor D, Tarsi M (1992). \emph{A Simple Algorithm to Construct a Consistent
    Extension of a Partially Oriented Graph}. Technical Report R-185, UCLA,
    Cognitive Systems Laboratory.

  Koller D, Friedman N (2009). \emph{Probabilistic Graphical Models: Principles
    and Techniques}. MIT Press.

  Pearl J (2009). \emph{Causality: Models, Reasoning and Inference}. Cambridge
    University Press, 2nd edition.

  Andersson SA, Madigan D, Perlman MD (1997). "A Characterization of Markov
    Equivalence Classes for Acyclic Digraphs." \emph{The Annals of Statistics},
    \strong{25}(2):505--541.

  Wienobst M, Luttermann M, Bannach M, Liskiewicz M (2023). "Efficient
    Enumeration of Markov Equivalent DAGs." \emph{Proceedings of the 37th AAAI
    Conference on Artificial Intelligence}, 12313--12320.

}
\examples{
data(learning.test)
dag = hc(learning.test)
cpdag(dag)
vstructs(dag)
moral(dag)
# one consistent extension of the equivalence class, then all of them.
cextend(cpdag(dag))
\dontrun{cextend.all(cpdag(dag))}
}
\seealso{\code{\link{count.graphs}}, \code{\link{compare}}.}
\author{Marco Scutari}
\keyword{graphs}
\keyword{structure learning}
