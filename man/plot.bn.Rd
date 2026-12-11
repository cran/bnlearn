\name{plot.bn}
\alias{plot.bn}
\title{Plot a Bayesian network}
\description{

  Plot the graph associated with a small Bayesian network.

}
\usage{
\method{plot}{bn}(x, ylim = c(0, 600), xlim = ylim, radius = 250,
  arrow = 35, highlight, color = "red", ...)
}
\arguments{
  \item{x}{an object of class \code{bn}.}
  \item{ylim}{a numeric vector with two components, the range of the
    y-axis.}
  \item{xlim}{a numeric vector with two components, the range of the
    x-axis.}
  \item{radius}{a numeric value, the radius of the nodes.}
  \item{arrow}{a numeric value, the length of the arrowheads.}
  \item{highlight}{a vector of character strings, the labels of the nodes to
    be highlighted. If a single node is given, the arcs incident on it are
    highlighted as well; if two or more nodes are given, the arcs between
    them are.}
  \item{color}{an integer or character string, the highlight colour. It is
    only used if \code{highlight} is specified.}
  \item{\dots}{other graphical parameters to be passed through to plotting
    functions.}
}
\details{

  Nodes are laid out on a circle, in the order in which they appear in
  \code{x}. Undirected arcs are drawn without arrowheads. The labels of the
  highlighted nodes are underlined.

}
\note{
  The following arguments are always overridden, with a warning:
  \itemize{
    \item \code{axes} is set to \code{FALSE}.
    \item \code{xlab} is set to an empty string.
    \item \code{ylab} is set to an empty string.
    \item \code{type} is set to \code{"n"}.
  }
}
\value{

  \code{plot()} returns \code{NULL} invisibly.

}
\examples{
data(learning.test)
cpdag = pc.stable(learning.test)

plot(cpdag)

## highlight node B and related arcs.
plot(cpdag, highlight = "B")
## highlight B and its Markov blanket.
plot(cpdag, highlight = c("B", mb(cpdag, "B")))

## a more compact plot.
par(oma = rep(0, 4), mar = rep(0, 4), mai = rep(0, 4),
  plt = c(0.06, 0.94, 0.12, 0.88))
plot(cpdag)
}
\seealso{\code{\link{graphviz.plot}}, \code{\link{bn.fit plots}}.}
\author{Marco Scutari}
\keyword{plots}
