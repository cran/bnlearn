\name{plot.bn.strength}
\alias{plot.bn.strength}
\title{Plot arc strengths}
\description{

  Plot the distribution of the arc strengths derived from bootstrap
  resampling, Bayes factors or custom lists of networks.

}
\usage{
\method{plot}{bn.strength}(x, draw.threshold = TRUE, main,
  xlab = "arc strengths", ylab = "CDF(arc strengths)", ...)
}
\arguments{
  \item{x}{an object of class \code{bn.strength} containing probabilities,
    such as those returned by \code{boot.strength()}, \code{bf.strength()}
    and \code{custom.strength()}.}
  \item{draw.threshold}{a boolean value. If \code{TRUE}, a dashed vertical line
    is drawn at the threshold.}
  \item{main, xlab, ylab}{character strings, the main title and the axes labels.
    The default title reports the significance threshold.}
  \item{\dots}{other graphical parameters to be passed through to plotting
    functions.}
}
\details{

  The plot shows the empirical cumulative distribution function of the arc
  strengths, together with the significance threshold stored in \code{x}
  (see \code{\link{bn.strength-class}}). Arc strengths computed by
  \code{arc.strength()} are not probabilities and cannot be plotted.

}
\value{

  \code{plot()} returns \code{NULL} invisibly.

}
\examples{
data(learning.test)

start = random.graph(nodes = names(learning.test), num = 50)
netlist = lapply(start, function(net) {
  hc(learning.test, score = "bde", iss = 10, start = net) })
arcs = custom.strength(netlist, nodes = names(learning.test), cpdag = FALSE)
plot(arcs)
}
\seealso{\code{\link{boot.strength}}, \code{\link{bn.strength-class}},
  \code{\link{strength.plot}}.}
\author{Marco Scutari}
\keyword{plots}
