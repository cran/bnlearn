\name{bn.fit plots}
\alias{bn.fit plots}
\alias{bn.fit.qqplot}
\alias{bn.fit.xyplot}
\alias{bn.fit.histogram}
\alias{bn.fit.barchart}
\alias{bn.fit.dotplot}
\title{Plot fitted Bayesian networks}
\description{

  Plot functions for the \code{bn.fit}, \code{bn.fit.dnode},
  \code{bn.fit.onode}, \code{bn.fit.gnode} and \code{bn.fit.cgnode} classes,
  based on the \pkg{lattice} package.

}
\usage{
## for Gaussian Bayesian networks, Gaussian and conditional Gaussian nodes.
bn.fit.qqplot(fitted, xlab = "Theoretical Quantiles",
  ylab = "Sample Quantiles", main, ...)
bn.fit.histogram(fitted, density = TRUE, xlab = "Residuals",
  ylab = ifelse(density, "Density", ""), main, ...)
bn.fit.xyplot(fitted, xlab = "Fitted values", ylab = "Residuals", main, ...)
## for discrete (multinomial and ordinal) nodes.
bn.fit.barchart(fitted, xlab = "Probabilities", ylab = "Levels", main, ...)
bn.fit.dotplot(fitted, xlab = "Probabilities", ylab = "Levels", main, ...)
}
\arguments{
  \item{fitted}{an object of class \code{bn.fit}, \code{bn.fit.gnode} or
    \code{bn.fit.cgnode} (for \code{bn.fit.qqplot()}, \code{bn.fit.histogram()}
    and \code{bn.fit.xyplot()}) or an object of class \code{bn.fit.dnode} or
    \code{bn.fit.onode} (for \code{bn.fit.barchart()} and
    \code{bn.fit.dotplot()}).}
  \item{xlab, ylab, main}{the label of the x axis, of the y axis, and the plot
    title.}
  \item{density}{a boolean value. If \code{TRUE}, the histogram is plotted on
    the density scale and shows the matching normal density. If \code{FALSE},
    the histogram shows the percentage of residuals in each bin.}
  \item{\dots}{additional arguments to be passed to \pkg{lattice} functions.}
}
\details{

  \code{bn.fit.qqplot()} draws a quantile-quantile plot of the residuals.

  \code{bn.fit.histogram()} draws a histogram of the residuals, on either the
    density or the percentage scale.

  \code{bn.fit.xyplot()} plots the residuals versus the fitted values.

  \code{bn.fit.barchart()} and \code{bn.fit.dotplot()} plot the probabilities
    in the conditional probability table associated with a single node, with
    one panel for each configuration of its parents.

  \code{bn.fit.qqplot()}, \code{bn.fit.histogram()} and \code{bn.fit.xyplot()}
  draw one panel for each node if \code{fitted} is a Gaussian Bayesian network.
  If \code{fitted} is a conditional Gaussian node, they draw one panel for each
  configuration of its discrete parents.

}
\value{

  All functions print the plot and return \code{NULL} invisibly.

}
\note{

  \code{bn.fit.qqplot()}, \code{bn.fit.histogram()} and \code{bn.fit.xyplot()}
  require \code{fitted} to contain the residuals (and, for
  \code{bn.fit.xyplot()}, the fitted values) of the nodes: the network must
  have been fitted by \code{\link{bn.fit}} with \code{keep.fitted = TRUE}.
  Networks created with \code{\link{custom.fit}} contain them only if they
  were supplied.

  Discrete and conditional Gaussian networks cannot be plotted as a whole: only
  their individual nodes can. Zero-inflated networks are not supported.

}
\seealso{
  \code{\link{bn.fit}}, \code{\link{bn.fit-class}},
  \code{\link{bn.fit utilities}}, \code{\link{graphviz.chart}}.
}
\examples{
\dontrun{
data(gaussian.test)
dag = model2network("[A][B][E][G][C|A:B][D|B][F|A:D:E:G]")
fitted = bn.fit(dag, gaussian.test)

# all the nodes in the network.
bn.fit.qqplot(fitted)
bn.fit.histogram(fitted)
bn.fit.xyplot(fitted)
# a single node.
bn.fit.qqplot(fitted$F)

data(learning.test)
dag = model2network("[A][C][F][B|A][D|A:C][E|B:F]")
fitted = bn.fit(dag, learning.test)

bn.fit.barchart(fitted$D)
bn.fit.dotplot(fitted$D)
}}
\author{Marco Scutari}
\keyword{interfaces to other packages}
\keyword{plots}
