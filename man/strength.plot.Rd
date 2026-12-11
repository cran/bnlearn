\name{strength.plot}
\alias{strength.plot}
\title{Arc strength plot}
\description{

  Plot a Bayesian network and format its arcs according to the strength of the
  dependencies they represent. Requires the \pkg{Rgraphviz} package.

}
\usage{
strength.plot(x, strength, threshold, cutpoints, highlight, groups,
  layout = "dot", shape = "rectangle", fontsize = 12, main, sub,
  render = TRUE, debug = FALSE)
}
\arguments{
  \item{x}{an object of class \code{bn}.}
  \item{strength}{an object of class \code{bn.strength} containing the
    strengths of (at least) all the arcs in \code{x}.}
  \item{threshold}{a numeric value. See below.}
  \item{cutpoints}{an array of numeric values. See below.}
  \item{highlight}{a list, see \code{\link{graphviz.plot}} for details.}
  \item{groups}{a list of character vectors, each containing the labels of a
    group of nodes that should be plotted close to each other.}
  \item{layout}{a character string, the layout argument that will be passed to
    \pkg{Rgraphviz}. Possible values are \code{"dot"}, \code{"neato"},
    \code{"twopi"}, \code{"circo"} and \code{"fdp"}. See the
    \pkg{Rgraphviz} documentation for details.}
  \item{shape}{a character string, the shape of the nodes. Can be
    \code{"circle"}, \code{"ellipse"} or \code{"rectangle"}.}
  \item{fontsize}{a positive number, the font size for the node labels.}
  \item{main}{a character string, the main title of the graph. It is plotted at
    the top of the graph.}
  \item{sub}{a character string, a subtitle which is plotted at the bottom of
    the graph.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{render}{a boolean value. If \code{TRUE}, \code{strength.plot()} actually
    draws the figure in addition to returning the corresponding \code{graph}
    object. If \code{FALSE}, no figure is produced.}
}
\details{

  The \code{threshold} argument is used to determine which arcs are supported
  strongly enough by the data to be deemed significant:
  \itemize{
    \item If arc strengths have been computed using conditional independence
      tests, any strength coefficient (which is the p-value of the test) less
      than or equal to the threshold is considered significant.
    \item If arc strengths have been computed using network scores, any strength
      coefficient (which is the increase/decrease of the network score caused by
      the removal of the arc) less than the threshold is considered
      significant.
    \item If arc strengths have been computed using bootstrap or using Bayes
      factors, any strength coefficient (which can be interpreted as a
      probability for inclusion) greater than or equal to the threshold is
      considered significant.
  }
  The default value is the value of the \code{threshold} attribute of the
  \code{bn.strength} object passed via the \code{strength} argument; or the
  threshold stored in \code{x}, if \code{x} was created by
  \code{averaged.network()}.

  Non-significant arcs are plotted as dashed lines.

  The \code{cutpoints} argument is an array of numeric values used to divide
  the range of strength coefficients into intervals. The interval each strength
  coefficient falls into determines the line width of the corresponding arc in
  the plot. The default intervals are delimited by

    \code{  unique(c(0, threshold/c(10, 5, 2, 1.5, 1), 1))}

  if the coefficients are computed from conditional independence tests, by

    \code{  unique(c(0, (1 - threshold)/c(10, 5, 2, 1.5, 1), 1))}

  (applied to one minus the strength) for bootstrap and Bayes factor
  estimates, or by the threshold and the quantiles

    \code{  quantile(s[s < threshold], 1 - c(0.50, 0.75, 0.90, 0.95, 1))}

  of the significant differences if network scores are used. Cutpoints
  specified by the user are extended to cover all the strengths, if needed.

}
\value{

  \code{strength.plot()} invisibly returns the \code{graphNEL} object produced
  from \code{x}. It can be further modified using the commands present in the
  \pkg{graph} and \pkg{Rgraphviz} packages, and it contains the arc strengths
  in the edge weight attribute.

}
\examples{
\dontrun{
data(learning.test)
# plot the network learned by hc().
dag = hc(learning.test)
strength = arc.strength(dag, learning.test, criterion = "x2")
strength.plot(dag, strength)
# add another (non-significant) arc and plot the network again.
dag = set.arc(dag, "A", "C")
strength = arc.strength(dag, learning.test, criterion = "x2")
strength.plot(dag, strength)
}
}
\seealso{\code{\link{arc.strength}}, \code{\link{boot.strength}},
  \code{\link{bn.strength-class}}, \code{\link{plot.bn.strength}},
  \code{\link{graphviz.plot}}.}
\author{Marco Scutari}
\keyword{plots}
\keyword{interfaces to other packages}
