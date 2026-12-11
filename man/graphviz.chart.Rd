\name{graphviz.chart}
\alias{graphviz.chart}
\title{Plotting networks with parameter summaries}
\description{

  Plot a Bayesian network as a graph whose nodes are barplots representing
  the distributions of the corresponding variables. Requires the \pkg{Rgraphviz}
  package and, for discrete networks, also the \pkg{gRain} package.

}
\usage{
graphviz.chart(x, type = "barchart", layout = "dot", draw.labels = TRUE,
  grid = FALSE, scale = c(0.75, 1.1), col = "black", bg = "transparent",
  text.col = "black", bar.col = "black", strip.bg = bg, main,
  sub)
}
\arguments{
  \item{x}{an object of class \code{bn.fit}. Zero-inflated networks are not
    supported.}
  \item{type}{a character string, the type of graph used to plot the probability
    distributions in the nodes. Possible values are \code{"barchart"},
    \code{"dotplot"} and \code{"barprob"} (a barchart with parameter values
    printed over the bars).}
  \item{layout}{a character string, the layout argument that will be passed to
    \pkg{Rgraphviz}. Possible values are \code{"dot"}, \code{"neato"},
    \code{"twopi"}, \code{"circo"} and \code{"fdp"}. See the
    \pkg{Rgraphviz} documentation for details.}
  \item{draw.labels}{a boolean value, whether to print the labels of the
    parameters of each variable.}
  \item{grid}{a boolean value, whether to draw a reference grid for the
    probability distributions. If \code{grid} is \code{TRUE}, a vertical grid is
    drawn at probabilities \code{c(0, 0.25,} \code{0.50, 0.75)} for discrete
    nodes, and at zero and at regular intervals over the range of the
    regression coefficients for continuous nodes. If \code{grid} is a numeric
    vector, a vertical grid is drawn at the specified values. If \code{grid}
    is a named list, it must contain one element for each node, the set of
    grid points for that node.}
  \item{scale}{a vector of two positive numbers, used by \pkg{Rgraphviz} to
    determine the size and the aspect ratio of the nodes.}
  \item{col, bg, text.col, bar.col, strip.bg}{the colours of the node border,
    of the barchart background, of the text, of the bars and of the strip
    background. Each can be a single colour, or a vector with one colour for
    each node.}
  \item{main}{a character string, the main title of the graph. It is plotted at
    the top of the graph.}
  \item{sub}{a character string, a subtitle which is plotted at the bottom of
    the graph.}
}
\details{

  The quantities displayed in each node depend on the type of network:
  \itemize{

    \item \emph{discrete networks}: the marginal probabilities of the node,
      computed with exact inference using the \pkg{gRain} package.
    \item \emph{Gaussian networks}: the regression coefficients of the node.
    \item \emph{conditional Gaussian networks}: the marginal probabilities of
      discrete nodes and the regression coefficients of continuous nodes, both
      estimated from a random sample generated from the network. As a result,
      the plot may change slightly between different calls.

  }

}
\value{

  \code{graphviz.chart()} returns \code{NULL} invisibly.

}
\examples{
\dontrun{
modelstring = paste("[HIST|LVF][CVP|LVV][PCWP|LVV][HYP][LVV|HYP:LVF][LVF]",
  "[STKV|HYP:LVF][ERLO][HRBP|ERLO:HR][HREK|ERCA:HR][ERCA][HRSA|ERCA:HR][ANES]",
  "[APL][TPR|APL][ECO2|ACO2:VLNG][KINK][MINV|INT:VLNG][FIO2][PVS|FIO2:VALV]",
  "[SAO2|PVS:SHNT][PAP|PMB][PMB][SHNT|INT:PMB][INT][PRSS|INT:KINK:VTUB][DISC]",
  "[MVS][VMCH|MVS][VTUB|DISC:VMCH][VLNG|INT:KINK:VTUB][VALV|INT:VLNG][ACO2|VALV]",
  "[CCHL|ACO2:ANES:SAO2:TPR][HR|CCHL][CO|HR:STKV][BP|CO:TPR]", sep = "")
dag = model2network(modelstring)
fitted = bn.fit(dag, alarm, method = "bayes")

# Netica style.
graphviz.chart(fitted, grid = TRUE, bg = "beige", bar.col = "black")
# HUGIN style.
graphviz.chart(fitted, type = "barprob", grid = TRUE, bar.col = "green",
  strip.bg = "lightyellow")
# GeNIe style.
graphviz.chart(fitted, col = "darkblue", bg = "azure", bar.col = "darkblue")
# personal favourites.
graphviz.chart(fitted, type = "barprob", grid = TRUE, bar.col = "darkgreen",
  strip.bg = "lightskyblue")
graphviz.chart(fitted, type = "barprob", grid = TRUE, bar.col = "gold",
  strip.bg = "lightskyblue")
# dot-plot version.
graphviz.chart(fitted, type = "dotplot")
}
}
\seealso{\code{\link{graphviz.plot}}, \code{\link{bn.fit plots}}.}
\author{Marco Scutari}
\keyword{plots}
\keyword{interfaces to other packages}
