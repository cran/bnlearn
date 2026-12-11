\name{compare}
\alias{compare}
\alias{all.equal.bn}
\alias{all.equal.bn.fit}
\alias{shd}
\alias{sid}
\alias{hamming}
\alias{graphviz.compare}
\title{Compare two or more different Bayesian networks}
\description{

  Compare two different Bayesian networks; compute their Structural Hamming
  Distance (SHD), their Hamming distance or their Structural Intervention
  Distance (SID); or graphically compare them by plotting them side by side.

}
\usage{
compare(target, current, arcs = FALSE)
\method{all.equal}{bn}(target, current, ...)
\method{all.equal}{bn.fit}(target, current, ...,
  tolerance = sqrt(.Machine$double.eps))

sid(learned, true, debug = FALSE)
shd(learned, true, wlbl = FALSE, cpdag = TRUE, debug = FALSE)
hamming(learned, true, debug = FALSE)

graphviz.compare(x, ..., groups, layout = "dot", shape = "rectangle",
  fontsize = 12, main, sub, diff = "from-first",
  diff.args = list())
}
\arguments{
  \item{target, learned}{an object of class \code{bn}; or an object of class
    \code{bn.fit} for the corresponding \cr \code{all.equal()} method.}
  \item{current, true}{another object of the same class.}
  \item{\dots}{extra arguments from the generic method (for \code{all.equal()},
    currently ignored); or a set of one or more objects of class \code{bn},
    \code{bn.fit} or \code{scm} (for \cr \code{graphviz.compare()}).}
  \item{tolerance}{a positive number, the numerical tolerance used to compare
    the parameters of fitted networks.}
  \item{wlbl}{a boolean value. If \code{TRUE}, arcs whose directions have been
    fixed by a whitelist or a blacklist are preserved when constructing the
    CPDAGs of \code{learned} and \code{true}. Only used if \code{cpdag} is
    \code{TRUE}.}
  \item{cpdag}{a boolean value. If \code{TRUE}, the (CPDAG of the) equivalence
    class is used instead of the network structures themselves, which is
    more appropriate if either was learned from data.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{arcs}{a boolean value. See below.}
  \item{x}{an object of class \code{bn}, \code{bn.fit} or \code{scm}.}
  \item{groups}{a list of character vectors, each containing the labels of a
    group of nodes that should be plotted close to each other.}
  \item{layout}{a character string, the layout argument that will be passed to
    \pkg{Rgraphviz}. Possible values are \code{"dot"}, \code{"neato"},
    \code{"twopi"}, \code{"circo"} and \code{"fdp"}. See the
    \pkg{Rgraphviz} documentation for details.}
  \item{shape}{a character string, the shape of the nodes. Can be
    \code{"circle"}, \code{"ellipse"} or \code{"rectangle"}.}
  \item{fontsize}{a positive number, the font size for the node labels.}
  \item{main}{a vector of character strings, one for each network. They
    are plotted at the top of the corresponding figure(s).}
  \item{sub}{a vector of character strings, the subtitles that are plotted at
    the bottom of the corresponding figure(s).}
  \item{diff}{a character string, the label of the method used to compare and
    format the figure(s) created by \code{graphviz.compare()}. The default value
    is \code{"from-first"}. See below for details.}
  \item{diff.args}{a list of optional arguments to control the formatting of
    the figure(s) created by \code{graphviz.compare()}. See below for details.}
}
\details{

  \code{graphviz.compare()} can visualise differences between graphs in various
  ways depending on the value of the \code{diff} and \code{diff.args} arguments:
  \itemize{

    \item \code{"none"}: differences are not highlighted.
    \item \code{"from-first"}: the first \code{bn} object, \code{x}, is taken as
    the reference network. All the other networks passed via the \code{\dots}
    argument are compared to that first network and their true positive, false
    positive and false negative arcs are highlighted. Colours, line types and
    line widths for each category of arcs can be specified as the elements of a
    list via the \code{diff.args} argument, with names \code{tp.col},
    \code{tp.lty}, \code{tp.lwd}, \code{fp.col}, \code{fp.lty}, \code{fp.lwd},
    \code{fn.col}, \code{fn.lty}, \code{fn.lwd}. By default, true positive
    arcs are black and solid, false positive arcs are red and solid, and false
    negative arcs are blue and dashed. In addition, it is possible not to plot
    the reference network at all by setting \code{show.first} to \code{FALSE}.

  }

  Regardless of the visualisation, the nodes are arranged in the same positions
  across all networks to make comparison easier.

  \code{compare()} matches directed arcs in both presence and direction, and
  undirected arcs only with other undirected arcs. Hence an arc that has
  different directions in \code{target} and \code{current} counts as both a
  false positive and a false negative.

  \code{shd()} computes the Structural Hamming Distance (SHD). Note that SHD, as
  defined in the reference, is defined on CPDAGs; therefore \code{cpdag()} is
  called on both \code{learned} and \code{true} before computing the distance
  unless \code{cpdag} is set to \code{FALSE}, in which case \code{shd()}
  returns the same value as \code{hamming()}.

  \code{hamming()} computes the Hamming distance between \code{learned} and
  \code{true} as they are. It counts the pairs of nodes that are connected
  differently in the two graphs, taking arc directions into account: a reversed
  arc counts as one difference.

  \code{sid()} computes the Structural Intervention Distance (SID) between
  two DAGs, between a CPDAG and a DAG, between a DAG and a CPDAG, or between
  two CPDAGs. CPDAGs are replaced by the DAGs in the equivalence classes they
  represent, which requires the \pkg{igraph} package. Other partially directed
  graphs are not supported.

  All functions except \code{graphviz.compare()} require the two networks to
  have the same node set.

}
\value{

  \code{compare()} returns a list containing the number of true positives
  (\code{tp}, the number of arcs in \code{current} also present in
  \code{target}), of false positives (\code{fp}, the number of arcs in
  \code{current} not present in \code{target}) and of false negatives
  (\code{fn}, the number of arcs not in \code{current} but present in
  \code{target}) if \code{arcs} is \code{FALSE}; or the corresponding arc sets
  if \code{arcs} is \code{TRUE}.

  \code{all.equal()} returns either \code{TRUE} or a character string describing
  the differences between \code{target} and \code{current}. For fitted
  networks, both the network structures and the parameters are compared.

  \code{shd()} and \code{hamming()} return a non-negative integer.

  \code{sid()} returns a vector of non-negative integers, one for each
  pair of DAGs in the equivalence classes of \code{learned} and \code{true}
  (a single number if both are DAGs). Its \code{bounds} attribute contains the
  smallest and the largest of those numbers.

  \code{graphviz.compare()} plots one or more figures and invisibly returns a
  list containing the \code{graph} objects generated from the networks that were
  passed as arguments (in the same order). They can be further modified using
  the \pkg{graph} and \pkg{Rgraphviz} packages. Unlike the other functions,
  \code{graphviz.compare()} accepts networks with different node sets as long
  as they overlap.

}
\examples{
e1 = model2network("[A][B][C|A:B][D|B][E|C][F|A:E]")
e2 = model2network("[A][B][C|A:B][D|B][E|C:F][F|A]")
shd(e2, e1, debug = TRUE)
hamming(e2, e1)
sid(e2, e1, debug = TRUE)
unlist(compare(e1,e2))
compare(target = e1, current = e2, arcs = TRUE)
\dontrun{graphviz.compare(e1, e2, diff = "none")}
}
\references{

  Tsamardinos I, Brown LE, Aliferis CF (2006). "The Max-Min Hill-Climbing
    Bayesian Network Structure Learning Algorithm." \emph{Machine Learning},
    \strong{65}(1):31--78.

  Peters J, Buhlmann P (2015). "Structural Intervention Distance for Evaluating
    Causal Graphs." \emph{Neural Computation}, \strong{27}(3):771--799.

}
\seealso{\code{\link{cpdag}}, \code{\link{graphviz.plot}}.}
\author{Marco Scutari}
\keyword{graphs}
\keyword{plots}
\keyword{interfaces to other packages}
