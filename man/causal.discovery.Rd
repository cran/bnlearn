\name{causal discovery algorithms}
\alias{causal discovery algorithms}
\alias{direct.lingam}
\title{Causal discovery algorithms}
\description{

  Learn the structure of a (causal) Bayesian network from continuous data with
  DirectLiNGAM, assuming linear relationships and non-Gaussian noise.

}
\usage{
direct.lingam(x, cluster, whitelist, blacklist, mi, maximize = "alasso",
  maximize.args = list(), debug = FALSE)
}
\arguments{
  \item{x}{a data frame containing the variables in the model, which must all
    be continuous. Missing values are not allowed.}
  \item{cluster}{an optional cluster object from package \pkg{parallel}. If
    specified, debugging output is disabled.}
  \item{whitelist}{a data frame with two columns (optionally labelled "from" and
    "to"), containing a set of arcs to be included in the graph.}
  \item{blacklist}{a data frame with two columns (optionally labelled "from" and
    "to"), containing a set of arcs not to be included in the graph.}
  \item{mi}{a character string, the label of the mutual information measure
    used to identify the causal ordering of the nodes. Possible values are
    \code{"pwling"} (the pairwise likelihood ratio approximation, the default)
    and \code{"gkernel"} (the Gaussian kernel estimator).}
  \item{maximize}{a character string, the label of the method used to identify
    the parents of each node given the causal ordering. The only possible
    value is \code{"alasso"} (adaptive LASSO).}
  \item{maximize.args}{a list of arguments to be passed to the method
    specified by \code{maximize}. See below for details.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  DirectLiNGAM learns the network structure in two steps. First, it finds the
  causal ordering of the nodes by repeatedly selecting the node that is least
  dependent on the residuals of the others, as measured by \code{mi}. Then it
  identifies the parents of each node among those that precede it in the
  ordering, using the method specified by \code{maximize}. Whitelisted and
  blacklisted arcs constrain both steps.

  The \code{"alasso"} method requires the \pkg{glmnet} package and has the
  following optional arguments:
  \itemize{
    \item \code{gamma}: a positive number, the exponent of the weights used in
      the adaptive LASSO. The default value is \code{1}.
    \item \code{lambda.min.ratio} and \code{pmax}: identical to the arguments
      of the same names in \code{glmnet()}. \code{lambda.min.ratio} has the
      same default value; the default value of \code{pmax} is no limit.
    \item \code{k}: the coefficient of the penalised likelihood score used to
      choose the optimal shrinkage in both ridge and LASSO models in the
      adaptive LASSO. The default value is the BIC penalty,
      \code{log(nrow(x)) / 2}.
  }

}
\note{

  See \code{\link{structure learning}} for a complete list of structure learning
  algorithms with the respective references.

}
\value{

  An object of class \code{bn}. See \code{\link{bn-class}} for details. The
  causal ordering of the nodes is stored in the \code{learning$ordering}
  element.

}
\examples{
\dontrun{
# simulate from a linear model with non-Gaussian noise.
n = 500
data = data.frame(A = runif(n))
data$B = data$A + runif(n)
data$C = data$B + runif(n)

dag = direct.lingam(data)
dag
dag$learning$ordering
}}
\author{Marco Scutari}
\seealso{\code{\link{pairwise mutual information algorithms}},
  \code{\link{score-based algorithms}},
  \code{\link{constraint-based algorithms}}, \code{\link{hybrid algorithms}},
  \code{\link{whitelists and blacklists}}.}
\keyword{structure learning}
\keyword{causality}
