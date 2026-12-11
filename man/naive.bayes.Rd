\name{naive.bayes}
\alias{naive.bayes}
\alias{tree.bayes}
\alias{predict.bn.naive}
\alias{predict.bn.tan}
\title{Naive Bayes classifiers}
\description{

  Create, fit and perform predictions with naive Bayes and Tree-Augmented
  naive Bayes (TAN) classifiers.

}
\usage{
naive.bayes(x, training, explanatory)
\method{predict}{bn.naive}(object, data, prior, ..., prob = FALSE,
  debug = FALSE)

tree.bayes(x, training, explanatory, whitelist, blacklist,
  mi, root, debug = FALSE)
\method{predict}{bn.tan}(object, data, prior, ..., prob = FALSE, debug = FALSE)
}
\arguments{
  \item{training}{a character string, the label of the training variable.}
  \item{explanatory}{a vector of character strings, the labels of the
    explanatory variables. The default is to use all the variables in \code{x}
    other than \code{training}.}
  \item{object}{an object of class \code{bn.fit} obtained by fitting a
    \code{bn.naive} or \code{bn.tan} network.}
  \item{x, data}{a data frame containing the variables in the model, which
    must all be factors. Missing values are allowed in \code{x} but not in
    \code{data}.}
  \item{prior}{a numeric vector, the prior distribution for the training
    variable. It is automatically normalised if not already so. The default
    prior is the probability distribution of the training variable in
    \code{object}.}
  \item{whitelist}{a data frame with two columns (optionally labelled "from"
    and "to"), containing a set of arcs to be included in the graph.}
  \item{blacklist}{a data frame with two columns (optionally labelled "from"
    and "to"), containing a set of arcs not to be included in the graph.}
  \item{mi}{a character string, the estimator used for the mutual information
    coefficients for the Chow-Liu algorithm in TAN. The only possible value is
    \code{"mi"} (discrete mutual information).}
  \item{root}{a character string, the label of the explanatory variable to be
    used as the root of the tree in the TAN classifier. The default is the
    first explanatory variable.}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
  \item{prob}{a boolean value. If \code{TRUE}, the posterior probabilities used
    for prediction are attached to the predicted values as an attribute called
    \code{prob}, a matrix with one row for each level of the training variable
    and one column for each observation.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  The \code{naive.bayes()} function creates the star-shaped Bayesian network
  form of a naive Bayes classifier; the training variable (the one holding the
  group each observation belongs to) is at the centre of the star, and it has
  an outgoing arc for each explanatory variable.

  \code{tree.bayes()} adds to that structure the tree spanning the explanatory
  variables that has the largest mutual information conditional on the
  training variable, with its arcs directed away from \code{root}.

  \code{predict()} performs a supervised classification of the observations by
  assigning them to the group with the maximum posterior probability.
  \code{data} only needs to contain the explanatory variables.

}
\note{

  Ties in prediction are broken using \emph{Bayesian tie breaking}, that is,
  sampling at random from the tied values. Therefore, setting the random seed
  is required to get reproducible results.

  \code{tree.bayes()} supports whitelisting and blacklisting arcs but not their
  directions. Moreover, it is not possible to whitelist or blacklist arcs
  incident on \code{training}.

  See \code{\link{network classifiers}} for a complete list of network
  classifiers with the respective references.

}
\value{

  \code{naive.bayes()} returns an object of class \code{c("bn.naive", "bn")},
  which behaves like a normal \code{bn} object unless passed to
  \code{predict()}. \code{tree.bayes()} returns an object of class
  \code{c("bn.tan", "bn")}, which again behaves like a normal \code{bn} object
  unless passed to \code{predict()}. Both are returned invisibly.

  \code{predict()} returns a factor with the same levels as the \code{training}
  variable from \code{data}. If \code{prob = TRUE}, the posterior probabilities
  used for prediction are attached to the predicted values as an attribute
  called \code{prob}.

}
\references{

  Borgelt C, Steinbrecher M, Kruse R (2009). \emph{Graphical Models:
    Representations for Learning, Reasoning and Data Mining}. Wiley, 2nd
    edition.

  Friedman N, Geiger D, Goldszmidt M (1997). "Bayesian Network Classifiers."
    \emph{Machine Learning}, \strong{29}(2--3):131--163.

}
\examples{
data(learning.test)

tan = tree.bayes(learning.test, "A")
fitted = bn.fit(tan, learning.test, method = "bayes")
pred = predict(fitted, learning.test)
table(pred, learning.test[, "A"])

# this is an out-of-sample prediction, from a training set to a separate
# test set.
training.set = learning.test[1:4000, ]
test.set = learning.test[4001:5000, ]
bn = naive.bayes(training.set, "A")
fitted = bn.fit(bn, training.set)
pred = predict(fitted, test.set)
table(pred, test.set[, "A"])
}
\author{Marco Scutari}
\seealso{\code{\link{network classifiers}}, \code{\link{bn.cv}}.}
\keyword{structure learning}
\keyword{classifiers}
