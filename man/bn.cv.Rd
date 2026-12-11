\name{bn.cv}
\alias{bn.cv}
\alias{plot.bn.kcv}
\alias{plot.bn.kcv.list}
\alias{loss}
\title{Cross-validation for Bayesian networks}
\description{

  Perform a k-fold or hold-out cross-validation for a learning algorithm or a
  fixed network structure.

}
\usage{
bn.cv(data, bn, loss, ..., algorithm.args = list(),
  loss.args = list(), fit, fit.args = list(), method = "k-fold",
  cluster, debug = FALSE)

\method{plot}{bn.kcv}(x, ..., main, xlab, ylab, connect = FALSE)
\method{plot}{bn.kcv.list}(x, ..., main, xlab, ylab, connect = FALSE)

loss(x)
}
\arguments{
  \item{data}{a data frame containing the variables in the model. Missing
    values are allowed.}
  \item{bn}{either a character string (the label of the learning algorithm to
    be applied to the training data in each iteration) or an object of class
    \code{bn} (a fixed network structure). In the latter case, a partially
    directed graph is replaced with one of its consistent extensions.}
  \item{loss}{a character string, the label of a loss function. If none is
    specified, the default loss function is the \emph{Exact Classification
    Error} for Bayesian network classifiers; otherwise, the
    \emph{Log-Likelihood Loss} for both discrete and continuous data sets.
    See below for additional details.}
  \item{algorithm.args}{a list of arguments to be passed to the learning
    algorithm.}
  \item{loss.args}{a list of arguments to be passed to the loss function
    specified by \code{loss}.}
  \item{fit}{a character string, the label of the parameter estimator.
    See \code{\link{bn.fit}} for details.}
  \item{fit.args}{a list of arguments to be passed to the parameter estimator
    specified by \code{fit}.}
  \item{method}{a character string, either \code{"k-fold"},
    \code{"custom-folds"} or \code{"hold-out"}. See below for details.}
  \item{cluster}{an optional cluster object from package \pkg{parallel}. If
    specified, debugging output is disabled.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{x}{an object of class \code{bn.kcv} or \code{bn.kcv.list} returned by
    \code{bn.cv()}.}
  \item{\dots}{in \code{bn.cv()}, the optional arguments of the
    cross-validation method (\code{k}, \code{m}, \code{runs} and
    \code{folds}, see below). In the \code{plot()} methods, additional objects
    of class \code{bn.kcv} or \code{bn.kcv.list} to plot alongside the first.}
  \item{main, xlab, ylab}{the title of the plot, an array of labels for the
    boxplot, the label for the y axis.}
  \item{connect}{a boolean value. If \code{TRUE}, the median points in the
    boxplots will be connected by a segmented line.}
}
\section{Cross-Validation Strategies}{

  The following cross-validation methods are implemented:
  \itemize{

    \item \emph{k-fold}: the \code{data} are split into \code{k} subsets of
      equal size. For each subset in turn, \code{bn} is fitted (and possibly
      learned as well) on the other \code{k - 1} subsets. The loss function is
      then computed using that subset. Loss estimates for each of the \code{k}
      subsets are then combined to give an overall loss for \code{data}.
    \item \emph{custom-folds}: the data are manually partitioned by the user
      into subsets, which are then used as in k-fold cross-validation. Subsets
      are not constrained to have the same size, and every observation must be
      assigned to one subset.
    \item \emph{hold-out}: \code{k} subsamples of size \code{m} are sampled
      independently without replacement from the \code{data}. For each
      subsample, \code{bn} is fitted (and possibly learned) on the remaining
      \code{nrow(data) - m} samples and the loss function is computed on the
      \code{m} observations in the subsample. The overall loss estimate is the
      average of the \code{k} loss estimates from the subsamples.
  }

  If cross-validation is used with multiple \code{runs}, the overall loss is the
  average of the loss estimates from the different runs.

  To clarify, cross-validation methods accept the following optional arguments:
  \itemize{

    \item \code{k}: a positive integer, the number of groups into which
      the data will be split (in k-fold cross-validation) or the number of times
      the data will be split into training and test samples (in hold-out
      cross-validation). It must be at least \code{2}. The default value is
      \code{10}, or the sample size if \code{data} contain fewer than \code{10}
      observations.
    \item \code{m}: a positive integer, the size of the test set in
      hold-out cross-validation. The default value is one tenth of the sample
      size, rounded up.
    \item \code{runs}: a positive integer, the number of times
      k-fold or hold-out cross-validation will be run. The default value is
      \code{1}.
    \item \code{folds}: a list in which each element corresponds to one fold and
      contains the indices for the observations that are included in that fold;
      or a list with an element for each run, in which each element is itself a
      list of the folds to be used for that run. There must be at least two
      folds, and each observation must be included in exactly one of them.

  }

}
\section{Loss Functions}{

  The following loss functions are implemented:

  \itemize{

    \item \emph{Log-Likelihood Loss} (\code{"logl"}): also known as
      \emph{negative entropy} or \emph{negentropy}, it is the negated expected
      log-likelihood of the test set for the Bayesian network fitted from the
      training set. Lower values are better.
    \item \emph{Classification Error} (\code{"pred"}): the \emph{prediction
      error} for a single discrete node. Lower values are better.
    \item \emph{Exact Classification Error} (\code{"pred-exact"}): closed-form
      exact posterior predictions are available for Bayesian network
      classifiers, and this loss can only be used with them. Lower values are
      better.
    \item \emph{Predictive Correlation} (\code{"cor"}): the \emph{correlation}
      between the observed and the predicted values for a single continuous
      node. Higher values are better.
    \item \emph{Mean Squared Error} (\code{"mse"}): the \emph{mean squared
      error} between the observed and the predicted values for a single
      continuous node. Lower values are better.
    \item \emph{F1 score} (\code{"f1"}): the \emph{F1} score between observed
      and predicted values for both binary and multiclass target variables.
      Higher values are better.
    \item \emph{AUROC} (\code{"auroc"}): the \emph{area under the ROC curve} for
      both binary and multiclass target variables. The multiclass AUROC score
      is computed one-vs-rest by averaging the AUROC for each level of the
      target variable. Higher values are better.

  }

  Optional arguments that can be specified in \code{loss.args} are:

  \itemize{

    \item \code{predict}: a character string, the label of the method used to
      predict the observations in the test set. The default value is
      \code{"parents"}.
      Other possible values are the same as in \code{predict()}. It is not used
      by \code{"logl"} and \code{"pred-exact"}.
    \item \code{predict.args}: a list containing the optional arguments for
      the prediction method. See the documentation for
      \code{\link[=predict.bn.fit]{predict}} for more details.
    \item \code{target}: a character string, the label of the target node for
      prediction in all loss functions but \code{"logl"}. It can be omitted for
      Bayesian network classifiers, which use their training node.
    \item \code{prior}: a numeric vector, the prior distribution for the
      training variable of a Bayesian network classifier in
      \code{"pred-exact"}; see \code{\link{naive.bayes}} for details.

  }

}
\section{Plotting Results from Cross-Validation}{

  Both plot methods accept any combination of objects of class \code{bn.kcv} or
  \code{bn.kcv.list} (the first as the \code{x} argument, the remaining as the
  \code{...} argument) and plot the respective expected loss values side by
  side. For a \code{bn.kcv} object, this means a single point; for a
  \code{bn.kcv.list} object, this means a boxplot.

}
\value{

  \code{bn.cv()} returns an object of class \code{bn.kcv.list} if \code{runs}
  is at least 2, an object of class \code{bn.kcv} if \code{runs} is equal to 1.
  With custom folds, the number of runs is the number of sets of folds.

  \code{loss()} returns a numeric vector with a length equal to \code{runs},
  containing the expected loss from each run.

}
\note{

  The log-likelihood loss is infinite if the test set contains observations
  that have probability zero in the network fitted from the training set,
  which is common in discrete networks when the sample size is small and the
  parameters are estimated by maximum likelihood. Using a Bayesian estimator
  (\code{fit = "bayes"}) avoids this problem.

}
\references{

  Koller D, Friedman N (2009). \emph{Probabilistic Graphical Models: Principles
    and Techniques}. MIT Press.

}
\seealso{\code{\link{bn.boot}}, \code{\link{rbn}}, \code{\link{bn.kcv-class}},
  \code{\link{structure learning}}, \code{\link{naive.bayes}}.}
\examples{
bn.cv(learning.test, 'hc', loss = "pred",
  loss.args = list(predict = "bayes-lw", target = "F"))

folds = list(1:2000, 2001:3000, 3001:5000)
bn.cv(learning.test, 'hc', loss = "logl", method = "custom-folds",
  folds = folds)

xval = bn.cv(gaussian.test, 'mmhc', method = "hold-out",
         k = 5, m = 50, runs = 2)
xval
loss(xval)

\dontrun{
# comparing algorithms with multiple runs of cross-validation.
gaussian.subset = gaussian.test[1:50, ]
cv.gs = bn.cv(gaussian.subset, 'gs', runs = 10)
cv.iamb = bn.cv(gaussian.subset, 'iamb', runs = 10)
cv.inter = bn.cv(gaussian.subset, 'inter.iamb', runs = 10)
plot(cv.gs, cv.iamb, cv.inter,
  xlab = c("Grow-Shrink", "IAMB", "Inter-IAMB"), connect = TRUE)

# use custom folds.
folds = split(sample(nrow(gaussian.subset)), seq(5))
bn.cv(gaussian.subset, "hc", method = "custom-folds", folds = folds)

# multiple runs, with custom folds.
folds = replicate(5, split(sample(nrow(gaussian.subset)), seq(5)),
          simplify = FALSE)
bn.cv(gaussian.subset, "hc", method = "custom-folds", folds = folds)
}}
\author{Marco Scutari}
\keyword{resampling}
