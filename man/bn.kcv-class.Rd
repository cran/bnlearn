\name{bn.kcv class}
\alias{bn.kcv class}
\alias{bn.kcv-class}
\alias{bn.kcv.list class}
\alias{bn.kcv.list-class}
\title{The bn.kcv class structure}
\description{

  The structure of an object of S3 class \code{bn.kcv} or \code{bn.kcv.list}.

}
\details{

  An object of class \code{bn.kcv.list} is a list whose elements are objects
  of class \code{bn.kcv}.

  An object of class \code{bn.kcv} is a list whose elements correspond to the
  folds of a k-fold or custom-folds cross-validation, or to the splits of a
  hold-out cross-validation. Each element contains the following objects:

  \itemize{

    \item \code{test}: an integer vector, the indexes of the observations
      used as a test set.
    \item \code{fitted}: an object of class \code{bn.fit}, the Bayesian network
      fitted from the training set.
    \item \code{learning}: the \code{learning} element of the \code{bn} object
      that was used for parameter learning from the training set (either learned
      from the training set as well or specified by the user).
    \item \code{loss}: the value of the loss function (for
      \code{method = "hold-out"} or \code{loss = "logl"}), or \code{NA}
      (otherwise).
    \item \code{effective.size}: an integer, the number of observations in the
      test set used to compute the loss function after dropping those with
      missing values.

  }

  If the loss function requires predicting values from the test sets, each
  element also contains:

  \itemize{

    \item \code{predicted}: a factor or a numeric vector, the predicted values
      for the target node for the observations in the test set.
    \item \code{observed}: a factor or a numeric vector, the observed values
      for the target node for the observations in the test set.
    \item \code{probabilities}: a matrix containing the prediction
      probabilities for the target node, with one row for each of its levels
      and one column for each observation in the test set; or \code{NULL} if
      the target node is continuous.

  }

  In addition, an object of class \code{bn.kcv} has the following attributes:

  \itemize{

    \item \code{loss}: a character string, the label of the loss function.
    \item \code{args}: a list, the optional arguments of the loss function.
    \item \code{mean}: the value of the loss function for the whole
      cross-validation, as returned by \code{loss()}. For
      \code{method = "hold-out"}, it is the mean of the loss values of the
      individual splits. Otherwise, it is computed from the predictions pooled
      across all the folds or, for \code{loss = "logl"}, as the mean of the loss
      values of the folds weighted by their effective sizes. It is printed as
      the "expected loss" or averaged to compute the "average loss over the
      runs".
    \item \code{bn}: either a character string (the label of the learning
      algorithm to be applied to the training data in each iteration) or an
      object of class \code{bn} (a fixed network structure).
    \item \code{method}: a character string, the label of the
      cross-validation method.

  }

}
\seealso{\code{\link{bn.cv}}.}
\author{Marco Scutari}
\keyword{classes}
