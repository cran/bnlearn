\name{bn.fit class}
\alias{bn.fit class}
\alias{bn.fit-class}
\alias{bn.fit.dnode}
\alias{bn.fit.onode}
\alias{bn.fit.gnode}
\alias{bn.fit.cgnode}
\alias{bn.fit.zihpnode}
\alias{bn.fit.zinbnode}
\title{The bn.fit class structure}
\description{

  The structure of an object of S3 class \code{bn.fit}.

}
\details{

  An object of class \code{bn.fit} is a list whose elements correspond to the
  nodes of the Bayesian network. If the network is discrete (the nodes are
  multinomial random variables), the object also has class \code{bn.fit.dnet}.
  Each node has class \code{bn.fit.dnode} and contains the following elements:

  \itemize{

    \item \code{node}: a character string, the label of the node.
    \item \code{parents}: a vector of character strings, the labels of the
      parents of the node.
    \item \code{children}: a vector of character strings, the labels of the
      children of the node.
    \item \code{prob}: a (multi)dimensional numeric table, the conditional
      probability table of the node given its parents.

  }

  Nodes encoding ordinal variables (ordered factors) have class
  \code{bn.fit.onode} and contain the same elements as \code{bn.fit.dnode}
  nodes. Networks with only ordinal nodes also have class \code{bn.fit.onet},
  while those containing both ordinal and multinomial nodes also have class
  \code{bn.fit.donet}.

  If, on the other hand, the network is continuous (that is, the nodes are
  Gaussian random variables), the object also has class \code{bn.fit.gnet}; each
  node has class \code{bn.fit.gnode} and contains the following elements:

  \itemize{

    \item \code{node}: a character string, the label of the node.
    \item \code{parents}: a vector of character strings, the labels of the
      parents of the node.
    \item \code{children}: a vector of character strings, the labels of the
      children of the node.
    \item \code{coefficients}: a numeric vector, the linear regression
      coefficients of the parents against the node.
    \item \code{residuals}: a numeric vector, the residuals of the linear
      regression; or \code{NA} if they have not been stored.
    \item \code{fitted.values}: a numeric vector, the fitted mean values of
      the linear regression; or \code{NA} if they have not been stored.
    \item \code{sd}: a numeric value, the standard deviation of the residuals.

  }

  Hybrid (conditional Gaussian) networks also have class
  \code{bn.fit.cgnet}. Gaussian nodes have class \code{bn.fit.gnode}, discrete
  nodes have class \code{bn.fit.dnode} and conditional Gaussian nodes have class
  \code{bn.fit.cgnode}. The latter contain the following elements:

  \itemize{

    \item \code{node}: a character string, the label of the node.
    \item \code{parents}: a vector of character strings, the labels of the
      parents of the node.
    \item \code{children}: a vector of character strings, the labels of the
      children of the node.
    \item \code{dparents}: an integer vector, the indexes of the discrete
      parents in \code{parents}.
    \item \code{gparents}: an integer vector, the indexes of the continuous
      parents in \code{parents}.
    \item \code{dlevels}: a list containing the levels of the discrete
      parents in \code{parents}.
    \item \code{coefficients}: a numeric matrix, the linear regression
      coefficients of the continuous parents. Each column corresponds to
      a configuration of the discrete parents.
    \item \code{residuals}: a numeric vector, the residuals of the linear
      regression; or \code{NA} if they have not been stored.
    \item \code{fitted.values}: a numeric vector, the fitted mean values of the
      linear regression; or \code{NA} if they have not been stored.
    \item \code{configs}: a factor, the configurations of the discrete parents
      for each observation; or \code{NA} if they have not been stored.
    \item \code{sd}: a numeric vector, the standard deviation of the residuals
      for each configuration of the discrete parents.

  }

  Zero-inflated (non-negative integer count) networks also have class
  \code{bn.fit.zinet}. Zero-inflated hyper-Poisson nodes have class
  \code{bn.fit.zihpnode} and contain the following elements:

  \itemize{

    \item \code{node}: a character string, the label of the node.
    \item \code{parents}: a vector of character strings, the labels of the
      parents of the node.
    \item \code{children}: a vector of character strings, the labels of the
      children of the node.
    \item \code{inflation}: a numeric vector, the coefficients of the
      zero-inflation (logistic) regression model associated with the parents.
    \item \code{intensity}: a numeric vector, the coefficients of the
      (log-linear) regression model for the Poisson intensity parameter
      associated with the parents.
    \item \code{dispersion}: a numeric value, the dispersion parameter that
      augments the Poisson (pseudo)counts into a hyper-Poisson distribution.
    \item \code{residuals}: a numeric vector, the residuals of the model.
    \item \code{fitted.values}: a numeric vector, the fitted mean values of
      the model.

  }

  Zero-inflated negative binomial nodes have class \code{bn.fit.zinbnode} and
  contain the following elements:

  \itemize{

    \item \code{node}: a character string, the label of the node.
    \item \code{parents}: a vector of character strings, the labels of the
      parents of the node.
    \item \code{children}: a vector of character strings, the labels of the
      children of the node.
    \item \code{inflation}: a numeric vector, the coefficients of the
      zero-inflation (logistic) regression model associated with the parents.
    \item \code{prsucc}: a numeric vector, the coefficients of the
      (logistic) regression model for the probability of success parameter
      associated with the parents.
    \item \code{failures}: a numeric value, the number of failures.
    \item \code{residuals}: a numeric vector, the residuals of the model.
    \item \code{fitted.values}: a numeric vector, the fitted mean values of
      the model.

  }

  In addition, Bayesian network classifiers store the label of the training node
  in an attribute named \code{training}.

  An object of class \code{bn.fit} may also have the same auxiliary class
  labels as an object of class \code{bn}. See \code{\link{bn-class}} for
  details.

}
\examples{
data(learning.test)
fitted = bn.fit(hc(learning.test), learning.test)
class(fitted)
class(fitted$B)
names(fitted$B)

data(gaussian.test)
fitted = bn.fit(hc(gaussian.test), gaussian.test)
class(fitted)
class(fitted$C)
names(fitted$C)
}
\seealso{\code{\link{bn.fit}}, \code{\link{bn-class}},
  \code{\link{bn.fit utilities}}.}
\author{Marco Scutari}
\keyword{classes}
