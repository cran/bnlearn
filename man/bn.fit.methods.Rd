\name{bn.fit utilities}
\alias{bn.fit utilities}
\alias{sigma}
\alias{fitted.bn.fit}
\alias{coef.bn.fit}
\alias{residuals.bn.fit}
\alias{sigma.bn.fit}
\alias{logLik.bn.fit}
\alias{AIC.bn.fit}
\alias{BIC.bn.fit}
\alias{fitted.bn.fit.gnode}
\alias{coef.bn.fit.gnode}
\alias{residuals.bn.fit.gnode}
\alias{sigma.bn.fit.gnode}
\alias{fitted.bn.fit.dnode}
\alias{coef.bn.fit.dnode}
\alias{residuals.bn.fit.dnode}
\alias{coef.bn.fit.onode}
\alias{fitted.bn.fit.cgnode}
\alias{coef.bn.fit.cgnode}
\alias{residuals.bn.fit.cgnode}
\alias{sigma.bn.fit.cgnode}
\alias{fitted.bn.fit.zihpnode}
\alias{coef.bn.fit.zihpnode}
\alias{residuals.bn.fit.zihpnode}
\alias{fitted.bn.fit.zinbnode}
\alias{coef.bn.fit.zinbnode}
\alias{residuals.bn.fit.zinbnode}
\alias{identifiable}
\alias{singular}
\title{Utilities to manipulate fitted Bayesian networks}
\description{

 Assign, extract or compute various quantities of interest from objects of
 class \code{bn.fit} and \cr \code{bn.fit.{d,o,g,cg,zihp,zinb}node}.

}
\usage{
## methods available for "bn.fit"
\method{fitted}{bn.fit}(object, ...)
\method{coef}{bn.fit}(object, ...)
\method{residuals}{bn.fit}(object, ...)
\method{sigma}{bn.fit}(object, ...)
\method{logLik}{bn.fit}(object, data, nodes, by.sample = FALSE, na.rm = FALSE,
  debug = FALSE, ...)
\method{AIC}{bn.fit}(object, data, ..., k = 1)
\method{BIC}{bn.fit}(object, data, ...)

## non-method functions for "bn.fit"
identifiable(x, by.node = FALSE)
singular(x, by.node = FALSE)

## methods available for "bn.fit.dnode"
\method{coef}{bn.fit.dnode}(object, for.parents, ...)

## methods available for "bn.fit.onode"
\method{coef}{bn.fit.onode}(object, for.parents, ...)

## methods available for "bn.fit.gnode"
\method{fitted}{bn.fit.gnode}(object, ...)
\method{coef}{bn.fit.gnode}(object, ...)
\method{residuals}{bn.fit.gnode}(object, ...)
\method{sigma}{bn.fit.gnode}(object, ...)

## methods available for "bn.fit.cgnode"
\method{fitted}{bn.fit.cgnode}(object, ...)
\method{coef}{bn.fit.cgnode}(object, for.parents, ...)
\method{residuals}{bn.fit.cgnode}(object, ...)
\method{sigma}{bn.fit.cgnode}(object, for.parents, ...)

## methods available for "bn.fit.zihpnode"
\method{fitted}{bn.fit.zihpnode}(object, ...)
\method{coef}{bn.fit.zihpnode}(object, ...)
\method{residuals}{bn.fit.zihpnode}(object, ...)

## methods available for "bn.fit.zinbnode"
\method{fitted}{bn.fit.zinbnode}(object, ...)
\method{coef}{bn.fit.zinbnode}(object, ...)
\method{residuals}{bn.fit.zinbnode}(object, ...)
}
\arguments{
  \item{object}{an object of class \code{bn.fit}, \code{bn.fit.dnode},
    \code{bn.fit.onode}, \code{bn.fit.gnode}, \cr \code{bn.fit.cgnode},
    \code{bn.fit.zihpnode} or \code{bn.fit.zinbnode}.}
  \item{x}{an object of class \code{bn.fit}.}
  \item{nodes}{a vector of character strings, the labels of the nodes whose
    log-likelihood components are to be computed.}
  \item{data}{a data frame containing the variables in the model. Missing
    values are allowed.}
  \item{\dots}{extra arguments from the generic method (currently ignored).}
  \item{k}{a numeric value, the penalty coefficient to be used; the default
    \code{k = 1} gives the expression used to compute AIC.}
  \item{by.sample}{a boolean value. If \code{TRUE}, \code{logLik()} returns
    a vector containing the log-likelihood of each observation in the sample.
    If \code{FALSE}, \code{logLik()} returns a single value, the log-likelihood
    of the whole sample.}
  \item{by.node}{a boolean value. If \code{TRUE}, \code{identifiable()} and
    \code{singular()} return a vector containing one value for each local
    distribution. If \code{FALSE}, \code{identifiable()} and \code{singular()}
    return a single value for the whole model.}
  \item{na.rm}{a boolean value, whether observations with missing values
    should be dropped in computing the log-likelihood. See below for details.
    The default value is \code{FALSE}, and it only has an effect if
    \code{by.sample = FALSE}.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
  \item{for.parents}{a named list containing one value for each of the
    discrete parents of the node. \code{coef()} and \code{sigma()} will only
    return the parameters associated with that parent configuration. (Only
    relevant for discrete, ordinal and conditional Gaussian nodes.)}
}
\details{

  \code{coef()} (and its alias \code{coefficients()}) extracts model
  coefficients (that is, conditional probabilities for discrete nodes; linear
  regression coefficients for Gaussian and conditional Gaussian nodes;
  regression coefficients of the count and zero-inflation components for
  zero-inflated nodes).

  \code{residuals()} (and its alias \code{resid()}) extracts model residuals,
  and \code{fitted()} (and its alias \cr \code{fitted.values()}) extracts fitted
  values from nodes other than discrete ones, for which they return an error.
  If the \code{bn.fit} object does not include the residuals or the fitted
  values for the node of interest, both functions return \code{NA}.

  \code{sigma()} extracts the standard deviations of the residuals from Gaussian
  and conditional Gaussian networks and nodes. It returns an error for
  discrete and zero-inflated networks and nodes.

  \code{logLik()} returns the log-likelihood for the observations in
  \code{data}. If \code{na.rm} is set to \code{FALSE}, the log-likelihood will
  be \code{NA} if the data contain missing values. If \code{na.rm} is set to
  \code{TRUE}, missing values will be dropped, and the log-likelihood will be
  computed using only locally complete observations (effectively returning the
  node-average log-likelihood times the sample size). Note that the
  log-likelihood may be \code{NA} even if \code{na.rm = TRUE} if the network
  contains \code{NA} parameters or is singular.

  \code{identifiable()} checks whether all the parameters of the network have
  been estimated, that is, whether none of them is \code{NA}. \code{singular()}
  checks whether the network contains degenerate local distributions: discrete
  nodes with conditional distributions in which all probabilities are equal to
  either zero or one, and Gaussian or conditional Gaussian nodes with a residual
  standard deviation equal to zero. It does not support zero-inflated networks.

  The \code{for.parents} argument in the methods for \code{coef()} and
  \code{sigma()} can be used to have both functions return the parameters
  associated with a specific configuration of the discrete parents of a node.
  If \code{for.parents} is not specified, all relevant parameters are returned.

}
\note{

  \code{AIC()} and \code{BIC()} are computed as the log-likelihood minus the
  penalty, that is, the classic definition rescaled by \code{-2} like the
  corresponding network scores in \code{\link{score}}, so higher values are
  better. Both return
  \code{NA} if \code{data} contain missing values.

}
\value{

  \code{logLik()} returns a numeric vector or a single numeric value, depending
  on the value of \code{by.sample}; in the latter case, an object of class
  \code{logLik}. \code{AIC} and \code{BIC} always return a single numeric
  value.

  \code{identifiable()} and \code{singular()} return a boolean value, or a
  vector of boolean values with one element for each node if \code{by.node} is
  \code{TRUE}.

  All the other functions return a list with an element for each node in the
  network (if \code{object} has class \code{bn.fit}) or a numeric vector or
  matrix (if \code{object} has class \code{bn.fit.dnode}, \code{bn.fit.onode},
  \code{bn.fit.gnode} or \code{bn.fit.cgnode}). \code{coef()} returns a list
  with one element for each set of parameters if \code{object} has class
  \code{bn.fit.zihpnode} or \code{bn.fit.zinbnode}.

}
\seealso{
  \code{\link{bn.fit}}, \code{\link{bn.fit-class}}, \code{\link{score}},
  \code{\link{bn.fit plots}}.
}
\examples{
data(gaussian.test)
dag = hc(gaussian.test)
fitted = bn.fit(dag, gaussian.test)
coefficients(fitted)
coefficients(fitted$C)
str(residuals(fitted))
sigma(fitted$C)
logLik(fitted, gaussian.test)
BIC(fitted, gaussian.test)

data(learning.test)
dag2 = hc(learning.test)
fitted2 = bn.fit(dag2, learning.test)
coefficients(fitted2$E)
coefficients(fitted2$E, for.parents = list(F = "a", B = "b"))
identifiable(fitted2)
singular(fitted2)
}
\author{Marco Scutari}
\keyword{network scores}
\keyword{convenience functions}
