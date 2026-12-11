\name{ci.test}
\alias{ci.test}
\title{Independence and conditional independence tests}
\description{

  Perform an independence or a conditional independence test.

}
\usage{
ci.test(x, y, z, data, test, ...)
}
\arguments{
  \item{x}{a character string (the name of a variable), a data frame, a numeric
    vector or a factor object. If \code{x} is a data frame, its first two
    columns are tested conditional on all the remaining ones, and \code{y},
    \code{z} and \code{data} are ignored with a warning.}
  \item{y}{a character string (the name of another variable), a numeric vector
    or a factor object.}
  \item{z}{a vector of character strings (the names of the conditioning
    variables), a numeric vector, a factor object, a matrix or a data frame.
    If \code{NULL}, an independence test will be executed.}
  \item{data}{a data frame containing the variables to be tested. Missing
    values are allowed.}
  \item{test}{a character string, the label of the conditional independence
    test. If none is specified, the default test for the type of the data is
    used. See \code{\link{independence tests}} for details.}
  \item{\dots}{optional arguments to be passed to the test specified by
    \code{test}. See below for details.}
}
\details{

  Additional arguments of the \code{ci.test()} function:

  \itemize{

    \item \code{B}: a positive integer, the number of permutations used to
      compute the p-value of permutation tests. The default value is \code{5000}
      for nonparametric permutation tests and \code{100} for semiparametric
      permutation tests.
    \item \code{fun}: the function that computes the conditional independence
      test in the \code{"custom-test"} test. \code{fun} must have arguments
      \code{x}, \code{y}, \code{z}, \code{data} and \code{args}, in this order.
      In other words, it must have signature \code{function(x, y, z, data,
      args)}. \code{x} and \code{y} will be the labels of the nodes to test for
      independence (one character string each); \code{z} will be the labels of
      the nodes in the conditioning set (a vector of character strings,
      possibly \code{NULL} for empty sets); \code{data} will contain the
      complete data set, with all the variables (a data frame); and \code{args}
      will be a list containing any additional arguments to the test.
      \code{fun} must return a numeric vector of length two: the test statistic
      and the p-value, in this order.
    \item \code{args}: a list containing the optional arguments to \code{fun},
      for tuning \code{"custom-test"} test functions.

  }

  If \code{data} contains latent variables (variables with no observed values
  at all), they are handled as follows: a latent variable in the conditioning
  set \code{z} is dropped before the test, so that conditioning on it is
  equivalent to not conditioning on it (and if \code{z} contains only latent
  variables the test becomes unconditional); and a test in which \code{x} or
  \code{y} is latent is trivially independent, with a zero test statistic and a
  p-value of \code{1}. The \code{"custom-test"} function is the exception: it
  receives the conditioning set unchanged, latent variables included, so that
  it can handle them in whatever way it sees fit.

}
\value{

  An object of class \code{htest} containing the following components:

  \item{statistic}{the value of the test statistic.}
  \item{parameter}{the degrees of freedom of the approximate chi-squared or t
    distribution of the test statistic; the number of permutations computed by
    Monte Carlo tests. Semiparametric tests have both. Not present for tests
    that have neither.}
  \item{p.value}{the p-value for the test.}
  \item{method}{a character string, the label of the test.}
  \item{data.name}{a character string describing the test in the form of a
    formula, for instance, \cr \code{"A ~ B | C + D"}.}
  \item{null.value}{the value of the test statistic under the null hypothesis,
    always 0.}
  \item{alternative}{a character string describing the alternative hypothesis.}

}
\examples{
data(gaussian.test)
data(learning.test)

# using a data frame and column labels.
ci.test(x = "F" , y = "B", z = c("C", "D"), data = gaussian.test)
# using a data frame.
ci.test(gaussian.test)
# using factor objects.
with(learning.test, ci.test(x = F, y = B, z = data.frame(C, D)))
}
\seealso{\code{\link{independence tests}}, \code{\link{arc.strength}},
  \code{\link{test.counter}}.}
\author{Marco Scutari}
\keyword{independence tests}
