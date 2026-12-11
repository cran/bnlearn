\name{test counter}
\alias{test.counter}
\alias{increment.test.counter}
\alias{reset.test.counter}
\title{Manipulating the test counter}
\description{

  Check, increment or reset the counter of the conditional independence tests
  and network score comparisons performed by \pkg{bnlearn}.

}
\usage{
test.counter()
increment.test.counter(i = 1)
reset.test.counter()
}
\arguments{
  \item{i}{a numeric value, which is added to the test counter.}
}
\details{

  Structure learning algorithms reset the counter when they start and save
  its final value in the network they return, where it can be retrieved with
  \code{\link{ntests}}. \code{\link{ci.test}} increments it without resetting
  it.

  \code{increment.test.counter()} makes it possible to count the tests and
  the scores computed by custom functions written in R.

}
\value{

  \code{test.counter()} returns a numeric value, the current value of the test
  counter. \code{increment.test.counter()} and \code{reset.test.counter()}
  return \code{NULL} invisibly.

}
\examples{
data(learning.test)
dag = hc(learning.test)
test.counter()
ntests(dag)
reset.test.counter()
test.counter()
increment.test.counter(5)
test.counter()
}
\seealso{\code{\link{ntests}}, \code{\link{ci.test}}.}
\author{Marco Scutari}
\keyword{convenience functions}
