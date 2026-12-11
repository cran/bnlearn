\name{clgaussian.test}
\docType{data}
\alias{clgaussian.test}
\title{Synthetic (mixed) data set to test learning algorithms}
\description{

  This is a synthetic data set used as a test case in the \pkg{bnlearn} package.

}
\usage{
data(clgaussian.test)
}
\format{

  The \code{clgaussian.test} data set contains 5000 observations of the
  following 8 variables:
  \itemize{

    \item \code{A}: a two-level factor with levels \code{a} and \code{b}.
    \item \code{B}: a three-level factor with levels \code{a}, \code{b} and
      \code{c}.
    \item \code{C}: a four-level factor with levels \code{a}, \code{b},
      \code{c} and \code{d}.
    \item \code{D}: a conditional Gaussian variable.
    \item \code{E}: a conditional Gaussian variable.
    \item \code{F}: a two-level factor with levels \code{a} and \code{b}.
    \item \code{G}: a conditional Gaussian variable.
    \item \code{H}: a normal (Gaussian) variable.

  }

}
\note{

  The R script to generate data from this network is available from
  \url{https://www.bnlearn.com/documentation/networks/}.

}
\examples{
# load the data.
data(clgaussian.test)
# create and plot the network structure.
dag = model2network("[A][B][C][H][D|A:H][F|B:C][E|B:D][G|A:D:E:F]")
\dontrun{graphviz.plot(dag)}
}
\keyword{datasets}
