\name{configs}
\alias{configs}
\title{Construct configurations of discrete variables}
\description{

  Create configurations of discrete variables, which are used in modelling
  conditional probability tables.

}
\usage{
configs(data, all = TRUE)
}
\arguments{
  \item{data}{a data frame containing factor columns, either ordered or
    unordered. Missing values are allowed.}
  \item{all}{a boolean value. If \code{TRUE}, all configurations are included as
    levels in the return value, even those involving levels that are not
    observed in the data. Otherwise, only configurations that are actually
    observed are considered.}
}
\value{

  A factor with one element for each row of \code{data}, and levels as specified
  by \code{all}. Configurations are labelled with integer numbers starting from
  zero, in the same order as the levels produced by
  \code{\link[base]{interaction}}. If \code{all} is \code{FALSE}, the levels are
  in the order in which the configurations appear in the data.

  Observations with missing values are assigned a missing value.

}
\examples{
data(learning.test)
subset = learning.test[1:10, c("A", "B")]
configs(subset, all = TRUE)
configs(subset, all = FALSE)
}
\author{Marco Scutari}
\keyword{data preprocessing}
\keyword{convenience functions}
