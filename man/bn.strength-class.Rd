\name{bn.strength class}
\alias{bn.strength class}
\alias{bn.strength-class}
\alias{bn.strength}
\title{The bn.strength class structure}
\description{

  The structure of an object of S3 class \code{bn.strength}.

}
\details{

  An object of class \code{bn.strength} is a data frame with the following
  columns and one row for each arc: the arcs of the network for
  \code{arc.strength()}, all possible arcs between the nodes for
  \code{boot.strength()}, \code{custom.strength()} and \code{bf.strength()}.

  \itemize{

    \item \code{from, to}: the nodes incident on the arc.
    \item \code{strength}: the strength of the arc. See
      \code{\link{arc.strength}}, \code{\link{boot.strength}},
      \code{\link{bf.strength}}, \cr \code{\link{custom.strength}} and
      \code{\link{strength.plot}} for details.
    \item \code{direction}: the probability of the arc's direction given its
      presence in the graph. This column is only present in the objects
      returned by \code{boot.strength()}, \code{custom.strength()} and
      \code{bf.strength()}.

  }

  and some additional attributes:

  \itemize{

    \item \code{nodes}: a vector of character strings, the labels of the nodes
      of the network(s) the strength was computed from.
    \item \code{method}: a character string, the method used to compute the
      strength coefficients. It can be equal to \code{"test"}, \code{"score"},
      \code{"bootstrap"} or \code{"bayes-factor"}.
    \item \code{threshold}: a numeric value, the threshold for determining
      whether a strength coefficient is significant.
    \item \code{illegal}: a two-column matrix of character strings, the arcs
      that break the parametric assumptions of the model, which
      \code{averaged.network()} passes on to the network it returns. This
      attribute is optional.

  }

  Only the \code{plot()} and \code{mean()} methods are defined for this class;
  otherwise, it can be manipulated as a standard data frame.

}
\seealso{\code{\link{arc.strength}}, \code{\link{plot.bn.strength}},
  \code{\link{strength.plot}}.}
\author{Marco Scutari}
\keyword{classes}
