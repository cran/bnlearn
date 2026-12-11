\name{cpquery}
\alias{cpquery}
\alias{cpdist}
\title{Perform conditional probability queries}
\description{

  Perform conditional probability queries (CPQs) using approximate inference
  algorithms.

}
\usage{
cpquery(fitted, event, evidence, cluster, method = "ls", ..., debug = FALSE)
cpdist(fitted, nodes, evidence, cluster, method = "ls", ..., debug = FALSE)
}
\arguments{
  \item{fitted}{an object of class \code{bn.fit}.}
  \item{event, evidence}{see below.}
  \item{nodes}{a vector of character strings, the labels of the nodes whose
    conditional distribution we are interested in.}
  \item{cluster}{an optional cluster object from package \pkg{parallel}. If
    specified, the random samples are split evenly among its slave processes and
    debugging output is disabled.}
  \item{method}{a character string, the method used to perform the conditional
    probability query. Currently, only \emph{logic sampling} (\code{"ls"}, the
    default) and \emph{likelihood weighting} (\code{"lw"}) are implemented.}
  \item{\dots}{additional tuning parameters.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  \code{cpquery()} estimates the conditional probability of \code{event} given
  \code{evidence} using the method specified in the \code{method} argument.

  \code{cpdist()} generates random samples conditional on the \code{evidence}
  using the method specified in the \code{method} argument.

  Both \code{cpquery()} and \code{cpdist()} are based on Monte Carlo particle
  filters, so they may return slightly different values on different runs due to
  simulation noise.

  If none of the random samples matches the \code{evidence}, which is the case
  if the \code{evidence} has probability zero and can happen by chance if it
  is rare, \code{cpquery()} returns \code{0} and \code{cpdist()} returns a
  data frame with no observations.

}
\section{Logic Sampling}{

  The \code{event} and \code{evidence} arguments must be two expressions
  describing the event of interest and the conditioning evidence in a format
  such that, if we denote with \code{data} the data set the network was learned
  from, \code{data[evidence, ]} and \code{data[event, ]} return the correct
  observations. If either \code{event} or \code{evidence} is set to \code{TRUE},
  an unconditional probability query is performed with respect to that argument.

  Three tuning parameters are available:

  \itemize{

    \item \code{n}: a positive integer, the number of random samples
      to generate from \code{fitted}. The default value is
      \code{5000 * max(1, round(log10(nparams(fitted))))} for discrete and
      conditional Gaussian networks and \code{500 * nparams(fitted)} for
      Gaussian networks.

    \item \code{batch}: a positive integer, the number of random samples that
      are generated at one time. The default value is \code{10^4}. If \code{n}
      is very large (say, \code{10^12}), R would run out of memory if it tried
      to generate them all at once. Instead, random samples are generated in
      batches of size \code{batch}, and each batch is discarded before
      generating the next.

    \item \code{query.nodes}: a vector of character strings, the labels of
      the nodes involved in \code{event} and \code{evidence}. Simple queries do
      not require generating samples from all the nodes in the network, so
      \code{cpquery()} and \code{cpdist()} try to identify which nodes are used
      in \code{event} and \code{evidence} and reduce the network to their upper
      closure. \code{query.nodes} may be used to manually specify these nodes
      when automatic identification fails; there is no reason to use it
      otherwise.

  }

  Note that the number of samples returned by \code{cpdist()} is always smaller
  than \code{n}, because logic sampling is a form of rejection sampling.
  Therefore, only the observations matching \code{evidence} (out of the \code{n}
  that are generated) are returned, and their number depends on the probability
  of \code{evidence}. Furthermore, the probabilities returned by
  \code{cpquery()} are approximate estimates, and they will not sum up to 1 even
  when the corresponding underlying values do if they are computed in separate
  calls to \code{cpquery()}.

}
\section{Likelihood Weighting}{

  The \code{event} argument must be an expression describing the event of
  interest, as in logic sampling. The \code{evidence} argument must be a named
  list:
  \itemize{

    \item Each element corresponds to one node in the network and must contain
      the value that node will be set to when sampling.
    \item In the case of a continuous node, two values can also be provided. In
      that case, the value for that node will be sampled from a uniform
      distribution on the interval delimited by the specified values.
    \item In the case of a discrete or ordinal node, two or more values can also
      be provided. In that case, the value for that node will be sampled with
      uniform probability from the set of specified values.

  }

  If either \code{event} or \code{evidence} is set to \code{TRUE}, an
  unconditional probability query is performed with respect to that argument.

  Tuning parameters are the same as for logic sampling: \code{n}, \code{batch}
  and \code{query.nodes}.

  Note that the samples returned by \code{cpdist()} are generated from the
  mutilated network and need to be appropriately weighted when computing
  summary statistics (for more details, see the references below).
  \code{cpquery()} does that automatically when computing the final conditional
  probability. Also note that the \code{batch} argument is ignored in
  \code{cpdist()} for speed and memory efficiency. Furthermore, the
  probabilities returned by \code{cpquery()} are approximate estimates, and they
  will not sum up to 1 even when the corresponding underlying values do if they
  are computed in separate calls to \code{cpquery()}.

}
\value{

  \code{cpquery()} returns a numeric value, the conditional probability of
  \code{event} conditional on \code{evidence}. It is \code{1} if \code{event}
  is \code{TRUE}.

  \code{cpdist()} returns a data frame containing the samples generated from the
  conditional distribution of the \code{nodes} conditional on \code{evidence}.
  The data frame has class \code{c("bn.cpdist", "data.frame")}, and a
  \code{method} attribute storing the value of the \code{method} argument. In
  likelihood weighting, the weights are also attached as an attribute named
  \code{weights}.

}
\note{

  The \code{event} and \code{evidence} expressions are evaluated in the
  environment in which \code{cpquery()} and \code{cpdist()} are called. This
  makes it possible to build them programmatically (for instance, with
  \code{parse()}) from within another function, using variables local to that
  function.

  In \code{cpdist()}, the \code{nodes} argument should be passed by name when
  the \code{n} tuning parameter is used, as in \code{cpdist(fitted, nodes =
  "A", evidence = TRUE, n = 1000)}: otherwise \code{n} is matched to
  \code{nodes} by partial matching.

}
\references{

  Koller D, Friedman N (2009). \emph{Probabilistic Graphical Models: Principles
    and Techniques}. MIT Press.

  Korb K, Nicholson AE (2010). \emph{Bayesian Artificial Intelligence}. Chapman
    & Hall/CRC, 2nd edition.

}
\examples{
## discrete Bayesian network (it is the same with ordinal nodes).
data(learning.test)
fitted = bn.fit(hc(learning.test), learning.test)
# the result should be around 0.025.
cpquery(fitted, (B == "b"), (A == "a"))
# programmatically build a conditional probability query...
obs = 2
str = paste("(", names(learning.test)[-3], " == '",
        sapply(learning.test[obs, -3], as.character), "')",
        sep = "", collapse = " & ")
str
str2 = paste("(", names(learning.test)[3], " == '",
         as.character(learning.test[obs, 3]), "')", sep = "")
str2

cmd = paste("cpquery(fitted, ", str2, ", ", str, ")", sep = "")
eval(parse(text = cmd))
# ... but note that predict works better in this particular case.
attr(predict(fitted, "C", learning.test[obs, -3], prob = TRUE), "prob")
# do the same with likelihood weighting.
cpquery(fitted, event = eval(parse(text = str2)),
  evidence = as.list(learning.test[obs, -3]), method = "lw")
attr(predict(fitted, "C", learning.test[obs, -3],
               method = "bayes-lw", prob = TRUE), "prob")
# conditional distribution of A given C == "c".
table(cpdist(fitted, "A", (C == "c")))

## Gaussian Bayesian network.
data(gaussian.test)
fitted = bn.fit(hc(gaussian.test), gaussian.test)
# the result should be around 0.04.
cpquery(fitted,
  event = ((A >= 0) & (A <= 1)) & ((B >= 0) & (B <= 3)),
  evidence = (C + D < 10))
}
\seealso{\code{\link[=predict.bn.fit]{predict}}, \code{\link{mutilated}},
  \code{\link{rbn}}.}
\author{Marco Scutari}
\keyword{inference}
\keyword{simulation}
