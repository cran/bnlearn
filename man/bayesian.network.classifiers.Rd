\name{network-classifiers}
\alias{network-classifiers}
\alias{network classifiers}
\title{Bayesian network classifiers}
\description{

  Structure learning algorithms for Bayesian network classifiers.

}
\details{

  The algorithms are aimed at classification, and favour predictive power over
  the ability to recover the correct network structure. The implementation in
  \pkg{bnlearn} assumes that all variables, including the explanatory
  variables, are discrete.

  The network structures they return can be fitted with \code{\link{bn.fit}}
  and then used for classification with \code{predict()}, see
  \code{\link{naive.bayes}} for details.

  \itemize{

    \item \emph{Naive Bayes} (\code{\link{naive.bayes}}): a very simple
      algorithm that assumes all explanatory variables are conditionally
      independent given the training variable and uses the training variable's
      posterior probability for classification.

      Borgelt C, Steinbrecher M, Kruse R (2009). \emph{Graphical Models:
        Representations for Learning, Reasoning and Data Mining}. Wiley, 2nd
        edition.

      Friedman N, Geiger D, Goldszmidt M (1997). "Bayesian Network Classifiers."
        \emph{Machine Learning}, \strong{29}(2--3):131--163.

    \item \emph{Tree-Augmented Naive Bayes} (\code{\link{tree.bayes}}):
      improves over Naive Bayes by using the Chow-Liu algorithm to approximate
      the dependence structure of the explanatory variables.

      Friedman N, Geiger D, Goldszmidt M (1997). "Bayesian Network Classifiers."
        \emph{Machine Learning}, \strong{29}(2--3):131--163.

  }

}
\seealso{\code{\link{naive.bayes}}, \code{\link{chow.liu}},
  \code{\link{bn.cv}}.}
\keyword{package}
\keyword{classifiers}
