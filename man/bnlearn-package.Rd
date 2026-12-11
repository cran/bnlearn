\name{bnlearn-package}
\alias{bnlearn-package}
\alias{bnlearn}
\docType{package}
\title{Bayesian network structure learning, parameter learning and inference}
\description{

  Bayesian network structure learning (via constraint-based, score-based,
  hybrid, pairwise mutual information, causal discovery and EM-based
  algorithms), parameter learning (via maximum likelihood, Bayesian and EM
  estimators) and inference (via exact and approximate inference algorithms).

}
\details{

  \pkg{bnlearn} implements key algorithms covering all stages of Bayesian
  network modelling: data preprocessing, structure learning combining data and
  expert/prior knowledge, parameter learning, and inference (including causal
  inference via interventions and counterfactuals, see \code{\link{mutilated}}).
  \pkg{bnlearn} aims to be a one-stop shop for Bayesian networks in R. It
  provides tools for discrete, Gaussian, conditional Gaussian and zero-inflated
  count Bayesian networks on real-world data. It also supports incomplete data
  with missing values. Furthermore, the modular nature of \pkg{bnlearn} makes it
  easy to use it for simulation studies.

  Implemented structure learning algorithms include:
  \itemize{

    \item \emph{Constraint-based algorithms}, which use conditional independence
      tests to learn conditional independence constraints from data. The
      constraints, in turn, are used to learn the structure of the Bayesian
      network under the assumption that conditional independence implies
      graphical separation (so, two variables that are independent cannot be
      connected by an arc).

    \item \emph{Score-based algorithms}, which are general-purpose optimisation
      algorithms that rank network structures with respect to a goodness-of-fit
      score.

    \item \emph{Hybrid algorithms}, which combine aspects of both
      constraint-based and score-based algorithms. They use conditional
      independence tests (to reduce the search space) and network scores (to
      find the optimal network in the reduced space) at the same time.

    \item \emph{Pairwise mutual information algorithms}, which learn
      approximate network structures from the mutual information between pairs
      of variables.

    \item \emph{Causal discovery algorithms}, which provide causal
      identifiability guarantees to recover the correct causal Bayesian network
      (equivalently, the structural causal model). See
      \code{\link{causal discovery algorithms}}.

    \item \emph{EM-based algorithms}, which learn the structure of Bayesian
      networks from incomplete data by alternating between imputing the missing
      values and learning the network. See \code{\link{em-based algorithms}}.

  }

  For more details about structure learning algorithms, see
  \code{\link{structure learning}}. Available conditional independence tests are
  described in \code{\link{independence tests}} and available network scores are
  described in \code{\link{network scores}}. Specialised algorithms for learning
  the structure of Bayesian network classifiers are described in
  \code{\link{network classifiers}}. All algorithms support the use of
  whitelists and blacklists to include or exclude arcs from the networks (see
  \code{\link{whitelists and blacklists}}). Many have parallel implementations
  built on the \pkg{parallel} package. Bayesian network scores also support
  graphical priors.

  Parameter learning approaches include maximum likelihood and Bayesian
  estimators, and the EM algorithm for incomplete data (see
  \code{\link{bn.fit}}). Approximate inference is implemented via particle
  filter approaches, such as likelihood weighting, and covers conditional
  probability queries, prediction and imputation. Exact inference is
  implemented for discrete and Gaussian networks.

  Additional facilities include support for bootstrap and cross-validation;
  advanced plotting capabilities implemented on top of \pkg{Rgraphviz} and
  \pkg{lattice}; model averaging; functions to compare and manipulate network
  structures; random graphs and random samples generation; import/export
  functions to integrate \pkg{bnlearn} with software such as HUGIN and GeNIe;
  an associated Bayesian Network Repository of gold-standard networks at
  \url{https://www.bnlearn.com/bnrepository/}.

  Use \code{citation("bnlearn")} to find out how to cite \pkg{bnlearn} in
  publications and other materials; and visit \url{https://www.bnlearn.com/} for
  more examples and code from publications using \pkg{bnlearn}.

}
\author{

  Marco Scutari\cr
  Istituto Dalle Molle di Studi sull'Intelligenza Artificiale (IDSIA)\cr

  Maintainer: Marco Scutari \email{scutari@bnlearn.com}

}
\references{

  \bold{reference books:}

  Koller D, Friedman N (2009). \emph{Probabilistic Graphical Models: Principles
    and Techniques}. MIT Press.

  Korb K, Nicholson AE (2010). \emph{Bayesian Artificial Intelligence}.
    Chapman & Hall/CRC, 2nd edition.

  Pearl J (1988). \emph{Probabilistic Reasoning in Intelligent Systems:
    Networks of Plausible Inference}. Morgan Kaufmann.

  \bold{from the author:}

  Scutari M, Denis JB (2021). \emph{Bayesian Networks with Examples in R}.
    Chapman & Hall/CRC, 2nd edition.

  Nagarajan R, Scutari M, Lebre S (2013). \emph{Bayesian Networks in R with
    Applications in Systems Biology}. Springer.

  Scutari M (2010). "Learning Bayesian Networks with the bnlearn R Package."
    \emph{Journal of Statistical Software}, \strong{35}(3):1--22.

  Scutari M (2017). "Bayesian Network Constraint-Based Structure Learning
    Algorithms: Parallel and Optimized Implementations in the bnlearn R
    Package." \emph{Journal of Statistical Software}, \strong{77}(2):1--20.

  Scutari M, Vitolo C, Tucker A (2019). "Learning Bayesian Networks from Big
    Data with Greedy Search: Computational Complexity and Efficient
    Implementation." \emph{Statistics and Computing}, \strong{29}(5):1095--1108.

  Scutari M (2024). "Entropy and the Kullback-Leibler Divergence for Bayesian
    Networks: Computational Complexity and Efficient Implementation."
    \emph{Algorithms}, \strong{17}(1):24.

}
\examples{
## the workflow of Bayesian network modelling in bnlearn:
# choose the data set to work on...
data(learning.test)
# ... choose an algorithm and learn the structure of the network from the data...
net = hc(learning.test)
# ... plot it...
\dontrun{graphviz.plot(net)}
# ... learn the parameters of the network...
bn = bn.fit(net, learning.test)
# ... explore the network with a classic barchart...
\dontrun{graphviz.chart(bn)}
# ... and perform inference to answer any question that interests you!
cpquery(bn, event = (A == "a"), evidence = (C == "a"))
}
\keyword{package}
