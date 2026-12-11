\name{causal inference}
\alias{mutilated}
\alias{twin}
\alias{intervention}
\alias{counterfactual}
\title{Perform causal inference}
\description{

  Perform interventions and counterfactuals, using Bayesian networks as causal
  models.

}
\usage{
# network transformations used in causal inference.
mutilated(x, evidence)
twin(x)

# causal inference types.
intervention(x, evidence)
counterfactual(x, evidence, merging = TRUE)
}
\arguments{
  \item{x}{an object of class \code{bn}, \code{bn.fit} or \code{scm}. If
    \code{x} is an object of class \code{bn}, it must be a directed acyclic
    graph.}
  \item{evidence}{a list, in the same format as the evidence for likelihood
    weighting (see \code{\link{cpquery}}). If \code{x} is an object of class
    \code{bn} or \code{scm}, only the names of its elements are used. If
    \code{x} is a fitted Gaussian or conditional Gaussian network, each
    element must be a single value.}
  \item{merging}{a boolean value. If \code{TRUE}, the twin network is reduced
    by node merging after introducing the counterfactual.}
}
\details{

  \code{mutilated()} constructs the mutilated network arising from an ideal
  (hard) intervention setting the nodes involved to the values specified by
  \code{evidence}. \code{intervention()} is an alias of \code{mutilated()}.

  \code{twin()} constructs the twin network required to compute counterfactuals,
  separating exogenous from factual nodes and adding counterfactual nodes. It
  returns \code{x} unchanged if it is already a twin network.


  \code{counterfactual()} constructs the twin network and introduces a
  counterfactual (that is, an intervention on the counterfactual nodes) before
  optionally applying node merging. Node merging removes the counterfactual
  nodes that are not descendants of the nodes in \code{evidence}, because they
  are identical to the corresponding factual nodes. \code{counterfactual()}
  accepts twin networks, but not networks that already contain a
  counterfactual.

  Both \code{twin()} and \code{counterfactual()} label nodes as follows:
  \itemize{

    \item A counterfactual node has the label of the corresponding factual node
      with a period appended (as in \code{paste0(label, ".")}).
    \item An exogenous node has the label of the corresponding factual node with
      a \code{"u"} prepended (as in \code{paste0("u", label)}).

  }

  Evidence in \code{intervention()} can reference factual and counterfactual
  nodes. In \code{counterfactual()}, the elements of \code{evidence} should be
  named after the counterfactual nodes that are the targets of the intervention
  (for instance, \code{A.} for node \code{A}). The labels of the corresponding
  factual nodes are also accepted: they are replaced with those of the
  counterfactual nodes, with a warning. Referencing exogenous nodes in either
  function will produce an error.

}
\value{

  An object of class \code{bn}, \code{bn.fit} or \code{scm}, depending on the
  class of \code{x}. The only exception is that \code{twin()} and
  \code{counterfactual()} return a \code{bn.fit} object only if \code{x} is a
  Gaussian network: for other fitted networks, they return the network structure
  as a \code{bn} object.

  Objects returned by \code{twin()} will additionally have class \code{bn.twin}
  (if \code{x} is a \code{bn} or \code{bn.fit} object) or \code{scm.twin} (if
  \code{x} is an \code{scm} object).

  Objects returned by \code{counterfactual()} will additionally have classes
  \code{bn.twin} and \code{bn.ctf} (if \code{x} is a \code{bn} or \code{bn.fit}
  object) or \code{scm.twin} and \code{scm.ctf} (if \code{x} is an \code{scm}
  object).

}
\references{

  Balke A, Pearl J (2022). "Probabilistic Evaluation of Counterfactual Queries."
    \emph{Probabilistic and Causal Inference: The Works of Judea Pearl},
    237--254. The original is in the Proceedings of AAAI, 1994.

  Graham D, Lee CM, Perov Y (2019). "Copy, Paste, Infer: A Robust Analysis of
    Twin Networks for Counterfactual Inference." \emph{NeurIPS19 CausalML
    workshop}.

  Koller D, Friedman N (2009). \emph{Probabilistic Graphical Models: Principles
    and Techniques}. MIT Press.

  Shpitser I, Pearl J (2007). "What Counterfactuals Can Be Tested."
    \emph{Proceedings of the 23rd Conference on Uncertainty in Artificial
    Intelligence}, 352--359.

}
\examples{
# example from Graham, Lee and Perov.
dag = model2network("[C][A|C][B|C][D|A:B]")
intervention(dag, evidence = list(A = 0))
twin(dag)
counterfactual(dag, evidence = list(A. = 0), merging = FALSE)
counterfactual(dag, evidence = list(A. = 0), merging = TRUE)
# factual nodes are replaced with counterfactual nodes, with a warning.
counterfactual(dag, evidence = list(A = 0))
}
\author{Marco Scutari}
\seealso{\code{\link{cpquery}}, \code{\link{scm-class}}.}
\keyword{inference}
\keyword{causality}
