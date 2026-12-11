\name{foreign files utilities}
\alias{read.bif}
\alias{write.bif}
\alias{read.dsc}
\alias{write.dsc}
\alias{read.net}
\alias{write.net}
\alias{write.dot}
\title{Read and write BIF, NET, DSC and DOT files}
\description{

  Read discrete networks saved from other programs into \code{bn.fit} objects,
  and dump \code{bn} and \code{bn.fit} objects into files for other programs to
  read.

}
\usage{
# Old (non-XML) Bayesian Interchange format.
read.bif(file, debug = FALSE)
write.bif(file, fitted)

# Microsoft Interchange format.
read.dsc(file, debug = FALSE)
write.dsc(file, fitted)

# HUGIN flat network format.
read.net(file, debug = FALSE)
write.net(file, fitted)

# Graphviz DOT format.
write.dot(file, graph)
}
\arguments{
  \item{file}{a connection object or a character string.}
  \item{fitted}{an object of class \code{bn.fit} containing a discrete
    network.}
  \item{graph}{an object of class \code{bn} or \code{bn.fit}.}
  \item{debug}{a boolean value. If \code{TRUE}, a lot of debugging output is
    printed. Otherwise, the function is completely silent.}
}
\details{

  \code{read.bif()}, \code{read.dsc()} and \code{read.net()} import discrete
  networks, and \code{write.bif()}, \code{write.dsc()} and \code{write.net()}
  only export discrete networks. Ordinal networks can be exported, but their
  nodes are imported back as unordered factors because these file formats
  cannot store the ordering of the levels.

  \code{write.dot()} only exports the network structure, saving directed and
  undirected arcs with the appropriate attributes.

}
\note{

  All the discrete networks present in the Bayesian Network Repository have
  associated BIF, DSC and NET files that can be imported with
  \code{read.bif()}, \code{read.dsc()} and \code{read.net()}.

  HUGIN can import and export NET files; Netica can read (but not write) DSC
  files; and GeNIe can read and write both DSC and NET files.

  DOT files can be read by Graphviz, Gephi and a variety of other programs.

  Please note that these functions operate on a "best effort" basis, as the
  parsing of these formats was implemented by reverse-engineering the file
  formats from publicly available examples.

}
\value{

  \code{read.bif()}, \code{read.dsc()} and \code{read.net()} return an object
  of class \code{bn.fit}.

  \code{write.bif()}, \code{write.dsc()}, \code{write.net()} and
  \code{write.dot()} return \code{NULL} invisibly.

}
\references{

  Bayesian Network Repository, \url{https://www.bnlearn.com/bnrepository/}.

}
\examples{
data(learning.test)
dag = model2network("[A][C][F][B|A][D|A:C][E|B:F]")
fitted = bn.fit(dag, learning.test)

# export the network to a file and import it back.
filename = tempfile(fileext = ".bif")
write.bif(filename, fitted)
imported = read.bif(filename)
all.equal(fitted, imported)

# export just the network structure.
write.dot(tempfile(fileext = ".dot"), dag)
}
\seealso{\code{\link{bn.fit}}, \code{\link{graphviz.plot}}.}
\author{Marco Scutari}
\keyword{import/export to file}
