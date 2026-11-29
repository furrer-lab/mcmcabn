\name{moralGraph}
\alias{moralGraph}

\title{Moral graph of a DAG (Markov blankets)}

\description{The undirected graph that joins every node with its parents, its children and the
  other parents of its children. Row \code{i} gives the Markov blanket of node \code{i}.}

\usage{
moralGraph(dag)
}

\arguments{
  \item{dag}{a DAG as a square matrix of zeros and ones, \code{dag[child, parent] = 1}, as in
    \code{\link{mpdag}}.}
}

\details{
The moral graph connects the nodes that are adjacent in \code{dag} and "marries" the parents of
every node. The neighbours of a node in the moral graph form its Markov blanket: given these
nodes, the node is independent of all other nodes. Two nodes are joined if and only if they are
dependent given all other nodes (for distributions that are faithful to the DAG). Markov
equivalent DAGs have the same moral graph, so it carries no information on the direction of
arcs.
}

\value{A symmetric square matrix of zeros and ones with the dimnames of \code{dag} and a zero
  diagonal: \code{m[i, j] = m[j, i] = 1} if \code{j} is in the Markov blanket of \code{i}.}

\seealso{\code{\link{mpdag}}, \code{abn::mb()} (the Markov blanket of given nodes)}

\examples{
v <- c("A", "B", "C", "D")
dag <- matrix(0, 4, 4, dimnames = list(v, v))
dag["B", "A"] <- dag["C", "A"] <- dag["D", "B"] <- dag["D", "C"] <- 1  # A->B, A->C, B->D, C->D
moralGraph(dag)   # B and C are joined: both are parents of D
}

\keyword{graphs}
