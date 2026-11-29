\name{posteriorFeature}
\alias{posteriorFeature}
\alias{query}

\title{Posterior probability of a feature of the DAG}

\description{The proportion of the sampled DAGs that have a feature: given arcs present or
  absent (formula or matrix), or any property of a DAG given as a function.}

\usage{
posteriorFeature(x, feature)
}

\arguments{
  \item{x}{an object of class \code{mcmcabn}, the output of \code{\link{mcmcabn}} or
    \code{\link{mcmcabnHeated}}.}
  \item{feature}{a one-sided formula, a matrix or a function, see details.}
}

\details{
A formula has the form \code{~ node1|parent1:parent2 + node2:node3|parent3}: every term
contains exactly one \code{|}, with children on the left and parents on the right; \code{:}
separates several children or several parents, \code{+} separates terms and \code{.} stands
for all variables. The example requires the arcs \code{parent1 -> node1},
\code{parent2 -> node1}, \code{parent3 -> node2} and \code{parent3 -> node3}. A term preceded by
\code{-} excludes its arcs: \code{~ -node1|parent1} is the probability that there is no arc
\code{parent1 -> node1}. Variable names must match exactly; names that are not syntactic
(e.g. with \code{-}, \code{+}, \code{|}, \code{:} or spaces) are given in backticks, as in
\code{~ `node-1`|parent1}. Terms without \code{|} and formulas that specify no arc (e.g.
\code{~ node1|node1}) are errors.

A matrix has one row and column per variable (\code{[child, parent]}), with entries 1 (arc
required), -1 (arc excluded) and 0 (not part of the feature). A matrix with row and column
names (the variable names, in any order) is matched by name; otherwise the order of the
variables in the score cache is assumed.

A function is called with a sampled DAG (a matrix \code{[child, parent]} of zeros and ones
named by the variables) and must return \code{TRUE} or \code{FALSE}. It can express any
property of a DAG, e.g., a directed path between two nodes, an arc directed in the MPDAG
(\code{\link{mpdag}} with \code{x$dag.banned} and \code{x$dag.retained}) or membership in a
Markov blanket (\code{\link{moralGraph}}); see the examples. It is called once for each distinct
DAG of the sample and must depend on the DAG only.

The estimate is the proportion of the DAGs in \code{x$dags} (the state at the end of the
burn-in followed by the returned DAGs) that have the feature. For samples drawn with
\code{score = "bic"}, \code{"aic"} or \code{"mdl"} it is a score-based weight of the feature
rather than a posterior probability (see \code{score} in \code{\link{mcmcabn}}). The
probabilities of the edges between all pairs of nodes are given by \code{\link{posteriorEdges}}.
}

\value{The estimated posterior probability of the feature, a number between 0 and 1.}

\section{The function query() was removed}{
\code{query()} of version 1.0.0 was removed in version 1.1.0. \code{query(x, formula)}
(formula or matrix) is \code{posteriorFeature(x, formula)}, with the same grammar;
\code{query(x)} (all arcs) is \code{\link{posteriorEdges}(x)}. The new functions also answer
questions on equivalence classes, adjacencies and Markov blankets
(\code{\link{posteriorEdges}}, \code{\link{posteriorGraphs}}).
}

\seealso{\code{\link{posteriorEdges}}, \code{\link{mpdag}}, \code{\link{moralGraph}}}

\examples{
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))

## arcs: B -> D and C -> D, but not A -> D
posteriorFeature(out, ~ D|B:C - D|A)

## the same as a matrix
m <- matrix(0, 4, 4, dimnames = list(LETTERS[1:4], LETTERS[1:4]))
m["D", c("B", "C")] <- 1
m["D", "A"] <- -1
posteriorFeature(out, m)

## a directed path from A to D (A influences D, directly or through other nodes)
path <- function(dag) {
  reached <- "A"
  repeat {
    new <- setdiff(rownames(dag)[rowSums(dag[, reached, drop = FALSE]) > 0], reached)
    if (length(new) == 0) return("D" \%in\% reached)
    reached <- c(reached, new)
  }
}
posteriorFeature(out, path)

## B -> D and C -> D both directed in the MPDAG (all DAGs of the class have them)
vstruct <- function(dag) {
  m <- mpdag(dag, out$dag.banned, out$dag.retained)
  all(m["D", c("B", "C")] == 1) && all(m[c("B", "C"), "D"] == 0)
}
posteriorFeature(out, vstruct)
}

\keyword{graphs}
