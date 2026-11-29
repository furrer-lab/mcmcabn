\name{posteriorEdges}
\alias{posteriorEdges}

\title{Posterior probabilities of the edges between all pairs of nodes}

\description{For every pair of nodes, the proportion of the sampled DAGs that have an arc, a
  directed arc of their MPDAG, an arc in either direction, or that put the two nodes into each
  other's Markov blanket.}

\usage{
posteriorEdges(x, type = c("arc", "directed", "adjacency", "blanket"),
               max.parents = c("ignore", "flag", "strict"))
}

\arguments{
  \item{x}{an object of class \code{mcmcabn}, the output of \code{\link{mcmcabn}} or
    \code{\link{mcmcabnHeated}}.}
  \item{type}{the edge feature, see details.}
  \item{max.parents}{only for \code{type = "directed"}: \code{"ignore"} (the default) uses the
    MPDAGs given the banned and retained arcs; \code{"flag"} also reports whether a maximal
    number of parents that differs between the nodes excludes some DAGs of the classes of the
    sample, see details; \code{"strict"} is not implemented yet.}
}

\details{
Every value is the average over the sampled DAGs (\code{x$dags}: the state at the end of the
burn-in and the returned DAGs) of a property of each DAG. Each sampled DAG is a valid DAG, so
these are proper posterior probabilities, unlike, e.g., arcs counted over DAGs fitted to
bootstrap samples, whose thresholded frequencies need not form a DAG. The types answer different
questions:
\describe{
  \item{\code{"arc"}}{\code{m[i, j]}: the probability of the arc \code{j -> i} (as
    \code{query(x)} of version 1.0.0). It depends on the direction of arcs that the data cannot
    determine: Markov equivalent DAGs encode the same conditional independences but differ in
    the direction of some arcs, so a probability around one half may stand for a well supported
    dependence whose direction is unknown.}
  \item{\code{"directed"}}{\code{m[i, j]}: the probability that the arc \code{j -> i} is
    directed in the MPDAG of the sampled DAG (\code{\link{mpdag}} with the banned and retained
    arcs of \code{x}), i.e., that all DAGs of its class have this arc. The probability that the
    edge between \code{i} and \code{j} is present but undirected is
    \code{a - m - t(m)} with \code{a} the result for \code{type = "adjacency"}.}
  \item{\code{"adjacency"}}{\code{m[i, j] = m[j, i]}: the probability of an arc between
    \code{i} and \code{j} in either direction (the skeleton): a direct dependence that no
    subset of the other nodes explains. The same for all DAGs of a class.}
  \item{\code{"blanket"}}{\code{m[i, j] = m[j, i]}: the probability that \code{j} is in the
    Markov blanket of \code{i} (the moral graph, \code{\link{moralGraph}}): \code{i} and
    \code{j} are dependent given all other nodes. It includes the other parents of the
    children of \code{i}, without an arc to \code{i}. The same for all DAGs of a class; no
    information on directions.}
}

With \code{max.parents = "flag"} and a maximal number of parents that differs between the nodes,
some DAGs of the class of a sampled DAG may have more parents than allowed; then an edge reported
as undirected may in fact be directed by \code{max.parents}. The attribute
\code{max.parents.split} gives the proportion of such sampled DAGs, and a warning is given if it
is positive. A maximal number of parents that is the same for all nodes never excludes only part
of a class (it is 0 then).

For samples drawn with \code{score = "bic"}, \code{"aic"} or \code{"mdl"} the values are
score-based weights rather than posterior probabilities (see \code{score} in
\code{\link{mcmcabn}}).
}

\value{A square matrix \code{[child, parent]} (symmetric for \code{"adjacency"} and
  \code{"blanket"}) named by the variables, with the attribute \code{type} and, for
  \code{type = "directed"} and \code{max.parents = "flag"}, the attribute
  \code{max.parents.split}.}

\seealso{\code{\link{mpdag}}, \code{\link{moralGraph}}}

\examples{
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))
arc <- posteriorEdges(out)
adj <- posteriorEdges(out, "adjacency")
dir <- posteriorEdges(out, "directed")
round(arc, 2)
round(adj, 2)
round(dir, 2)
round(adj - dir - t(dir), 2)   # edges present but undirected in the MPDAG
round(posteriorEdges(out, "blanket"), 2)
}

\keyword{graphs}
