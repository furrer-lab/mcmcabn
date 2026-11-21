\name{query}
\alias{query}
\title{Query the DAGs sampled by mcmcabn}

\description{Posterior probabilities of arcs and of structural features, estimated by their
  frequencies in the DAGs sampled by \code{\link{mcmcabn}} or \code{\link{mcmcabnHeated}}.
}

\usage{
query(object = NULL, formula = NULL)
}

\arguments{
  \item{object}{an object of class \code{mcmcabn}.}
  \item{formula}{a formula or an adjacency matrix describing the feature, see details. If
    \code{NULL} (the default), the posterior probabilities of all arcs are returned.}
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
\code{~ `node-1`|parent1}. Terms without \code{|} and formulas
that specify no arc (e.g. \code{~ node1|node1}) are errors.

Alternatively, the feature is given by a square matrix with one row and column per variable
(\code{[child, parent]}), with entries 1 (arc required), -1 (arc excluded) and 0 (not part of
the query). A matrix with row and column names (the variable names, in any order) is matched
by name; otherwise the order of the variables in the score cache is assumed.

For samples drawn with \code{score = "bic"}, \code{"aic"} or \code{"mdl"} the estimate is a
score-based weight of the feature rather than a posterior probability (see \code{score} in
\code{\link{mcmcabn}}).

The estimate is the proportion of the DAGs in \code{object$dags} (the state at the end of the
burn-in followed by the returned DAGs) that have the feature.
}

\value{The estimated posterior probability of the feature, or, without \code{formula}, a
  named matrix of the posterior probabilities of all arcs (\code{[child, parent]}).}

\references{
Kratzer, G. and Furrer, R. (2019). Is a single unique Bayesian network enough to accurately
represent your data? arXiv preprint arXiv:1902.06641.
}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{mcmcabn}}, \code{\link{mcmc.2par.asia}}.}

\examples{
## Posterior probabilities of all arcs
round(query(object = mcmc.2par.asia), 2)

## Probability of the arc Smoking -> LungCancer
query(object = mcmc.2par.asia, formula = ~ LungCancer|Smoking)

## ... of an arc between Smoking and LungCancer in either direction
query(mcmc.2par.asia, ~ LungCancer|Smoking) + query(mcmc.2par.asia, ~ Smoking|LungCancer)

## Probability that Smoking is a parent of both LungCancer and Bronchitis
query(object = mcmc.2par.asia, formula = ~ LungCancer|Smoking + Bronchitis|Smoking)

## ... and that there is no arc Smoking -> Tuberculosis and no arc Bronchitis -> XRay
query(object = mcmc.2par.asia,
  formula = ~ LungCancer|Smoking + Bronchitis|Smoking - Tuberculosis|Smoking - XRay|Bronchitis)

## The same query with a matrix
m <- matrix(0, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
m["LungCancer", "Smoking"] <- m["Bronchitis", "Smoking"] <- 1
m["Tuberculosis", "Smoking"] <- m["XRay", "Bronchitis"] <- -1
query(object = mcmc.2par.asia, formula = m)
}

\keyword{models}
