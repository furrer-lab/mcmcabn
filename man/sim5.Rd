\name{sim5}
\docType{data}
\alias{sim5}
\alias{dist.sim5}
\alias{dag.sim5}
\alias{abnCache.sim4}

\title{Synthetic data with five binary and Gaussian nodes}
\description{75 observations simulated from the DAG \eqn{A \to B}, \eqn{A \to C},
  \eqn{B \to D}, \eqn{C \to D}, \eqn{D \to E}, with binary \eqn{A}, \eqn{C}, \eqn{D} and
  Gaussian \eqn{B}, \eqn{E}. The data of the validation vignette: with five nodes all 29 281
  DAGs can be enumerated, so the exact posterior is available to check the sampler.
  \code{abnCache.sim4} is the score cache of the first four nodes, small enough to enumerate
  all 543 DAGs (used by the tests of the post-processing functions).
}

\usage{
sim5
dist.sim5
dag.sim5
abnCache.sim4
}

\format{
  \itemize{
    \item \code{sim5}: a data frame with 75 observations of \code{A}, \code{C}, \code{D}
      (factors with levels \code{"0"}, \code{"1"}) and \code{B}, \code{E} (numeric).
    \item \code{dist.sim5}: named list of the distributions (\code{"binomial"},
      \code{"gaussian"}).
    \item \code{dag.sim5}: adjacency matrix of the data-generating DAG
      (\code{dag[child, parent] = 1}).
    \item \code{abnCache.sim4}: score cache (log marginal likelihoods \code{mlik}) of the nodes
      \code{A}, \code{B}, \code{C}, \code{D} with all parent sets, built with
      \code{abn::buildScoreCache(data.df = sim5[, 1:4], data.dists = dist.sim5[1:4],
      max.parents = 3)}.
  }
}

\details{
  The data were simulated with
  \preformatted{
set.seed(11)
n <- 75
A <- rbinom(n, 1, 0.5)
B <- rnorm(n, -0.7 + 1.4 * A)
C <- rbinom(n, 1, ifelse(A == 1, 0.25, 0.75))
D <- rbinom(n, 1, plogis(-0.5 + 1.2 * B - 1.5 * C))
E <- rnorm(n, 1.2 * D)
sim5 <- data.frame(A = factor(A), B, C = factor(C), D = factor(D), E)
}
}

\seealso{\code{vignette("mcmcabn-validation", package = "mcmcabn")}}

\examples{
## four nodes: the shipped cache
out4 <- mcmcabn(abnCache.sim4, mcmc.scheme = c(500, 9, 500))
round(posteriorEdges(out4), 2)

\dontrun{
## requires INLA for abn::buildScoreCache()
cache <- abn::buildScoreCache(data.df = sim5, data.dists = dist.sim5, max.parents = 4)
out <- mcmcabn(cache, mcmc.scheme = c(1000, 9, 1000), prior.choice = 1)
round(posteriorEdges(out), 2)
}
}

\keyword{datasets}
