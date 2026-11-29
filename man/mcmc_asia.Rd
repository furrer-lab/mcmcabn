\name{mcmc_asia}
\docType{data}
\alias{mcmc.2par.asia}
\alias{mcmc.4par.asia}

\title{Pre-computed \code{mcmcabn} samples for the asia data}

\description{Samples of 1000 DAGs from \code{\link{mcmcabn}} for the score caches
  \code{\link{abnCache.2par.asia}} and \code{\link{abnCache.4par.asia}}: burn-in of 1000
  steps, the state at its end and then a DAG every 100 steps (99 discarded steps in between;
  about \eqn{10^5} steps), MC3
  with 3\% REV and 3\% MBR moves, Koivisto prior, random start DAG. Used in examples and
  vignettes.
}

\usage{
mcmc.2par.asia
mcmc.4par.asia
}

\format{
  Objects of class \code{mcmcabn}, see \code{\link{mcmcabn}}.
}

\seealso{\code{\link{abnCache.2par.asia}}, \code{\link{asia}}}

\examples{
## Scores with at most 2 and at most 4 parents per node
plot(density(mcmc.4par.asia$scores), main = "")
lines(density(mcmc.2par.asia$scores), col = 2)

## Posterior probabilities of the arcs (rows: children, columns: parents)
round(posteriorEdges(mcmc.2par.asia), 2)

\dontrun{
## The objects were generated with the following code (makedata/makedata.R):
mcmc.2par.asia <- mcmcabn(score.cache = abnCache.2par.asia, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random", prob.rev = 0.03,
  prob.mbr = 0.03, prior.choice = 2)
mcmc.4par.asia <- mcmcabn(score.cache = abnCache.4par.asia, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random", prob.rev = 0.03,
  prob.mbr = 0.03, prior.choice = 2)
}
}

\keyword{datasets}
