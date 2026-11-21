\name{abnCache.asia}
\docType{data}
\alias{abnCache.asia}
\alias{abnCache.2par.asia}
\alias{abnCache.4par.asia}

\title{Caches of pre-computed scores for the asia data}
\description{Caches of local scores for a random subsample of 1000 of the 5000 observations of
  the \code{\link{asia}} data, with at most two and at most four parents per node.
}

\usage{
abnCache.2par.asia
abnCache.4par.asia
}

\format{
  Objects of class \code{abnCache} computed with \link[abn:buildScoreCache]{buildScoreCache}
  from the package \pkg{abn} (method \code{"bayes"}, default priors); they contain, among others,
  the scores \code{mlik}, \code{aic}, \code{bic}, \code{mdl}, the distributions
  \code{data.dists} and the data \code{data.df} (the subsample).
  \itemize{
    \item \code{abnCache.2par.asia}: at most two parents per node (232 parent sets).
    \item \code{abnCache.4par.asia}: at most four parents per node (792 parent sets).
  }
  With all 5000 observations the posterior is concentrated on a few DAGs that differ only in
  the direction of some arcs; with the subsample several arcs have posterior probabilities
  between 0.1 and 0.9.
}

\seealso{\code{\link{mcmc.2par.asia}}, \code{\link{asia}}}
\examples{
\dontrun{
## The objects were generated with the following code (makedata/makedata.R):
set.seed(1)
asia.sub <- asia[sample(nrow(asia), 1000), ]
abnCache.2par.asia <- abn::buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 2)
abnCache.4par.asia <- abn::buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 4)
}}

\keyword{datasets}
