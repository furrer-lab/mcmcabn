\name{summary.mcmcabn}
\alias{summary.mcmcabn}
\title{Summarize an mcmcabn object}

\description{Summary statistics and diagnostics of a sample from \code{\link{mcmcabn}} or
  \code{\link{mcmcabnHeated}}.}

\usage{
\method{summary}{mcmcabn}(object, quantiles = c(0.025, 0.25, 0.5, 0.75, 0.975),
  lag.max = 10, \dots)
}

\arguments{
  \item{object}{an object of class \code{mcmcabn}.}
  \item{quantiles}{probabilities of the quantiles of the scores, between zero and one.}
  \item{lag.max}{maximum lag of the autocorrelations of the scores (see \code{\link{acf}}).}
  \item{\dots}{not used.}
}

\value{An object of class \code{summary.mcmcabn}: a list with the \code{mcmcabn} object
  (\code{object}), the quantiles of the scores (\code{quant}), the numbers of accepted,
  rejected and unavailable moves of each type after the burn-in (\code{AR}; all steps, discarded
  ones included, of the cold chain for \code{mcmcabnHeated()}; \code{Rejected} counts
  Metropolis-Hastings rejections, \code{Unavailable} the moves without a valid proposal, see
  \code{moves} in \code{\link{mcmcabn}}; for objects of earlier versions only accepted and
  rejected, and only the last move before each returned DAG) and the autocorrelations of the
  scores of the returned DAGs (\code{acf}).
  Its print method (\code{\link{print.summary.mcmcabn}}) adds the total number of steps
  (iterations), the numbers of burn-in steps, of returned DAGs and of discarded steps between
  two of them, the best score (the maximum for \code{"mlik"}, the minimum for
  \code{"bic"}, \code{"aic"} and \code{"mdl"}), the mean and standard deviation of the scores,
  the acceptance rate and the effective sample size of the scores
  (\code{coda::effectiveSize()}).}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{mcmcabn}}, \code{\link{plot.mcmcabn}}.}

\examples{
summary(mcmc.2par.asia)
summary(mcmc.2par.asia, quantiles = c(0.05, 0.95), lag.max = 5)
}

\keyword{models}
