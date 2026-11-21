\name{plot.mcmcabn}
\alias{plot.mcmcabn}
\title{Plot an mcmcabn object}

\description{Trace plot of the scores of the DAGs sampled by \code{\link{mcmcabn}} or
  \code{\link{mcmcabnHeated}}.
}

\usage{
\method{plot}{mcmcabn}(x, max.score = FALSE, \dots)
}

\arguments{
  \item{x}{an object of class \code{mcmcabn}.}
  \item{max.score}{logical; if \code{TRUE}, the cumulative best score is plotted instead: the
    cumulative maximum for \code{"mlik"}, the cumulative minimum for \code{"bic"},
    \code{"aic"} and \code{"mdl"} (smaller is better).}
  \item{\dots}{not used.}
}

\details{The plot is built with \pkg{ggplot2}, \pkg{ggpubr} and \pkg{cowplot}. The trace plot
  marks the returned DAGs whose last move was REV or MBR in colour, and the dashed line is the
  best score. The densities of the scores, by type of the last move, are shown on the right
  (not with \code{max.score = TRUE}).}

\value{The plot is drawn; the \code{ggplot} object is returned invisibly.}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{mcmcabn}}, \code{\link{summary.mcmcabn}}.}

\examples{
## Trace plot of the scores
plot(mcmc.2par.asia)

## Cumulative best score
plot(mcmc.2par.asia, max.score = TRUE)
}

\keyword{hplot}
