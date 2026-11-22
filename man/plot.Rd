\name{plot.mcmcabn}
\alias{plot.mcmcabn}
\title{Plot an mcmcabn object}

\description{Trace plot of the scores of the DAGs sampled by \code{\link{mcmcabn}} or
  \code{\link{mcmcabnHeated}}.
}

\usage{
\method{plot}{mcmcabn}(x, max.score = FALSE, mark.moves = FALSE, \dots)
}

\arguments{
  \item{x}{an object of class \code{mcmcabn}.}
  \item{max.score}{logical; if \code{TRUE}, the cumulative best score is plotted instead: the
    cumulative maximum for \code{"mlik"}, the cumulative minimum for \code{"bic"},
    \code{"aic"} and \code{"mdl"} (smaller is better), titled "Best score so far".}
  \item{mark.moves}{logical; if \code{TRUE}, the trace plot marks each returned DAG with the
    type of the last move before it (MC3, REV or MBR, by colour), filled if this move was
    accepted and open if it was rejected. With thinning this is only one of the
    \code{thinning + 1} moves between two returned DAGs; the counts of all moves are given by
    \code{\link{summary.mcmcabn}}. Not used with \code{max.score = TRUE}.}
  \item{\dots}{not used.}
}

\details{The plot is built with \pkg{ggplot2}, \pkg{ggpubr} and \pkg{cowplot}. The trace plot
  shows the scores of the returned DAGs, with their density on the right; the dashed line and
  its label give the best score.}

\value{The plot is drawn; the \code{ggplot} object is returned invisibly.}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{mcmcabn}}, \code{\link{summary.mcmcabn}}.}

\examples{
## Trace plot of the scores
plot(mcmc.2par.asia)

## Last move before each returned DAG
plot(mcmc.2par.asia, mark.moves = TRUE)

## Cumulative best score
plot(mcmc.2par.asia, max.score = TRUE)
}

\keyword{hplot}
