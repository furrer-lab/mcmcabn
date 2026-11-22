\name{print.summary.mcmcabn}
\alias{print.summary.mcmcabn}
\title{Print the summary of an mcmcabn object}

\description{Prints the result of \code{\link{summary.mcmcabn}}: the total number of steps
  (iterations) and the returned DAGs; the scores of the returned DAGs; the moves of all steps
  after the burn-in (not only of the returned DAGs), with the global acceptance rate; and, from
  the scores of the returned DAGs, the effective sample size and the autocorrelations.}

\usage{
\method{print}{summary.mcmcabn}(x, \dots)
}

\arguments{
  \item{x}{an object of class \code{summary.mcmcabn}.}
  \item{\dots}{further arguments passed to \code{format()} and \code{print()}, e.g. \code{digits}.}
}

\value{\code{x}, invisibly.}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{summary.mcmcabn}}.}

\examples{
s <- summary(mcmc.2par.asia)
print(s, digits = 3)
}

\keyword{print}
