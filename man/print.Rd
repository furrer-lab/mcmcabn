\name{print.mcmcabn}
\alias{print.mcmcabn}
\title{Print an mcmcabn object}

\description{Prints a short description of a sample from \code{\link{mcmcabn}} or
  \code{\link{mcmcabnHeated}}.}

\usage{
\method{print}{mcmcabn}(x, \dots)
}

\arguments{
  \item{x}{an object of class \code{mcmcabn}.}
  \item{\dots}{not used.}
}

\value{\code{x}, invisibly.}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{summary.mcmcabn}} for more details.}

\examples{
print(mcmc.2par.asia)
}

\keyword{print}
