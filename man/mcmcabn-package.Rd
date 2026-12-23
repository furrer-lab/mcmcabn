\name{mcmcabn-package}
\alias{mcmcabn-package}
\alias{overview}
\docType{package}
\title{mcmcabn: a structural MCMC sampler for DAGs}

\description{\pkg{mcmcabn} samples directed acyclic graphs (DAGs) from their posterior
  distribution, given a cache of local scores computed with
  \link[abn:buildScoreCache]{buildScoreCache} from the \pkg{abn} package. Instead of a single
  best structure it quantifies the uncertainty about the structure: posterior probabilities of
  arcs and of other structural features, averaged over all supported DAGs.
}

\details{
Bayesian network modeling is suited to messy, highly correlated and complex data. Its focus is
structure discovery: finding the graphical model that describes the relations between the
variables. When the data do not determine a single structure, reporting only the best DAG hides
this uncertainty. \pkg{mcmcabn} samples the DAGs instead.

The sampler \code{\link{mcmcabn}} combines the classical MC3 move (addition, removal or
reversal of an arc) with the new edge reversal (REV) of Grzegorczyk and Husmeier (2008)
\doi{10.1007/s10994-008-5057-7} and the Markov blanket resampling (MBR) of Su and Borsuk (2016)
\url{https://jmlr.org/papers/v17/su16a.html}. Three structural priors are available: the prior
of Koivisto and Sood (2004), a uniform prior and a user-defined prior. Banned and retained arcs
and the maximum number of parents are taken from the score cache. \code{\link{mcmcabnHeated}}
runs coupled heated chains (parallel tempering) for multimodal posteriors. The samples are
analyzed with \code{\link{posteriorEdges}}, \code{\link{posteriorFeature}} and
\code{\link{posteriorGraphs}} (edges, features and equivalence classes; graph functions
\code{\link{mpdag}} and \code{\link{moralGraph}}), \code{\link{summary.mcmcabn}} and \code{\link{plot.mcmcabn}}.

The vignettes give an introduction (\code{vignette("mcmcabn")}), the choices of the model and
the sampler, heating and parallel tempering (\code{vignette("mcmcabn-advanced")}) and a validation of the sampler against exactly
enumerated posteriors (\code{vignette("mcmcabn-validation")}). The website
\url{https://furrer-lab.github.io/mcmcabn/} shows them online. The analysis of the feline
calicivirus data (Kratzer et al., 2020) is in the package directory \code{FCV-analysis}
(\code{system.file("FCV-analysis", package = "mcmcabn")}).
}

\references{
Kratzer, G., Lewis, F. I., Willi, B., Meli, M. L., Boretti, F. S., Hofmann-Lehmann, R.,
Torgerson, P., Furrer, R. and Hartnack, S. (2020). Bayesian network modeling applied to feline
calicivirus infection among cats in Switzerland. Frontiers in Veterinary Science, 7, 73.
\doi{10.3389/fvets.2020.00073}. (Preferred reference.)

Kratzer, G. and Furrer, R. (2019). Is a single unique Bayesian network enough to accurately
represent your data? arXiv preprint arXiv:1902.06641.
}

\section{Development}{
Since version 1.0.0 the package has been developed by Reinhard Furrer with extensive use of the
AI coding assistant Claude (Anthropic). Bug fixes, new functions, tests, help pages and
vignettes were drafted with it; the maintainer reviewed every change, validated the sampler
(\code{vignette("mcmcabn-validation")}) and is responsible for the package.
}

\author{Gilles Kratzer, Reinhard Furrer}

\examples{
citation("mcmcabn")
}

\keyword{package}
