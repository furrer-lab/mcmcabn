# mcmcabn: a structural MCMC sampler for DAGs

`mcmcabn` samples directed acyclic graphs (DAGs) from their posterior
distribution, given a cache of precomputed network scores from the
[abn](https://github.com/furrer-lab/abn) package. Instead of reporting a
single best structure, it quantifies the uncertainty about the
structure: posterior probabilities of arcs, paths or any other
structural feature, averaged over all supported DAGs.

The sampler combines three moves:

- MC3, the classical Markov chain Monte Carlo model composition (single
  arc addition, deletion and reversal);
- REV, the new edge reversal move of Grzegorczyk and Husmeier (2008)
  <doi:10.1007/s10994-008-5057-7>;
- MBR, the Markov blanket resampling of Su and Borsuk (2016)
  <https://jmlr.org/papers/v17/su16a.html>.

Three structural priors are available: the prior of Koivisto and Sood
(2004), a uniform prior and a user-defined prior.
[`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
runs coupled heated chains (parallel tempering) for multimodal
posteriors. Banned and retained arcs and the maximal number of parents
are taken from the score cache.

## Installation

`mcmcabn` depends on `abn`, which is no longer on CRAN;
`install_github()` installs it from
[furrer-lab/abn](https://github.com/furrer-lab/abn). `abn` needs the
Bioconductor packages `graph` and `Rgraphviz`, the
[INLA](https://www.r-inla.org/) package and the system library
[JAGS](https://mcmc-jags.sourceforge.io/) (for `rjags`):

``` r

install.packages("BiocManager")
BiocManager::install(c("graph", "Rgraphviz"))
install.packages("INLA",
  repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"))

install.packages("remotes")
remotes::install_github("furrer-lab/mcmcabn")
```

## Example

``` r

library(mcmcabn)

## score cache shipped with the package: a subsample of 1000 observations of the asia
## data, at most two parents per node, built with abn::buildScoreCache() (see ?abnCache.asia);
## for your data: cache <- abn::buildScoreCache(data.df, data.dists, max.parents = ...)
cache <- abnCache.2par.asia

## 1000 DAGs, 99 thinned steps in between, burn-in 1000 steps
out <- mcmcabn(score.cache = cache, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), prob.rev = 0.03, prob.mbr = 0.03, prior.choice = 2)

summary(out)
plot(out)

## posterior probability of the arc Smoking -> LungCancer
posteriorFeature(out, ~ LungCancer | Smoking)
```

See the [vignettes](https://furrer-lab.github.io/mcmcabn/articles/) for
a detailed introduction, advanced use (priors, moves, diagnostics,
heating and parallel tempering) and a validation of the sampler against
an exactly enumerated posterior.

## Documentation

- Website: <https://furrer-lab.github.io/mcmcabn/>
- Changes: [NEWS.md](https://furrer-lab.github.io/mcmcabn/NEWS.md)
- Bug reports: <https://github.com/furrer-lab/mcmcabn/issues>

## Development

Since version 1.0.0, `mcmcabn` has been developed by Reinhard Furrer
with extensive use of the AI coding assistant Claude (Anthropic, used
through Claude Code). Bug fixes, new functions, tests, help pages and
vignettes were drafted with it; the maintainer reviewed every change,
tested and validated the sampler (including against exactly enumerated
posteriors) and is responsible for the package. The external reviews of
version 1.0.0 cited in the development notes (`dev/`) were generated
with AI, outside the development sessions: with ChatGPT (OpenAI) by
Georg Spinner and by the maintainer, and with Claude by the maintainer.
Commits made with AI assistance carry a `Co-Authored-By` trailer.

## Citation

Run `citation("mcmcabn")` in R.

`mcmcabn` is developed by the [Applied Statistics
Group](https://dm3l.uzh.ch/workgroup/furrer) of the Department of
Mathematical Modeling and Machine Learning, University of Zurich.
