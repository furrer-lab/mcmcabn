# mcmcabn 1.0.0

First release since 0.6 (the bug-fix version 0.7 was not released and is included here). The
sampler now targets the posterior distribution: results differ from earlier versions. Details of
every change are in `BugFixes.md` and `Improvements.md` of the source repository. The package
moved to <https://github.com/furrer-lab/mcmcabn>.

## Breaking changes

* `CoupledHeatedmcmcabn()` is renamed `mcmcabnHeated()` (no alias).
* The argument `data.dists` of `mcmcabn()` and `mcmcabnHeated()` is removed: the distributions
  are taken from the score cache (`score.cache$data.dists`).
* `max.parents` defaults to the value of the score cache (`NULL`) and can be given per node
  (vector or named list, as in abn). A smaller value restricts the cache (the result equals the
  cache that `abn::buildScoreCache()` builds with it); a larger value is an error.
* `query(mcmcabn = )` is renamed `query(object = )`.
* The output component `data.dist` is renamed `data.dists`; the new component `score` records
  the name of the score.
* `score = "bic"`, `"aic"` and `"mdl"`: the sampled log target is `-score/2` (before `-score`,
  i.e. the squared approximate posterior), and the scores are reported on the scale of abn
  (smaller is better, as in `abn::searchHeuristic()` and `abn::fitAbn()`), no longer with the
  opposite sign. `print()`, `summary()` and `plot()` take this into account.

## Sampler correctness

* MC3, REV and MBR use the correct Metropolis-Hastings acceptance probabilities (proposal and
  prior ratios multiply the likelihood ratio; exact reverse-move proposal probabilities), so the
  sampler targets the posterior. Validated against an exactly enumerated posterior.
* REV and MBR rewritten following Grzegorczyk and Husmeier (2008) and Su and Borsuk (2016):
  parent sets drawn proportionally to the local posterior, structural prior included, MBR
  resamples the co-parents.
* MC3 proposed no arc reversals unless arcs were retained.
* `mcmcabnHeated()`: the swap acceptance had the wrong sign and ignored the structural prior;
  swaps during burn-in copied a chain instead of exchanging the chains.
* `max.parents` larger or smaller than the cache gave a chain stuck at score `Inf` or MC3 out of
  detailed balance (now restriction or error, see above).
* The heating schedule for `heating > 1` could get stuck above one for non-integer values.
* `start.dag`: a cyclic start DAG was accepted (and cyclic graphs returned); the random start
  DAG could be cyclic or exceed `max.parents` with retained arcs; a start DAG with parent sets
  not in the cache left the chain at score `Inf` (now an error); `start.dag = "hc"` with `bic`,
  `aic` or `mdl` started from the worst instead of the best hill-climbing result.
* Named `start.dag`, `prior.dag` and query matrices are matched by their names (they were read by
  position).

## Input checks and output

* Clear errors for a `score` not in the cache, non-finite scores in the cache, a parent set
  missing from the cache, an invalid `mcmc.scheme` (e.g. no returned DAG, non-integer values),
  an invalid `start.dag`, `n.chains`, `prob.rev`, `prob.mbr` and `heating`, and for the user
  prior (`prior.choice = 3` without `prior.dag`, wrong dimension or type, entries outside
  [0, 1], negative `prior.lambda`).
* Warnings when a given `prior.dag` overrides an explicit `prior.choice`, and when
  `prior.lambda` is given without `prior.dag`.
* `mcmcabnHeated()` returns `swap.acceptance`, the proportion of accepted swaps per pair of
  chains; `alpha` is now the acceptance probability of the cold chain's move (it was the swap
  acceptance), consistent with `method` and `rejection`. `mcmcabn()` reports the correct
  `heating` for the first returned DAG.
* `query()`: adjacency-matrix queries failed; `-` terms were counted as present arcs; variable
  names were matched partially; terms that are not of the form `child|parent` were ignored and
  formulas without any arc returned 0 or 1 (both now errors).
* `summary()`: `lag.max` was ignored; the acceptance table broke when all moves were accepted.
* `plot()`: deprecated `aes_string()` removed; with `bic`, `aic` or `mdl` the best score is the
  minimum.

## Performance

* Local scores are looked up through an index of the cache and updated incrementally; MC3
  counts the neighbours without building them. About 2.5-3.5 times faster on asia, 10-25 times
  for networks with 15-20 nodes; identical samples for the same seed.

## Data and documentation

* `abnCache.2par.asia`, `abnCache.4par.asia`, `mcmc.2par.asia` and `mcmc.4par.asia` are built
  from a random subsample of 1000 of the 5000 observations of `asia` and the corrected sampler:
  with all observations the posterior is concentrated on a few DAGs.
* New data set `sim5` (with `dist.sim5`, `dag.sim5`): 75 observations of five binary and
  Gaussian nodes, the data of the validation vignette.
* New (precompiled PDF) vignette "Validating the mcmcabn sampler against an exact posterior":
  the sampling procedure, and how the sampler is tested on synthetic data (enumerated
  posterior, total variation distance, exact transition kernels) and the role of each move.
* The vignette "Advances with mcmcabn" is built with the package again; the main vignette and
  the help pages are updated.
* New maintainer Reinhard Furrer; new contributors; website
  <https://furrer-lab.github.io/mcmcabn/> built with pkgdown.

## Internal

* Code style close to the tidyverse style guide (2-space indentation, spacing, line length
  100); internal functions in camelCase; local copy of abn's `strsplits()` removed.

# mcmcabn 0.6

* update to be in line with abn 3.0.0

# mcmcabn 0.5

* change of maintainer 

# mcmcabn 0.4

* update mcmcabn for interaction with abn 2.4

# mcmcabn 0.3

* update mcmcabn to make it compatible with constraints imported from the cache of scores. Heating parameter to increase or decrease acceptance probability.
* new function CoupledHeatedmcmcabn() implementing parallel tempering
* new published article (preferred reference): Bayesian Network Modeling Applied to Feline Calicivirus Infection Among Cats in Switzerland in Front. Vet. Sci.

# mcmcabn 0.2

* patch to make compatible with abn 2.0

# mcmcabn 0.1

* mcmcabn(), query(), summary(), print() and plot() functions
