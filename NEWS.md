## mcmcabn 0.1:  

* mcmcabn(), query(), summary(), print() and plot() functions

## mcmcabn 0.2:

* patch to make compatible with abn 2.0

## mcmcabn 0.3:

* update mcmcabn to make it compatible with constraints imported from the cache of scores. Heating parameter to increase or decrease acceptance probability.
* new function CoupledHeatedmcmcabn() implementing parallel tempering
* new published article (preferred reference): Bayesian Network Modeling Applied to Feline Calicivirus Infection Among Cats in Switzerland in Front. Vet. Sci.

## mcmcmabn 0.4:

* update mcmcabn for interaction with abn 2.4

## mcmcabn 0.5:

* change of maintainer 

## mcmcabn 0.6:

* update to be in line with abn 3.0.0

## mcmcabn 0.7:

Bug-fix release; sampler results change. See `BugFixes.md` for details.

* MC3, REV and MBR now use correct Metropolis-Hastings acceptance probabilities
  (proposal and prior ratios multiply the likelihood ratio; exact reverse-move
  proposal probabilities), so the sampler targets the posterior. Validated against
  an exactly enumerated posterior.
* REV and MBR rewritten following Grzegorczyk & Husmeier (2008) and Su & Borsuk (2016):
  parent sets drawn proportional to the local posterior, structural prior included,
  MBR resamples co-parents.
* MC3 proposed no arc reversals unless arcs were retained.
* `CoupledHeatedmcmcabn()`: swap acceptance had the wrong sign; burn-in swaps copied
  instead of exchanging chains.
* `CoupledHeatedmcmcabn()`: the swap acceptance ignored the structural prior
  (wrong for `prior.choice = 2` and `3`).
* `max.parents` can be given per node (vector or list, as in abn) and defaults to the
  values of the score cache (`NULL`); a `max.parents` that does not match the cache is now an
  error (before: chain stuck at score `Inf`, or MC3 out of detailed balance).
* A cyclic `start.dag` is now rejected (it was accepted and cyclic graphs were returned).
* The random start DAG respects retained arcs (could be cyclic or exceed `max.parents`), and a
  start DAG with parent sets not in the score cache is an error (the chain was stuck at score `Inf`).
* `start.dag = "hc"` with `score = "bic"`, `"aic"` or `"mdl"` started from the worst instead of the
  best hill-climbing result.
* Input checks for the user prior (`prior.choice = 3` without `prior.dag`, wrong dimension or
  type, entries outside [0, 1], negative `prior.lambda`).
* `CoupledHeatedmcmcabn()` returned the swap acceptance probability as `alpha`; it is now the
  acceptance probability of the cold chain's move, consistent with `method` and `rejection`.
  `mcmcabn()` reports the correct `heating` for the first returned DAG.
* `query()`: formula terms that are not of the form `child|parent` were silently ignored, and
  formulas without any arc returned 0 or 1; both are now errors.
* Named `start.dag`, `prior.dag` and query matrices are matched by their names (they were read
  by position, so a matrix in another order than `data.dists` was misread).
* `data.dists` must list the variables in the order of the score cache (otherwise all output was
  labelled with the wrong names).
* Clear errors for a `score` not contained in the cache, an invalid `mcmc.scheme` (e.g. no
  returned DAG, non-integer values) and an invalid `start.dag`.
* A parent set missing from the score cache is an error (it had score `Inf`); `n.chains` is checked.
* Non-finite scores in the score cache are an error (they gave `NA`/`Inf` scores or crashed REV/MBR).
* `CoupledHeatedmcmcabn()` returns `swap.acceptance`, the proportion of accepted swaps per pair of
  chains.
* Warnings when a given `prior.dag` overrides an explicit `prior.choice`, and when `prior.lambda` is
  given without `prior.dag`.
* `heating > 1` schedule could get stuck above one for non-integer values.
* `query()`: adjacency-matrix queries failed; `-` terms were counted as present arcs;
  partial name matching.
* `summary()`: `lag.max` ignored; acceptance table broke when all moves were accepted.
* `plot()`: deprecated `aes_string()` removed.
* Input checks for `prob.rev`, `prob.mbr` and `heating` now work.
* `mcmc.2par.asia` and `mcmc.4par.asia` regenerated.
* New (precompiled PDF) vignette "Validating the mcmcabn sampler against an exact posterior": the
  sampling procedure, and how the sampler is tested on synthetic data (enumerated
  posterior, total variation distance, exact transition kernels) and the role of each move.
  Source in `vignettes/src/`.
