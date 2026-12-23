# Changelog

## mcmcabn 1.1.0

### Breaking changes

- [`query()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
  is removed
  ([`?query`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
  explains the replacement): `query(x, formula)` is
  `posteriorFeature(x, formula)` with the same grammar (formulas must be
  one-sided), `query(x)` is `posteriorEdges(x)`.

### Post-processing of the sample

- New function `posteriorEdges(x, type)`: the posterior probabilities,
  for all pairs of nodes, of an arc (`"arc"`, as `query(x)`), of an arc
  directed in the MPDAG of the sampled DAG (`"directed"`), of an arc in
  either direction (`"adjacency"`) and of Markov blanket membership
  (`"blanket"`).
- New function `posteriorFeature(x, feature)`: the posterior probability
  of a feature given by a formula or a matrix (as
  [`query()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md))
  or by any function of a DAG returning `TRUE` or `FALSE` (e.g. a
  directed path, an arc directed in the MPDAG).
- New function `posteriorGraphs(x, type)`: the distinct DAGs (`"dag"`)
  or Markov equivalence classes (`"mpdag"`, as MPDAGs) of the sample
  with their frequencies, cumulative frequencies, scores and log Bayes
  factors against the best DAG; with `window`, only those that the data
  do not distinguish from the best one (Occam’s window).
- New functions
  [`mpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)
  (alias
  [`cpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)):
  the maximally oriented PDAG of a DAG given banned and retained arcs
  (the CPDAG without them);
  [`moralGraph()`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md):
  the moral graph (Markov blankets) of a DAG.
- The output of
  [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
  and
  [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
  contains the banned and retained arcs (`dag.banned`, `dag.retained`)
  and `max.parents` used for sampling.

### Other changes

- The diagonal of the banned arcs of the score cache is ignored: a cache
  built with `abn::buildScoreCache(..., dag.banned = 1 - allow)` (ones
  on the diagonal) was rejected.
- New data `abnCache.sim4`: score cache of the first four nodes of
  `sim5`.
- New vignette “Questions to the sample: edges, features and equivalence
  classes”
  ([`vignette("mcmcabn-queries")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-queries.md)):
  the post-processing functions and the questions they answer, Markov
  equivalence, CPDAG and MPDAG, on a four-node example with exact
  values. The introduction is shorter; the parts of the advanced
  vignette on queries moved there.
- `mcmc.2par.asia` and `mcmc.4par.asia` are regenerated: they contain
  the constraints (same DAGs and scores as before).
- Documentation in US English. Validation vignette: smaller code font,
  linked cross-references.
- Links to the Applied Statistics Group
  (<https://dm3l.uzh.ch/workgroup/furrer>). The development notes
  (`BugFixes.md`, `Improvements.md`, `Design.md`) are in `dev/` of the
  source repository.

## mcmcabn 1.0.0

First release since 0.6 (the bug-fix version 0.7 was not released and is
included here). The sampler now targets the posterior distribution:
results differ from earlier versions. Details of every change are in
`dev/BugFixes.md` and `dev/Improvements.md` of the source repository.
The package moved to <https://github.com/furrer-lab/mcmcabn>. This
version and the following ones were developed with the AI coding
assistant Claude (Anthropic); the maintainer reviewed every change and
is responsible for the package (see the README).

### Breaking changes

- `CoupledHeatedmcmcabn()` is renamed
  [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
  (no alias).
- The argument `data.dists` of
  [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
  and
  [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
  is removed: the distributions are taken from the score cache
  (`score.cache$data.dists`).
- `max.parents` defaults to the value of the score cache (`NULL`) and
  can be given per node (vector or named list, as in abn). A smaller
  value restricts the cache (the result equals the cache that
  [`abn::buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html)
  builds with it); a larger value is an error.
- `mcmc.scheme[1]` is the number of returned DAGs, the first of which is
  the state at the end of the burn-in (101 DAGs were returned for
  `mcmc.scheme[1] = 100`); the total number of steps is
  `mcmc.scheme[3] + (mcmc.scheme[1] - 1) * (mcmc.scheme[2] + 1)`.
- The default `mcmc.scheme` is `c(1000, 15, 4000)`: 1000 DAGs from 19984
  steps, 4000 of them burn-in (it was `c(100, 1000, 1000)`, i.e. 101100
  steps for 101 DAGs).
- `query(mcmcabn = )` is renamed `query(object = )`;
  [`query()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
  requires an object of class `mcmcabn`.
- The output component `data.dist` is renamed `data.dists`; the new
  component `score` records the name of the score.
- `score = "bic"`, `"aic"` and `"mdl"`: the sampled log target is
  `-score/2` (before `-score`, i.e. the squared approximate posterior),
  and the scores are reported on the scale of abn (smaller is better, as
  in
  [`abn::searchHeuristic()`](https://r-bayesian-networks.org/reference/searchHeuristic.html)
  and
  [`abn::fitAbn()`](https://r-bayesian-networks.org/reference/fitAbn.html)),
  no longer with the opposite sign.
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) take this
  into account.

### Sampler correctness

- MC3, REV and MBR use the correct Metropolis-Hastings acceptance
  probabilities (proposal and prior ratios multiply the likelihood
  ratio; exact reverse-move proposal probabilities), so the sampler
  targets the posterior. Validated against an exactly enumerated
  posterior.
- REV and MBR rewritten following Grzegorczyk and Husmeier (2008) and Su
  and Borsuk (2016): parent sets drawn proportionally to the local
  posterior, structural prior included, MBR resamples the co-parents.
- MC3 proposed no arc reversals unless arcs were retained.
- [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md):
  the swap acceptance had the wrong sign and ignored the structural
  prior; swaps during burn-in copied a chain instead of exchanging the
  chains.
- `max.parents` larger or smaller than the cache gave a chain stuck at
  score `Inf` or MC3 out of detailed balance (now restriction or error,
  see above).
- The heating schedule for `heating > 1` could get stuck above one for
  non-integer values, and after the burn-in it advanced once per
  returned DAG instead of once per step (with thinning, tempered DAGs
  were returned); a warning is given if returned DAGs are tempered.
- [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
  draws the move type for each chain also after the burn-in (as in the
  burn-in; all chains shared one draw).
- `start.dag`: a cyclic start DAG was accepted (and cyclic graphs
  returned); the random start DAG could be cyclic or exceed
  `max.parents` with retained arcs; a start DAG with parent sets not in
  the cache left the chain at score `Inf` (now an error);
  `start.dag = "hc"` with `bic`, `aic` or `mdl` started from the worst
  instead of the best hill-climbing result, and failed with banned or
  retained arcs or a per-node `max.parents`
  ([`abn::searchHeuristic()`](https://r-bayesian-networks.org/reference/searchHeuristic.html)
  ignores them): it is now an internal hill climber on the log posterior
  with the MC3 moves of the sampler. Unlike abn’s searches, which use
  the score alone, it maximizes score plus structural prior (the target
  of the sampler). A matrix `start.dag` must contain only zeros and ones
  and have a zero diagonal (it was silently changed). A burn-in is
  advised with `"hc"` or a user-defined start DAG.
- The score cache is checked at the start: every parent set allowed by
  `max.parents` and the banned and retained arcs must be in it, exactly
  once, and no other (REV and MBR draw parent sets from the cache, MC3
  needs all of them). The banned and retained arcs of the cache must be
  0/1 matrices of the right size with a zero diagonal, not
  contradictory, with acyclic retained arcs within `max.parents`
  (non-binary entries were read differently by the cache check and the
  moves).
- An error instead of `NaN` probabilities (REV, MBR) or a silently
  frozen chain (MC3) when extreme but finite scores or `prior.lambda`
  make the log posterior overflow.
- A one-node cache works.
- Named `start.dag`, `prior.dag` and query matrices are matched by their
  names (they were read by position).

### Input checks and output

- Clear errors for a `score` not in the cache, non-finite scores in the
  cache, a parent set missing from the cache, an invalid `mcmc.scheme`
  (e.g. no returned DAG, non-integer values), an invalid `start.dag`,
  `n.chains`, `prob.rev`, `prob.mbr` and `heating`, and for the user
  prior (`prior.choice = 3` without `prior.dag`, wrong dimension or
  type, entries outside \[0, 1\], negative `prior.lambda`); `seed`,
  `prob.rev`, `prob.mbr`, `heating`, `prior.choice` and `prior.lambda`
  must be single finite numbers (`heating = Inf` sampled the prior),
  `verbose` a single logical, `score` a single string, `max.parents`
  finite.
- Warning if `prob.rev + prob.mbr = 1` (no MC3 moves: REV alone is not
  irreducible, MBR alone mixes very slowly).
- Warnings when a given `prior.dag` overrides an explicit
  `prior.choice`, and when `prior.lambda` is given without `prior.dag`.
- [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
  returns `swap.acceptance`, the proportion of accepted swaps per pair
  of chains; `alpha` is now the acceptance probability of the cold
  chain’s move (it was the swap acceptance), consistent with `method`
  and `rejection`.
  [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
  reports the correct `heating` for the first returned DAG. After a
  swap, `method`, `alpha` and `rejection` still describe the cold
  chain’s own move; the new component `swap` marks returned DAGs that
  the cold chain got from another chain.
- The first element of `dags` and `scores` is the state at the end of
  the burn-in (documented as the start DAG): its `method`, `alpha` and
  `rejection` are `NA` (they were a fake accepted MC3 move, counted by
  [`summary()`](https://rdrr.io/r/base/summary.html)).
- New output component `moves`: numbers of proposed, accepted and
  unavailable moves (no valid proposal) per type over all steps of the
  burn-in and the sampling phase (per chain for
  [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)).
  [`summary()`](https://rdrr.io/r/base/summary.html) reports these
  counts after the burn-in (accepted, Metropolis-Hastings rejections,
  unavailable) instead of the last move before each returned DAG; for
  objects of earlier versions it no longer counts the fake first move.
- [`query()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md):
  adjacency-matrix queries failed; `-` terms were counted as present
  arcs; variable names were matched partially, and names containing `.`
  were rewritten so that e.g. `x.1` and `x_1` were confused; terms that
  are not of the form `child|parent` were ignored and formulas without
  any arc returned 0 or 1 (both now errors). Names with `-`, `+`, `|`,
  `:` or spaces can be given in backticks.
- [`summary()`](https://rdrr.io/r/base/summary.html): `lag.max` was
  ignored; the acceptance table broke when all moves were accepted.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): deprecated
  [`aes_string()`](https://ggplot2.tidyverse.org/reference/aes_.html)
  removed; with `bic`, `aic` or `mdl` the best score is the minimum; the
  label of the best score is no longer cut; the density of the scores is
  no longer split by the type of the last move; REV and MBR are no
  longer marked by default: the new argument `mark.moves = TRUE` marks
  the last move before each returned DAG, all three types, accepted
  (filled) and rejected (open); `max.score = TRUE` is titled “Best score
  so far”.

### Performance

- Local scores are looked up through an index of the cache and updated
  incrementally; MC3 counts the neighbors without building them. About
  2.5-3.5 times faster on asia, 10-25 times for networks with 15-20
  nodes; identical samples for the same seed.
- The hill climber of `start.dag = "hc"` rescores only the nodes a move
  changes (about 5 times faster on 15 nodes, same result).

### Data and documentation

- `abnCache.2par.asia`, `abnCache.4par.asia`, `mcmc.2par.asia` and
  `mcmc.4par.asia` are built from a random subsample of 1000 of the 5000
  observations of `asia` and the corrected sampler: with all
  observations the posterior is concentrated on a few DAGs.
- New data set `sim5` (with `dist.sim5`, `dag.sim5`): 75 observations of
  five binary and Gaussian nodes, the data of the validation vignette.
- New (precompiled PDF) vignette “Validating the mcmcabn sampler against
  an exact posterior”: the sampling procedure, and how the sampler is
  tested on synthetic data (enumerated posterior, total variation
  distance, exact transition kernels) and the role of each move. The
  exact transition kernels are also a unit test (with priors and
  heating).
- Vignettes: the user prior and query matrices are `[child, parent]`
  (described transposed), the priors of the package are described
  correctly; the returned components are listed completely. The help
  pages state that with `bic`, `aic` and `mdl` the sample gives
  score-based weights, not posterior probabilities.
- The tests run without the suggested package bnlearn. The FCV analysis
  script (`inst/FCV-analysis`) is kept as written for the article; it
  does not run with the current versions of abn and mcmcabn (see its
  README).
- `NEWS.md` is included in the package.
- Vignettes rewritten: “Getting started with mcmcabn” (the basic
  workflow on asia with default arguments) and “Advanced use of mcmcabn”
  (score, priors, constraints, moves, start DAG, checking a run, heating
  and parallel tempering, queries, landscape of sampled DAGs); both are
  built with the package. The help pages are updated.
- New maintainer Reinhard Furrer; new contributors; website
  <https://furrer-lab.github.io/mcmcabn/> built with pkgdown.

### Internal

- Code style close to the tidyverse style guide (2-space indentation,
  spacing, line length 100); internal functions in camelCase; local copy
  of abn’s
  [`strsplits()`](https://r-bayesian-networks.org/reference/strsplits.html)
  removed.

## mcmcabn 0.6

CRAN release: 2023-09-28

- Updated for abn 3.0.0.

## mcmcabn 0.5

CRAN release: 2022-11-18

- Change of maintainer.

## mcmcabn 0.4

CRAN release: 2021-06-02

- Updated for abn 2.4.

## mcmcabn 0.3

CRAN release: 2020-03-02

- Constraints (banned and retained arcs) are imported from the score
  cache.
- New argument `heating` to increase or decrease the acceptance
  probability.
- New function `CoupledHeatedmcmcabn()` implementing parallel tempering.
- New published article (preferred reference): Bayesian network modeling
  applied to feline calicivirus infection among cats in Switzerland,
  Front. Vet. Sci. (2020) <doi:10.3389/fvets.2020.00073>.

## mcmcabn 0.2

CRAN release: 2019-07-01

- Updated for abn 2.0.

## mcmcabn 0.1

CRAN release: 2019-03-08

- First version: functions
  [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md),
  [`query()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
