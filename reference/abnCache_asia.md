# Caches of precomputed scores for the asia data

Caches of local scores for a random subsample of 1000 of the 5000
observations of the
[`asia`](https://furrer-lab.github.io/mcmcabn/reference/dist-asia.md)
data, with at most two and at most four parents per node.

## Usage

``` r
abnCache.2par.asia
abnCache.4par.asia
```

## Format

Objects of class `abnCache` computed with
[buildScoreCache](https://r-bayesian-networks.org/reference/buildScoreCache.html)
from the package abn (method `"bayes"`, default priors); they contain,
among others, the scores `mlik`, `aic`, `bic`, `mdl`, the distributions
`data.dists` and the data `data.df` (the subsample).

- `abnCache.2par.asia`: at most two parents per node (232 parent sets).

- `abnCache.4par.asia`: at most four parents per node (792 parent sets).

With all 5000 observations the posterior is concentrated on a few DAGs
that differ only in the direction of some arcs; with the subsample
several arcs have posterior probabilities between 0.1 and 0.9.

## See also

[`mcmc.2par.asia`](https://furrer-lab.github.io/mcmcabn/reference/mcmc_asia.md),
[`asia`](https://furrer-lab.github.io/mcmcabn/reference/dist-asia.md)

## Examples

``` r
if (FALSE) { # \dontrun{
## The objects were generated with the following code (makedata/makedata.R):
set.seed(1)
asia.sub <- asia[sample(nrow(asia), 1000), ]
abnCache.2par.asia <- abn::buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 2)
abnCache.4par.asia <- abn::buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 4)
} # }
```
