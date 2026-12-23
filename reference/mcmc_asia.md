# Pre-computed `mcmcabn` samples for the asia data

Samples of 1000 DAGs from
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) for
the score caches
[`abnCache.2par.asia`](https://furrer-lab.github.io/mcmcabn/reference/abnCache_asia.md)
and
[`abnCache.4par.asia`](https://furrer-lab.github.io/mcmcabn/reference/abnCache_asia.md):
burn-in of 1000 steps, the state at its end and then a DAG every 100
steps (99 discarded steps in between; about \\10^5\\ steps), MC3 with 3%
REV and 3% MBR moves, Koivisto prior, random start DAG. Used in examples
and vignettes.

## Usage

``` r
mcmc.2par.asia
mcmc.4par.asia
```

## Format

Objects of class `mcmcabn`, see
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md).

## See also

[`abnCache.2par.asia`](https://furrer-lab.github.io/mcmcabn/reference/abnCache_asia.md),
[`asia`](https://furrer-lab.github.io/mcmcabn/reference/dist-asia.md)

## Examples

``` r
## Scores with at most 2 and at most 4 parents per node
plot(density(mcmc.4par.asia$scores), main = "")
lines(density(mcmc.2par.asia$scores), col = 2)


## Posterior probabilities of the arcs (rows: children, columns: parents)
round(posteriorEdges(mcmc.2par.asia), 2)
#>              Asia Smoking Tuberculosis LungCancer Bronchitis Either XRay
#> Asia         0.00    0.01         0.07       0.01       0.00   0.01 0.00
#> Smoking      0.01    0.00         0.02       0.18       0.37   0.42 0.01
#> Tuberculosis 0.09    0.01         0.00       0.16       0.00   0.14 0.01
#> LungCancer   0.01    0.29         0.22       0.00       0.01   0.20 0.01
#> Bronchitis   0.01    0.63         0.02       0.00       0.00   0.00 0.00
#> Either       0.00    0.10         0.85       0.80       0.00   0.00 0.04
#> XRay         0.02    0.01         0.22       0.17       0.00   0.91 0.00
#> Dyspnea      0.00    0.00         0.04       0.01       0.97   0.95 0.00
#>              Dyspnea
#> Asia            0.01
#> Smoking         0.00
#> Tuberculosis    0.01
#> LungCancer      0.04
#> Bronchitis      0.03
#> Either          0.01
#> XRay            0.01
#> Dyspnea         0.00

if (FALSE) { # \dontrun{
## The objects were generated with the following code (makedata/makedata.R):
mcmc.2par.asia <- mcmcabn(score.cache = abnCache.2par.asia, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random", prob.rev = 0.03,
  prob.mbr = 0.03, prior.choice = 2)
mcmc.4par.asia <- mcmcabn(score.cache = abnCache.4par.asia, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random", prob.rev = 0.03,
  prob.mbr = 0.03, prior.choice = 2)
} # }
```
