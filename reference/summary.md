# Summarize an mcmcabn object

Summary statistics and diagnostics of a sample from
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) or
[`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).

## Usage

``` r
# S3 method for class 'mcmcabn'
summary(object, quantiles = c(0.025, 0.25, 0.5, 0.75, 0.975),
  lag.max = 10, ...)
```

## Arguments

- object:

  an object of class `mcmcabn`.

- quantiles:

  probabilities of the quantiles of the scores, between zero and one.

- lag.max:

  maximum lag of the autocorrelations of the scores (see
  [`acf`](https://rdrr.io/r/stats/acf.html)).

- ...:

  not used.

## Value

An object of class `summary.mcmcabn`: a list with the `mcmcabn` object
(`object`), the quantiles of the scores (`quant`), the numbers of
accepted, rejected and unavailable moves of each type after the burn-in
(`AR`; all steps, discarded ones included, of the cold chain for
[`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md);
`Rejected` counts Metropolis-Hastings rejections, `Unavailable` the
moves without a valid proposal, see `moves` in
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md); for
objects of earlier versions only accepted and rejected, and only the
last move before each returned DAG) and the autocorrelations of the
scores of the returned DAGs (`acf`). Its print method
([`print.summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/print-summary.md))
adds the total number of steps (iterations), the numbers of burn-in
steps, of returned DAGs and of discarded steps between two of them, the
best score (the maximum for `"mlik"`, the minimum for `"bic"`, `"aic"`
and `"mdl"`), the mean and standard deviation of the scores, the
acceptance rate and the effective sample size of the scores
([`coda::effectiveSize()`](https://rdrr.io/pkg/coda/man/effectiveSize.html)).

## Author

Gilles Kratzer, Reinhard Furrer

## See also

[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md),
[`plot.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/plot.md).

## Examples

``` r
summary(mcmc.2par.asia)
#> MCMC summary:
#> Steps (total number of iterations): 100900 (1000 burn-in, 99900 after the burn-in)
#> Returned DAGs: 1000 (the state after the burn-in, then one every 100 steps:
#>   99 discarded steps in between)
#> 
#> Scores of the 1000 returned DAGs:
#> Maximum score: -2229.53
#> Empirical mean: -2231.548
#> Empirical standard deviation: 1.794862
#> Quantiles:
#>              0.025     0.25       0.5      0.75    0.975
#> BN score -2236.286 -2232.38 -2230.907 -2230.291 -2229.53
#> 
#> Moves of all 99900 steps after the burn-in (not only of the returned DAGs):
#> Global acceptance rate: 0.1942843
#>     Accepted Rejected Unavailable
#> MC3    15785    78115           0
#> REV      713     2245           0
#> MBR     2911      131           0
#> 
#> From the scores of the returned DAGs:
#> Effective sample size (adjusted for autocorrelation): 855.4819
#> Autocorrelations by lag (in returned DAGs):
#>     0         1          2           3          4          5          6
#> acf 1 0.1561715 0.02621614 -0.07620842 -0.0456614 -0.0204064 0.04990794
#>              7          8           9          10
#> acf 0.05637863 0.06738692 -0.03100439 0.007403229
summary(mcmc.2par.asia, quantiles = c(0.05, 0.95), lag.max = 5)
#> MCMC summary:
#> Steps (total number of iterations): 100900 (1000 burn-in, 99900 after the burn-in)
#> Returned DAGs: 1000 (the state after the burn-in, then one every 100 steps:
#>   99 discarded steps in between)
#> 
#> Scores of the 1000 returned DAGs:
#> Maximum score: -2229.53
#> Empirical mean: -2231.548
#> Empirical standard deviation: 1.794862
#> Quantiles:
#>               0.05     0.95
#> BN score -2235.277 -2229.53
#> 
#> Moves of all 99900 steps after the burn-in (not only of the returned DAGs):
#> Global acceptance rate: 0.1942843
#>     Accepted Rejected Unavailable
#> MC3    15785    78115           0
#> REV      713     2245           0
#> MBR     2911      131           0
#> 
#> From the scores of the returned DAGs:
#> Effective sample size (adjusted for autocorrelation): 855.4819
#> Autocorrelations by lag (in returned DAGs):
#>     0         1          2           3          4          5
#> acf 1 0.1561715 0.02621614 -0.07620842 -0.0456614 -0.0204064
```
