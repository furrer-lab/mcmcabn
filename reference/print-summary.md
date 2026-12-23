# Print the summary of an mcmcabn object

Prints the result of
[`summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/summary.md):
the total number of steps (iterations) and the returned DAGs; the scores
of the returned DAGs; the moves of all steps after the burn-in (not only
of the returned DAGs), with the global acceptance rate; and, from the
scores of the returned DAGs, the effective sample size and the
autocorrelations.

## Usage

``` r
# S3 method for class 'summary.mcmcabn'
print(x, ...)
```

## Arguments

- x:

  an object of class `summary.mcmcabn`.

- ...:

  further arguments passed to
  [`format()`](https://rdrr.io/r/base/format.html) and
  [`print()`](https://rdrr.io/r/base/print.html), e.g. `digits`.

## Value

`x`, invisibly.

## Author

Gilles Kratzer, Reinhard Furrer

## See also

[`summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/summary.md).

## Examples

``` r
s <- summary(mcmc.2par.asia)
print(s, digits = 3)
#> MCMC summary:
#> Steps (total number of iterations): 100900 (1000 burn-in, 99900 after the burn-in)
#> Returned DAGs: 1000 (the state after the burn-in, then one every 100 steps:
#>   99 discarded steps in between)
#> 
#> Scores of the 1000 returned DAGs:
#> Maximum score: -2229.53
#> Empirical mean: -2231.548
#> Empirical standard deviation: 1.79
#> Quantiles:
#>          0.025  0.25   0.5  0.75 0.975
#> BN score -2236 -2232 -2231 -2230 -2230
#> 
#> Moves of all 99900 steps after the burn-in (not only of the returned DAGs):
#> Global acceptance rate: 0.194
#>     Accepted Rejected Unavailable
#> MC3    15785    78115           0
#> REV      713     2245           0
#> MBR     2911      131           0
#> 
#> From the scores of the returned DAGs:
#> Effective sample size (adjusted for autocorrelation): 855
#> Autocorrelations by lag (in returned DAGs):
#>     0     1      2       3       4       5      6      7      8      9     10
#> acf 1 0.156 0.0262 -0.0762 -0.0457 -0.0204 0.0499 0.0564 0.0674 -0.031 0.0074
```
