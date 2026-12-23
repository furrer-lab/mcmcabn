# Print an mcmcabn object

Prints a short description of a sample from
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) or
[`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).

## Usage

``` r
# S3 method for class 'mcmcabn'
print(x, ...)
```

## Arguments

- x:

  an object of class `mcmcabn`.

- ...:

  not used.

## Value

`x`, invisibly.

## Author

Gilles Kratzer, Reinhard Furrer

## See also

[`summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/summary.md)
for more details.

## Examples

``` r
print(mcmc.2par.asia)
#> Posterior Bayesian network score estimated using MCMC:
#> Steps (total number of iterations): 100900 (1000 burn-in, 99900 after the burn-in)
#> Returned DAGs: 1000 (the state after the burn-in, then one every 100 steps:
#>   99 discarded steps in between)
```
