# Synthetic data with five binary and Gaussian nodes

75 observations simulated from the DAG \\A \to B\\, \\A \to C\\, \\B \to
D\\, \\C \to D\\, \\D \to E\\, with binary \\A\\, \\C\\, \\D\\ and
Gaussian \\B\\, \\E\\. The data of the validation vignette: with five
nodes all 29 281 DAGs can be enumerated, so the exact posterior is
available to check the sampler. `abnCache.sim4` is the score cache of
the first four nodes, small enough to enumerate all 543 DAGs (used by
the tests of the post-processing functions).

## Usage

``` r
sim5
dist.sim5
dag.sim5
abnCache.sim4
```

## Format

- `sim5`: a data frame with 75 observations of `A`, `C`, `D` (factors
  with levels `"0"`, `"1"`) and `B`, `E` (numeric).

- `dist.sim5`: named list of the distributions (`"binomial"`,
  `"gaussian"`).

- `dag.sim5`: adjacency matrix of the data-generating DAG
  (`dag[child, parent] = 1`).

- `abnCache.sim4`: score cache (log marginal likelihoods `mlik`) of the
  nodes `A`, `B`, `C`, `D` with all parent sets, built with
  `abn::buildScoreCache(data.df = sim5[, 1:4], data.dists = dist.sim5[1:4], max.parents = 3)`.

## Details

The data were simulated with


    set.seed(11)
    n <- 75
    A <- rbinom(n, 1, 0.5)
    B <- rnorm(n, -0.7 + 1.4 * A)
    C <- rbinom(n, 1, ifelse(A == 1, 0.25, 0.75))
    D <- rbinom(n, 1, plogis(-0.5 + 1.2 * B - 1.5 * C))
    E <- rnorm(n, 1.2 * D)
    sim5 <- data.frame(A = factor(A), B, C = factor(C), D = factor(D), E)

## See also

`vignette("mcmcabn-validation", package = "mcmcabn")`

## Examples

``` r
## four nodes: the shipped cache
out4 <- mcmcabn(abnCache.sim4, mcmc.scheme = c(500, 9, 500))
round(posteriorEdges(out4), 2)
#>      A    B    C    D
#> A 0.00 0.54 0.48 0.14
#> B 0.46 0.00 0.00 0.34
#> C 0.49 0.02 0.00 0.27
#> D 0.14 0.57 0.38 0.00

if (FALSE) { # \dontrun{
## requires INLA for abn::buildScoreCache()
cache <- abn::buildScoreCache(data.df = sim5, data.dists = dist.sim5, max.parents = 4)
out <- mcmcabn(cache, mcmc.scheme = c(1000, 9, 1000), prior.choice = 1)
round(posteriorEdges(out), 2)
} # }
```
