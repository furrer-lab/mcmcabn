# Plot an mcmcabn object

Trace plot of the scores of the DAGs sampled by
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) or
[`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).

## Usage

``` r
# S3 method for class 'mcmcabn'
plot(x, max.score = FALSE, mark.moves = FALSE, ...)
```

## Arguments

- x:

  an object of class `mcmcabn`.

- max.score:

  logical; if `TRUE`, the cumulative best score is plotted instead: the
  cumulative maximum for `"mlik"`, the cumulative minimum for `"bic"`,
  `"aic"` and `"mdl"` (smaller is better), titled "Best score so far".

- mark.moves:

  logical; if `TRUE`, the trace plot marks each returned DAG with the
  type of the last move before it (MC3, REV or MBR, by color), filled if
  this move was accepted and open if it was rejected. With thinning this
  is only one of the `thinning + 1` moves between two returned DAGs; the
  counts of all moves are given by
  [`summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/summary.md).
  Not used with `max.score = TRUE`.

- ...:

  not used.

## Details

The plot is built with ggplot2, ggpubr and cowplot. The trace plot shows
the scores of the returned DAGs, with their density on the right; the
dashed line and its label give the best score.

## Value

The plot is drawn; the `ggplot` object is returned invisibly.

## Author

Gilles Kratzer, Reinhard Furrer

## See also

[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md),
[`summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/summary.md).

## Examples

``` r
## Trace plot of the scores
plot(mcmc.2par.asia)


## Last move before each returned DAG
plot(mcmc.2par.asia, mark.moves = TRUE)


## Cumulative best score
plot(mcmc.2par.asia, max.score = TRUE)
```
