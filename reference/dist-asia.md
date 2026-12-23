# The asia data

The `asia` data of Lauritzen and Spiegelhalter (1988) and the
distributions of its variables for abn.

## Usage

``` r
asia
dist.asia
```

## Details

Synthetic data about lung diseases (tuberculosis, lung cancer,
bronchitis) and visits to Asia from Lauritzen and Spiegelhalter (1988),
as provided by the package bnlearn (Scutari, 2010), with the variables
renamed as in abn. The score caches
[`abnCache.2par.asia`](https://furrer-lab.github.io/mcmcabn/reference/abnCache_asia.md)
and
[`abnCache.4par.asia`](https://furrer-lab.github.io/mcmcabn/reference/abnCache_asia.md)
are built from a subsample of 1000 observations.

## Format

- `asia`: a data frame with 5000 observations and 8 variables. Each
  variable is encoded as a factor with levels `"no"` and `"yes"`.

- `dist.asia`: a named list giving the distribution for each node in the
  network (here `"binomial"` for all).

## References

Lauritzen, S. L. and Spiegelhalter, D. J. (1988). Local computations
with probabilities on graphical structures and their application to
expert systems (with discussion). Journal of the Royal Statistical
Society, Series B, 50(2), 157-224.

Scutari, M. (2010). Learning Bayesian networks with the bnlearn R
package. Journal of Statistical Software, 35(3), 1-22.
[doi:10.18637/jss.v035.i03](https://doi.org/10.18637/jss.v035.i03) .

## Examples

``` r
if (FALSE) { # \dontrun{
## This data set was generated using the following code:
data(asia, package = 'bnlearn') # for the dataset

# Renaming columns of the dataset
colnames(asia) <- c("Asia", "Smoking", "Tuberculosis", "LungCancer",
  "Bronchitis", "Either", "XRay", "Dyspnea")

# Defining the distribution list
dist.asia <- list(Asia = "binomial", Smoking = "binomial",
    Tuberculosis = "binomial", LungCancer = "binomial",
    Bronchitis = "binomial", Either = "binomial",
    XRay = "binomial", Dyspnea = "binomial")
} # }
```
