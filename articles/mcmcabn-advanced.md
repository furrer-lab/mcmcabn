# Advanced use of mcmcabn

This vignette assumes the workflow of the introduction
([`vignette("mcmcabn")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn.md))
and goes through the choices behind it: the model (score, prior,
constraints), the sampler (moves, start DAG, heating, parallel
tempering) and how to check a run. All examples use the asia score
caches shipped with the package and, unless a call shows something else,
the default MCMC scheme (1000 returned DAGs, 4000 burn-in, discarding 15
steps, i.e., a total of 19984 steps). The maximum number of parents is
taken from the cache, the start is a random DAG, the seed is 42, and the
structural prior gives all parent sets of the same size the same prior
probability. As a reference, the run of the introduction:

``` r

library(mcmcabn)
base <- mcmcabn(score.cache = abnCache.2par.asia)
```

## The model

The sampler targets the posterior distribution of the DAGs $`G`$ given
the data $`D`$,
``` math
p(G \mid D) \propto p(D \mid G)\, p(G),
```
where $`p(D \mid G)`$ is the product of the local scores of the score
cache and $`p(G)`$ is the structural prior. A feature $`f`$ of the DAGs
(an arc, several arcs, …) has the posterior probability $`E[f \mid D]`$,
which
[`posteriorFeature()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
estimates by the proportion of sampled DAGs with the feature.

### Score

`score = "mlik"` (the default) uses the log marginal likelihood and
gives the posterior above. A cache built with
`buildScoreCache(..., method = "mle")` also contains `"bic"`, `"aic"`
and `"mdl"`. abn stores them on the deviance scale (smaller is better),
so the sampler targets $`\exp(-\text{score}/2)\, p(G)`$ and reports the
scores as in the cache. This is a score-based weighting of the DAGs (for
`"bic"` an approximation of the posterior for large samples), and so are
the probabilities returned by
[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
and
[`posteriorFeature()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md).

### Structural prior

Three priors are available (`prior.choice`):

1.  the uniform prior: all DAGs are equally probable;
2.  the prior of Koivisto and Sood (2004), the default: all parent sets
    of a node with the same number of parents are equally probable,
    $`p(G) \propto \prod_{i} \binom{n-1}{|G_i|}^{-1}`$ with $`n`$ nodes
    and $`|G_i|`$ parents of node $`i`$. It favors parent sets with very
    few or very many parents;
3.  a user-defined prior (Werhli and Husmeier, 2007), see below.

The two first priors differ in how many arcs they favor:

``` r

unif <- mcmcabn(score.cache = abnCache.2par.asia, prior.choice = 1)
## mean number of arcs of the sampled DAGs
c(uniform = mean(apply(unif$dags, 3, sum)), Koivisto = mean(apply(base$dags, 3, sum)))
#>  uniform Koivisto 
#>     9.52     8.12
```

The user prior is a matrix `prior.dag[child, parent]` of beliefs between
zero and one: 0.5 means no prior knowledge about the arc, values towards
1 a belief in the arc, values towards 0 a belief in its absence. With
$`B`$ this matrix, the prior is
$`p(G) \propto \exp(-\lambda \sum_{i,j} |B_{ij} - G_{ij}|)`$, where
$`\lambda`$ (`prior.lambda`, default one) sets the strength of the
belief. Giving `prior.dag` selects this prior. For example, the belief
that smoking causes lung cancer:

``` r

prior <- matrix(0.5, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
prior["LungCancer", "Smoking"] <- 1
user <- mcmcabn(score.cache = abnCache.2par.asia, prior.dag = prior, prior.lambda = 2)
c(Koivisto = posteriorFeature(base, ~ LungCancer|Smoking),
  user = posteriorFeature(user, ~ LungCancer|Smoking))
#> Koivisto     user 
#>    0.334    0.535
```

### Maximum number of parents and constraints

The cache fixes which parent sets exist: `max.parents` and arcs that are
banned or retained are given to `buildScoreCache()`
(e.g. `dag.banned = ~ Asia|.` bans all parents of `Asia`) and are taken
from the cache by the sampler. A smaller `max.parents` restricts the
cache; with the four-parent cache and `max.parents = 2` the sampler
gives the same DAGs as with the two-parent cache:

``` r

restr <- mcmcabn(score.cache = abnCache.4par.asia, max.parents = 2, mcmc.scheme = c(100, 15, 400))
short <- mcmcabn(score.cache = abnCache.2par.asia, mcmc.scheme = c(100, 15, 400))
identical(restr$dags, short$dags)
#> [1] TRUE
```

## The sampler

### Moves

Each step proposes a change of the current DAG and accepts it with the
Metropolis-Hastings probability, which keeps the posterior invariant.
Three types of moves are used:

- **MC3** (Madigan and York, 1995) adds, removes or reverses one arc. It
  is cheap, but moving between DAGs that are far apart needs many steps
  through improbable DAGs.
- **REV**, the new edge reversal of Grzegorczyk and Husmeier (2008),
  reverses an arc and draws new parent sets for its two nodes.
- **MBR**, the Markov blanket resampling of Su and Borsuk (2016), draws
  new parent sets for a node and its children.

`prob.rev` and `prob.mbr` (default 0.05 each) are the probabilities of
REV and MBR; MC3 is used otherwise. REV and MBR change larger parts of
the DAG but are more expensive, REV alone cannot reach all DAGs, and MBR
alone mixes slowly, so they should be used at low frequency together
with MC3 (a warning is given if `prob.rev + prob.mbr = 1`). The moves of
the run are counted:

``` r

summary(base)$AR
#>     Accepted Rejected Unavailable
#> MC3     2442    11955           0
#> REV      197      606           0
#> MBR      757       27           0
```

`plot(base, mark.moves = TRUE)` marks each returned DAG with the type of
the last move before it (filled if accepted, open if rejected); with
thinning, this is only one of the moves in between.

`Rejected` counts the Metropolis-Hastings rejections; `Unavailable`
counts the moves that could not be proposed (e.g. REV in a DAG without
reversible arc). The complete counts, also for the burn-in, are in
`base$moves`.

### Start DAG

`start.dag = "random"` (the default) draws a random DAG that respects
the cache. `"hc"` starts from the best of 100 greedy hill-climbing
searches on the log posterior, i.e. score plus structural prior (abn’s
searches,
e.g. [`abn::searchHeuristic()`](https://r-bayesian-networks.org/reference/searchHeuristic.html),
use the score alone). Any DAG can be given as an adjacency matrix with
the variable names, for instance the most probable DAG:

``` r

best <- abn::mostProbable(abnCache.2par.asia)$dag
```

``` r

from.best <- mcmcabn(score.cache = abnCache.2par.asia, start.dag = best,
  mcmc.scheme = c(100, 15, 400))
```

The first element of the output is the state at the end of the burn-in
(the start DAG itself without burn-in) and is part of the sample. A good
start DAG is not a draw from the posterior, so a burn-in remains
advisable.

### Checking a run

A trace plot without trend
([`plot()`](https://rdrr.io/r/graphics/plot.default.html)), the
acceptance of the moves and the effective sample size
([`summary()`](https://rdrr.io/r/base/summary.html)) are first checks.
The effective sample size is computed from the scores of the DAGs; the
arcs can mix more slowly than the score. A more direct check is a second
run with another seed and start, comparing the arc probabilities:

``` r

second <- mcmcabn(score.cache = abnCache.2par.asia, seed = 7)
## largest difference of the arc probabilities between the two runs
max(abs(posteriorEdges(base) - posteriorEdges(second)))
#> [1] 0.073
```

The two runs return 1000 DAGs each, worth about 284 independent ones
(effective sample size of the scores). For an arc probability around 0.5
the Monte Carlo standard error is then about 0.03, and the largest of
the 56 differences is a few times that (here 2.5 times). Halving the
error needs four times as many (effective) DAGs: more returned DAGs or
more thinning.

## Heating and parallel tempering

The argument `heating` raises the posterior to a power $`\beta \le 1`$
(a “temperature” $`1/\beta \ge 1`$): a tempered posterior is flatter, so
the chain moves more easily between regions of high probability.

### Annealing during the burn-in

`heating` larger than one is the length of a schedule: at step $`t`$ the
posterior is raised to the power $`1/\max(1, \text{heating} - t + 1)`$,
so the chain starts hot and is cooled down linearly in temperature until
it samples the posterior after `heating` steps. To show the schedule,
the following run has no burn-in and returns every step, so that the
tempered DAGs are returned
([`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
warns about this; the warning is not shown here):

``` r

demo <- mcmcabn(score.cache = abnCache.2par.asia, mcmc.scheme = c(1500, 0, 0), heating = 500)
```

``` r

plot(seq_along(demo$heating), demo$heating, type = "l", log = "y",
  xlab = "step (returned DAG)", ylab = "power of the posterior")
```

![](mcmcabn-advanced_files/figure-html/unnamed-chunk-11-1.png)

While the chain is hot, the scores vary much more and worse DAGs are
accepted; after step 500 the chain samples the posterior:

``` r

plot(demo)
```

![](mcmcabn-advanced_files/figure-html/unnamed-chunk-12-1.png)

In practice, the schedule should end within the burn-in, e.g. with
`heating` equal to the burn-in length; then no returned DAG is tempered:

``` r

anneal <- mcmcabn(score.cache = abnCache.2par.asia, heating = 4000)
range(anneal$heating)
#> [1] 1 1
```

### Constant heating

`heating` between zero and one tempers all steps with this power. The
chain then samples the tempered posterior, not the posterior: the arc
probabilities are flattened (e.g. for an arc that is clearly supported):

``` r

flat <- mcmcabn(score.cache = abnCache.2par.asia, heating = 0.5)
c(posterior = posteriorFeature(base, ~ Dyspnea|Bronchitis),
  tempered = posteriorFeature(flat, ~ Dyspnea|Bronchitis))
#> posterior  tempered 
#>     0.966     0.807
```

This is useful to explore the space of DAGs, not to estimate
probabilities.

### Parallel tempering

[`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
runs `n.chains` chains with powers
$`\beta_j = 1/(1 + \text{heating}\,(j - 1))`$ (Geyer, 1991). Each step
updates every chain and proposes to exchange the states of two chains;
the first chain ($`\beta_1 = 1`$) samples the posterior and is returned.
The hot chains explore, and their DAGs reach the cold chain through the
exchanges.

``` r

pt <- mcmcabnHeated(score.cache = abnCache.2par.asia, heating = 0.5, n.chains = 3)
pt$heating
#> [1] 1.000 0.667 0.500
round(pt$swap.acceptance, 2)
#>      1    2    3
#> 1   NA 0.43 0.19
#> 2 0.43   NA 0.61
#> 3 0.19 0.61   NA
```

The main diagnostic is the acceptance of the exchanges between
neighboring chains: if it is low, the temperatures are too far apart and
`heating` should be smaller. `pt$swap` marks the returned DAGs that came
from an exchange: the exchange proposed in the step just before the DAG
was returned involved the cold chain and was accepted (here 22% of the
returned DAGs). With three chains, two of the three pairs contain the
cold chain, so this proportion is about the sum of the acceptances of
the pairs 1-2 and 1-3 divided by three, here 21%. The cold chain
estimates the same probabilities as
[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md),
up to Monte Carlo error:

``` r

max(abs(posteriorEdges(base) - posteriorEdges(pt)))
#> [1] 0.087
```

Single arcs can mix more slowly than the score, so the effective sample
size of the scores is only a rough guide: the slowest arc here is the
one between `Either` and `Smoking`. In runs of 50000 to 100000 steps of
both samplers (not run here) the arc probabilities agree to within 0.04.

Each step costs `n.chains` steps of
[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md);
parallel tempering pays off for posteriors with several separated modes,
which a single chain leaves rarely.

## Questions to the sample

The functions
[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md),
[`posteriorFeature()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
and
[`posteriorGraphs()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md),
the equivalence classes of DAGs (CPDAG, MPDAG) and the questions they
answer are described in
[`vignette("mcmcabn-queries")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-queries.md),
on an example small enough to compare every answer with its exact value.
For the run above, the sample contains many different DAGs and fewer
classes:

``` r

dags <- posteriorGraphs(base)
classes <- posteriorGraphs(base, type = "mpdag")
c(DAGs = nrow(dags), classes = nrow(classes))
#>    DAGs classes 
#>     326     201
head(dags, 3)
#>   frequency cumulative count score log.bf arcs first
#> 1     0.075      0.075    75 -2230  0.000    7    66
#> 2     0.060      0.135    60 -2230  0.761    7    21
#> 3     0.052      0.187    52 -2230  0.756    7     1
```

## Correctness

The validation vignette (`vignette("mcmcabn-validation")`) describes the
moves in detail and checks the sampler, with and without priors and
heating, against posteriors that are computed exactly by enumerating all
DAGs.

## References

- Geyer, C. J. (1991). Markov chain Monte Carlo maximum likelihood. In
  Computing Science and Statistics: Proceedings of the 23rd Symposium on
  the Interface, 156-163.
- Grzegorczyk, M. and Husmeier, D. (2008). Improving the structure MCMC
  sampler for Bayesian networks by introducing a new edge reversal move.
  Machine Learning, 71(2-3), 265-305.
- Koivisto, M. and Sood, K. (2004). Exact Bayesian structure discovery
  in Bayesian networks. Journal of Machine Learning Research, 5,
  549-573.
- Madigan, D. and York, J. (1995). Bayesian graphical models for
  discrete data. International Statistical Review, 63(2), 215-232.
- Su, C. and Borsuk, M. E. (2016). Improving structure MCMC for Bayesian
  networks through Markov blanket resampling. Journal of Machine
  Learning Research, 17(118), 1-20.
- Werhli, A. V. and Husmeier, D. (2007). Reconstructing gene regulatory
  networks with Bayesian networks by combining expression data with
  multiple sources of prior knowledge. Statistical Applications in
  Genetics and Molecular Biology, 6(1), Article 15.
