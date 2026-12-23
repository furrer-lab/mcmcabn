# Getting started with mcmcabn

A Bayesian network describes how variables depend on each other with a
directed acyclic graph (DAG): an arc `A -> B` says that `B` depends
directly on `A`. Learning the DAG from data usually gives one “best”
network, but with limited data many networks fit the data almost equally
well. `mcmcabn` samples networks from their posterior distribution, so
that one can ask **how sure we are about each arc**, instead of trusting
a single network.

The workflow has three steps:

1.  compute the scores of all parent sets with
    [`abn::buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html),
2.  sample DAGs with
    [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md),
3.  ask questions to the sample with
    [`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md),
    [`posteriorFeature()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
    and
    [`posteriorGraphs()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md).

## The example: asia

The `asia` data (Lauritzen and Spiegelhalter, 1988) are a small, made-up
medical example with eight binary variables: a visit to Asia and smoking
are risk factors for tuberculosis, lung cancer and bronchitis; the
variable `Either` is “tuberculosis or lung cancer”, which shows on an
X-ray, and dyspnea (shortness of breath) is caused by `Either` or
bronchitis. The network that generated the data is:

``` r

library(ggdag)
true.dag <- dagify(Tuberculosis ~ Asia, LungCancer ~ Smoking, Bronchitis ~ Smoking,
  Either ~ Tuberculosis + LungCancer, XRay ~ Either, Dyspnea ~ Either + Bronchitis)
ggdag_classic(true.dag, size = 5) + theme_dag_blank()
```

![](mcmcabn_files/figure-html/unnamed-chunk-1-1.png)

## Step 1: the score cache

[`buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html)
from `abn` computes the score (here the log marginal likelihood) of
every node with every possible set of parents, up to a maximum number of
parents. The package ships the cache for a random subsample of 1000 of
the 5000 observations, with at most two parents per node; it was
computed with:

``` r

library(abn)
set.seed(1)
asia.sub <- asia[sample(nrow(asia), 1000), ]
abnCache.2par.asia <- buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 2)
```

## Step 2: sampling DAGs

``` r

library(mcmcabn)
samp <- mcmcabn(score.cache = abnCache.2par.asia)
```

Only the score cache needs to be given; everything else has a default:
1000 returned DAGs after a burn-in of 4000 steps, discarding 15 steps
between them, the log marginal likelihood as score, the maximum number
of parents of the cache, a random start DAG, and a structural prior that
gives all parent sets of the same size the same probability (see
[`vignette("mcmcabn-advanced")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-advanced.md)
for these choices). The scores of the sampled DAGs should fluctuate
around a stable level, without trend; `summary(samp)` gives more
diagnostics, among them the effective sample size, the number of
independent DAGs the sample is worth:

``` r

plot(samp)
```

![](mcmcabn_files/figure-html/unnamed-chunk-4-1.png)

``` r

coda::effectiveSize(samp$scores)
#> var1 
#>  284
```

## Step 3: questions to the sample

Every question is answered by the proportion of sampled DAGs that have
the property asked for, an estimate of its posterior probability. **Are
smoking and bronchitis directly linked, and in which direction does the
arc point?** A formula `~ child|parent` asks for an arc:

``` r

posteriorFeature(samp, ~ Bronchitis|Smoking)
#> [1] 0.627
posteriorFeature(samp, ~ Smoking|Bronchitis)
#> [1] 0.373
```

The arc points from Smoking to Bronchitis in 63% and in the opposite
direction in 37% of the DAGs; together, the two variables are directly
connected in 100% of them. The data are sure about the dependence, but
not about its direction: observational data often cannot tell the
direction of an arc. (An arc describes how the joint distribution
factorizes; it is not by itself a causal statement.)
[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
answers such questions for all pairs of nodes at once, e.g. whether two
nodes are directly connected:

``` r

round(posteriorEdges(samp, "adjacency"), 2)
#>              Asia Smoking Tuberculosis LungCancer Bronchitis Either XRay
#> Asia         0.00    0.02         0.12       0.02       0.01   0.01 0.01
#> Smoking      0.02    0.00         0.02       0.52       1.00   0.48 0.01
#> Tuberculosis 0.12    0.02         0.00       0.40       0.02   1.00 0.23
#> LungCancer   0.02    0.52         0.40       0.00       0.01   1.00 0.19
#> Bronchitis   0.01    1.00         0.02       0.01       0.00   0.01 0.00
#> Either       0.01    0.48         1.00       1.00       0.01   0.00 0.94
#> XRay         0.01    0.01         0.23       0.19       0.00   0.94 0.00
#> Dyspnea      0.00    0.00         0.07       0.03       1.00   0.98 0.00
#>              Dyspnea
#> Asia            0.00
#> Smoking         0.00
#> Tuberculosis    0.07
#> LungCancer      0.03
#> Bronchitis      1.00
#> Either          0.98
#> XRay            0.00
#> Dyspnea         0.00
```

## One best DAG or a sample?

[`abn::mostProbable()`](https://r-bayesian-networks.org/reference/mostProbable.html)
finds the single DAG with the highest posterior probability (with the
default prior of the sampler, `prior.choice = 2`). How much of the
sample is it?

``` r

best <- abn::mostProbable(abnCache.2par.asia, prior.choice = 2)$dag
```

``` r

posteriorFeature(samp, function(dag) all(dag == best))
#> [1] 0.075
```

Many DAGs describe the same conditional independences and differ only in
the direction of some arcs; they are *Markov equivalent* and form an
equivalence class, which the data can hardly split up.
[`posteriorGraphs()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md)
lists the distinct DAGs or, with `type = "mpdag"`, the equivalence
classes of the sample with their frequencies:

``` r

dags <- posteriorGraphs(samp)
classes <- posteriorGraphs(samp, type = "mpdag")
c(DAGs = nrow(dags), classes = nrow(classes))
#>    DAGs classes 
#>     326     201
head(classes[, c("frequency", "n.dags", "edges", "undirected")], 3)
#>   frequency n.dags edges undirected
#> 1     0.157      3     7          2
#> 2     0.075      1     7          0
#> 3     0.055      3     8          2
## the class of the best DAG
which(sapply(1:nrow(classes), function(k)
  identical(unname(cpdag(best)), unname(attr(classes, "graphs")[, , k]))))
#> [1] 2
```

The best DAG is 8% of the sample. Its class contains no other DAG (all
its arcs are directed in its CPDAG) and is the class of rank 2. The most
probable class is a different one: with 3 DAGs of nearly the same score
it has a probability of 16%. The single best DAG is therefore not even
part of the most probable class. Conclusions should rest on the
probabilities of the features of interest rather than on one network,
and on features that the data can determine.

## Further reading

- [`vignette("mcmcabn-queries")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-queries.md):
  all questions to the sample, i.e. edges, directions, Markov blankets,
  equivalence classes (CPDAG, MPDAG) and arbitrary features, on an
  example small enough to compare every answer with its exact value.
- [`vignette("mcmcabn-advanced")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-advanced.md):
  the choices of the model and of the sampler (scores, priors,
  constraints, moves, start DAG, heating and parallel tempering) and how
  to check a run.
- `vignette("mcmcabn-validation")`: the sampling procedure and its
  validation against exactly computed posteriors.

## References

- Lauritzen, S. and Spiegelhalter, D. (1988). Local computations with
  probabilities on graphical structures and their application to expert
  systems. Journal of the Royal Statistical Society, Series B, 50(2),
  157-224.
- Kratzer, G. and Furrer, R. (2019). Is a single unique Bayesian network
  enough to accurately represent your data? arXiv preprint
  arXiv:1902.06641.
