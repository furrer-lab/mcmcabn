# Distinct DAGs or equivalence classes of the sample and their frequencies

The distinct DAGs of the sample, or their Markov equivalence classes
represented by MPDAGs, ordered by decreasing frequency: the posterior
distribution over DAGs or over classes as estimated by the sample.

## Usage

``` r
posteriorGraphs(x, type = c("dag", "mpdag"), max.parents = c("ignore", "flag", "strict"),
                window = NULL)
```

## Arguments

- x:

  an object of class `mcmcabn`, the output of
  [`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) or
  [`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).

- type:

  `"dag"`: the distinct DAGs; `"mpdag"`: the distinct MPDAGs of the
  sampled DAGs
  ([`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)
  with the banned and retained arcs of `x`), i.e. the classes of Markov
  equivalent DAGs that respect these arcs.

- max.parents:

  only for `type = "mpdag"`: `"ignore"` (the default); `"flag"` adds a
  column that says whether a maximal number of parents that differs
  between the nodes excludes some DAGs of the class, see
  [`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md);
  `"strict"` is not implemented yet.

- window:

  `NULL` (the default) or a non-negative number: keep only the DAGs or
  classes whose log Bayes factor against the best sampled DAG (column
  `log.bf`) is at most `window` (Occam's window), see details.

## Details

All DAGs of `x$dags` are used (the state at the end of the burn-in and
the returned DAGs). The frequency of a DAG estimates its posterior
probability; the frequency of a class, the sum of the frequencies of its
sampled DAGs, estimates the posterior probability of the class. Markov
equivalent DAGs encode the same conditional independences and are hardly
distinguished by the data, so the posterior is often spread over several
DAGs of a class: the classes are fewer and more probable than the DAGs,
and the most probable class is what the data determine best. The scores
of abn are not exactly score equivalent, so the DAGs of a class have
different (but similar) scores; `score.min` and `score.max` show their
range among the sampled DAGs.

The column `log.bf` is the natural log of the Bayes factor of the best
sampled DAG against the DAG (for a class: against its best sampled DAG),
i.e. the difference of their log marginal likelihoods. For
`score = "bic"`, `"aic"` or `"mdl"` it is half the difference of the
scores, the difference of the log targets of the sampler; for BIC an
approximation of the log Bayes factor. It measures the evidence of the
data alone and does not include the structural prior, so that the
ordering by `log.bf` may differ from the ordering by frequency. On the
scale of Kass and Raftery (1995), a log Bayes factor below 1 is "not
worth more than a bare mention", 1 to 3 "positive", 3 to 5 "strong" and
above 5 "very strong" evidence. With `window = 1`, the result contains
the DAGs or classes that the data cannot distinguish from the best one;
this is Occam's window of Madigan and Raftery (1994), there defined with
posterior odds, which coincide with the Bayes factors for a uniform
prior. Only sampled DAGs are considered: a DAG of the window that was
never sampled is missing, which is unlikely for a DAG nearly as good as
the best one in a sample long enough.

For samples drawn with `score = "bic"`, `"aic"` or `"mdl"` the
frequencies are score-based weights rather than posterior probabilities
(see `score` in
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)).

## Value

A data.frame with one row per distinct graph, ordered by decreasing
frequency (ties: by first occurrence), with the columns

- frequency, count:

  the proportion and the number of sampled DAGs (of the class).

- cumulative:

  the cumulative sum of `frequency` over the rows: the proportion of the
  sampled DAGs that belong to this or a more frequent row (of the rows
  kept by `window`).

- score:

  (`"dag"`) the score of the DAG, on the scale of the cache.

- arcs:

  (`"dag"`) the number of arcs.

- n.dags:

  (`"mpdag"`) the number of distinct sampled DAGs of the class.

- score.min, score.max:

  (`"mpdag"`) the smallest and largest score of the sampled DAGs of the
  class.

- log.bf:

  the log Bayes factor of the best sampled DAG against the DAG (the best
  sampled DAG of the class), see details; 0 for the best one.

- edges, undirected:

  (`"mpdag"`) the number of edges of the MPDAG and of its undirected
  edges.

- first:

  the index in `x$dags` of the first sampled DAG (of the class), e.g.
  `x$dags[, , first]` is a DAG of the row; 1 is the state at the end of
  the burn-in.

- max.parents.split:

  (`"mpdag"` with `max.parents = "flag"`) whether the class contains
  DAGs with more parents than `x$max.parents` allows.

The attribute `graphs` is an array `[child, parent, k]` with the DAGs or
MPDAGs in the order of the rows (for an MPDAG, an undirected edge has a
one in both directions), the attribute `type` the type.

## References

Kass, R. E. and Raftery, A. E. (1995). Bayes factors. Journal of the
American Statistical Association, 90(430), 773-795.

Madigan, D. and Raftery, A. E. (1994). Model selection and accounting
for model uncertainty in graphical models using Occam's window. Journal
of the American Statistical Association, 89(428), 1535-1546.

## See also

[`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md),
[`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md),
[`posteriorFeature`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)

## Examples

``` r
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))
dags <- posteriorGraphs(out)
head(dags)
#>   frequency cumulative count     score      log.bf arcs first
#> 1     0.108      0.108   108 -240.9878 0.292595858    4     1
#> 2     0.092      0.200    92 -240.6953 0.000000000    4   134
#> 3     0.089      0.289    89 -240.6964 0.001166602    4   129
#> 4     0.073      0.362    73 -240.9889 0.293630200    4    21
#> 5     0.056      0.418    56 -241.1674 0.472102868    3    18
#> 6     0.056      0.474    56 -241.2224 0.527197868    3    19
classes <- posteriorGraphs(out, "mpdag")
head(classes)
#>   frequency cumulative count n.dags score.min score.max    log.bf edges
#> 1     0.232      0.232   232      3 -241.0665 -240.6953 0.0000000     4
#> 2     0.231      0.463   231      3 -241.0440 -240.9878 0.2925959     4
#> 3     0.217      0.680   217      4 -241.2224 -240.8524 0.1571475     3
#> 4     0.078      0.758    78      8 -243.7284 -242.5757 1.8804294     4
#> 5     0.054      0.812    54      4 -242.8226 -242.7657 2.0704915     3
#> 6     0.032      0.844    32      8 -244.6537 -244.5939 3.8986507     4
#>   undirected first
#> 1          2   129
#> 2          2     1
#> 3          3    15
#> 4          4    13
#> 5          3    10
#> 6          4     4
attr(classes, "graphs")[, , 1]   # the MPDAG of the most frequent class
#>   A B C D
#> A 0 1 1 0
#> B 0 0 0 1
#> C 0 0 0 1
#> D 0 1 1 0
## the classes that the data cannot distinguish from the best one
posteriorGraphs(out, "mpdag", window = 1)
#>   frequency cumulative count n.dags score.min score.max    log.bf edges
#> 1     0.232      0.232   232      3 -241.0665 -240.6953 0.0000000     4
#> 2     0.231      0.463   231      3 -241.0440 -240.9878 0.2925959     4
#> 3     0.217      0.680   217      4 -241.2224 -240.8524 0.1571475     3
#>   undirected first
#> 1          2   129
#> 2          2     1
#> 3          3    15
```
