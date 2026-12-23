# Posterior probabilities of the edges between all pairs of nodes

For every pair of nodes, the proportion of the sampled DAGs that have an
arc, a directed arc of their MPDAG, an arc in either direction, or that
put the two nodes into each other's Markov blanket.

## Usage

``` r
posteriorEdges(x, type = c("arc", "directed", "adjacency", "blanket"),
               max.parents = c("ignore", "flag", "strict"))
```

## Arguments

- x:

  an object of class `mcmcabn`, the output of
  [`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) or
  [`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).

- type:

  the edge feature, see details.

- max.parents:

  only for `type = "directed"`: `"ignore"` (the default) uses the MPDAGs
  given the banned and retained arcs; `"flag"` also reports whether a
  maximal number of parents that differs between the nodes excludes some
  DAGs of the classes of the sample, see details; `"strict"` is not
  implemented yet.

## Details

Every value is the average over the sampled DAGs (`x$dags`: the state at
the end of the burn-in and the returned DAGs) of a property of each DAG.
Each sampled DAG is a valid DAG, so these are proper posterior
probabilities, unlike, e.g., arcs counted over DAGs fitted to bootstrap
samples, whose thresholded frequencies need not form a DAG. The types
answer different questions:

- `"arc"`:

  `m[i, j]`: the probability of the arc `j -> i` (as `query(x)` of
  version 1.0.0). It depends on the direction of arcs that the data
  cannot determine: Markov equivalent DAGs encode the same conditional
  independences but differ in the direction of some arcs, so a
  probability around one half may stand for a well supported dependence
  whose direction is unknown.

- `"directed"`:

  `m[i, j]`: the probability that the arc `j -> i` is directed in the
  MPDAG of the sampled DAG
  ([`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)
  with the banned and retained arcs of `x`), i.e., that all DAGs of its
  class have this arc. The probability that the edge between `i` and `j`
  is present but undirected is `a - m - t(m)` with `a` the result for
  `type = "adjacency"`.

- `"adjacency"`:

  `m[i, j] = m[j, i]`: the probability of an arc between `i` and `j` in
  either direction (the skeleton): a direct dependence that no subset of
  the other nodes explains. The same for all DAGs of a class.

- `"blanket"`:

  `m[i, j] = m[j, i]`: the probability that `j` is in the Markov blanket
  of `i` (the moral graph,
  [`moralGraph`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md)):
  `i` and `j` are dependent given all other nodes. It includes the other
  parents of the children of `i`, without an arc to `i`. The same for
  all DAGs of a class; no information on directions.

With `max.parents = "flag"` and a maximal number of parents that differs
between the nodes, some DAGs of the class of a sampled DAG may have more
parents than allowed; then an edge reported as undirected may in fact be
directed by `max.parents`. The attribute `max.parents.split` gives the
proportion of such sampled DAGs, and a warning is given if it is
positive. A maximal number of parents that is the same for all nodes
never excludes only part of a class (it is 0 then).

For samples drawn with `score = "bic"`, `"aic"` or `"mdl"` the values
are score-based weights rather than posterior probabilities (see `score`
in [`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)).

## Value

A square matrix `[child, parent]` (symmetric for `"adjacency"` and
`"blanket"`) named by the variables, with, for `type = "directed"` and
`max.parents = "flag"`, the attribute `max.parents.split`.

## See also

[`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md),
[`moralGraph`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md)

## Examples

``` r
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))
arc <- posteriorEdges(out)
adj <- posteriorEdges(out, "adjacency")
dir <- posteriorEdges(out, "directed")
round(arc, 2)
#>      A    B    C    D
#> A 0.00 0.56 0.48 0.13
#> B 0.45 0.00 0.00 0.33
#> C 0.49 0.02 0.00 0.25
#> D 0.13 0.57 0.40 0.00
round(adj, 2)
#>      A    B    C    D
#> A 0.00 1.00 0.97 0.26
#> B 1.00 0.00 0.02 0.90
#> C 0.97 0.02 0.00 0.64
#> D 0.26 0.90 0.64 0.00
round(dir, 2)
#>      A    B    C    D
#> A 0.00 0.27 0.27 0.03
#> B 0.00 0.00 0.00 0.00
#> C 0.03 0.00 0.00 0.03
#> D 0.02 0.25 0.25 0.00
round(adj - dir - t(dir), 2)   # edges present but undirected in the MPDAG
#>      A    B    C    D
#> A 0.00 0.73 0.68 0.21
#> B 0.73 0.00 0.02 0.65
#> C 0.68 0.02 0.00 0.36
#> D 0.21 0.65 0.36 0.00
round(posteriorEdges(out, "blanket"), 2)
#>      A    B    C    D
#> A 0.00 1.00 0.97 0.29
#> B 1.00 0.00 0.54 0.90
#> C 0.97 0.54 0.00 0.64
#> D 0.29 0.90 0.64 0.00
```
