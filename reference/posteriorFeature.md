# Posterior probability of a feature of the DAG

The proportion of the sampled DAGs that have a feature: given arcs
present or absent (formula or matrix), or any property of a DAG given as
a function.

## Usage

``` r
posteriorFeature(x, feature)
```

## Arguments

- x:

  an object of class `mcmcabn`, the output of
  [`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md) or
  [`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).

- feature:

  a one-sided formula, a matrix or a function, see details.

## Details

A formula has the form `~ node1|parent1:parent2 + node2:node3|parent3`:
every term contains exactly one `|`, with children on the left and
parents on the right; `:` separates several children or several parents,
`+` separates terms and `.` stands for all variables. The example
requires the arcs `parent1 -> node1`, `parent2 -> node1`,
`parent3 -> node2` and `parent3 -> node3`. A term preceded by `-`
excludes its arcs: `~ -node1|parent1` is the probability that there is
no arc `parent1 -> node1`. Variable names must match exactly; names that
are not syntactic (e.g. with `-`, `+`, `|`, `:` or spaces) are given in
backticks, as in `` ~ `node-1`|parent1 ``. Terms without `|` and
formulas that specify no arc (e.g. `~ node1|node1`) are errors.

A matrix has one row and column per variable (`[child, parent]`), with
entries 1 (arc required), -1 (arc excluded) and 0 (not part of the
feature). A matrix with row and column names (the variable names, in any
order) is matched by name; otherwise the order of the variables in the
score cache is assumed.

A function is called with a sampled DAG (a matrix `[child, parent]` of
zeros and ones named by the variables) and must return `TRUE` or
`FALSE`. It can express any property of a DAG, e.g., a directed path
between two nodes, an arc directed in the MPDAG
([`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md) with
`x$dag.banned` and `x$dag.retained`) or membership in a Markov blanket
([`moralGraph`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md));
see the examples. It is called once for each distinct DAG of the sample
and must depend on the DAG only.

The estimate is the proportion of the DAGs in `x$dags` (the state at the
end of the burn-in followed by the returned DAGs) that have the feature.
For samples drawn with `score = "bic"`, `"aic"` or `"mdl"` it is a
score-based weight of the feature rather than a posterior probability
(see `score` in
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)).
The probabilities of the edges between all pairs of nodes are given by
[`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md).

## Value

The estimated posterior probability of the feature, a number between 0
and 1.

## The function query() was removed

`query()` of version 1.0.0 was removed in version 1.1.0.
`query(x, formula)` (formula or matrix) is
`posteriorFeature(x, formula)`, with the same grammar; `query(x)` (all
arcs) is
[`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)`(x)`.
The new functions also answer questions on equivalence classes,
adjacencies and Markov blankets
([`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md),
[`posteriorGraphs`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md)).

## See also

[`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md),
[`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md),
[`moralGraph`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md)

## Examples

``` r
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))

## arcs: B -> D and C -> D, but not A -> D
posteriorFeature(out, ~ D|B:C - D|A)
#> [1] 0.242

## the same as a matrix
m <- matrix(0, 4, 4, dimnames = list(LETTERS[1:4], LETTERS[1:4]))
m["D", c("B", "C")] <- 1
m["D", "A"] <- -1
posteriorFeature(out, m)
#> [1] 0.242

## a directed path from A to D (A influences D, directly or through other nodes)
path <- function(dag) {
  reached <- "A"
  repeat {
    new <- setdiff(rownames(dag)[rowSums(dag[, reached, drop = FALSE]) > 0], reached)
    if (length(new) == 0) return("D" %in% reached)
    reached <- c(reached, new)
  }
}
posteriorFeature(out, path)
#> [1] 0.479

## B -> D and C -> D both directed in the MPDAG (all DAGs of the class have them)
vstruct <- function(dag) {
  m <- mpdag(dag, out$dag.banned, out$dag.retained)
  all(m["D", c("B", "C")] == 1) && all(m[c("B", "C"), "D"] == 0)
}
posteriorFeature(out, vstruct)
#> [1] 0.253
```
