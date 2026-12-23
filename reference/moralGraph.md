# Moral graph of a DAG (Markov blankets)

The undirected graph that joins every node with its parents, its
children and the other parents of its children. Row `i` gives the Markov
blanket of node `i`.

## Usage

``` r
moralGraph(dag)
```

## Arguments

- dag:

  a DAG as a square matrix of zeros and ones, `dag[child, parent] = 1`,
  as in
  [`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md).

## Details

The moral graph connects the nodes that are adjacent in `dag` and
"marries" the parents of every node. The neighbors of a node in the
moral graph form its Markov blanket: given these nodes, the node is
independent of all other nodes. Two nodes are joined if and only if they
are dependent given all other nodes (for distributions that are faithful
to the DAG). Markov equivalent DAGs have the same moral graph, so it
carries no information on the direction of arcs.

## Value

A symmetric square matrix of zeros and ones with the dimnames of `dag`
and a zero diagonal: `m[i, j] = m[j, i] = 1` if `j` is in the Markov
blanket of `i`.

## See also

[`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md),
[`abn::mb()`](https://r-bayesian-networks.org/reference/mb.html) (the
Markov blanket of given nodes)

## Examples

``` r
v <- c("A", "B", "C", "D")
dag <- matrix(0, 4, 4, dimnames = list(v, v))
dag["B", "A"] <- dag["C", "A"] <- dag["D", "B"] <- dag["D", "C"] <- 1  # A->B, A->C, B->D, C->D
moralGraph(dag)   # B and C are joined: both are parents of D
#>   A B C D
#> A 0 1 1 0
#> B 1 0 1 1
#> C 1 1 0 1
#> D 0 1 1 0
```
