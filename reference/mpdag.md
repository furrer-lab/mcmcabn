# Maximally oriented PDAG (MPDAG) and CPDAG of a DAG

The graph that represents all DAGs that are Markov equivalent to a given
DAG and respect given banned and retained arcs: an arc is directed if
all these DAGs agree on its direction, and undirected otherwise. Without
banned and retained arcs it is the completed partially directed acyclic
graph (CPDAG, essential graph) of the Markov equivalence class.

## Usage

``` r
mpdag(dag, banned = NULL, retained = NULL)
cpdag(dag)
```

## Arguments

- dag:

  a DAG as a square matrix of zeros and ones, `dag[child, parent] = 1`
  for an arc from `parent` to `child`, as in the output of
  [`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md).
  Row and column names (if any) must be the same.

- banned, retained:

  banned and retained arcs, square matrices of zeros and ones
  (`[child, parent]`, as `dag.banned` and `dag.retained` of a score
  cache or of the output of
  [`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)),
  or `NULL` (none). Named matrices are matched to the names of `dag`;
  the diagonal of `banned` is ignored. `dag` must respect them.

## Details

Two DAGs are Markov equivalent if they encode the same conditional
independences, which is the case if and only if they have the same
skeleton (the arcs without their direction) and the same v-structures
\\a \to c \leftarrow b\\ with \\a\\ and \\b\\ not adjacent (Verma and
Pearl, 1990). Observational data hardly distinguish them: with a
score-equivalent score they have the same score; the scores of abn are
not exactly score equivalent, but nearly so.

The CPDAG directs the arcs of the v-structures and the arcs that follow
from them by Meek's rules (Meek, 1995); all other arcs are undirected.
Banned and retained arcs are background knowledge on the direction of
arcs: an arc of `dag` whose reverse is banned and a retained arc are
directed, and Meek's rules (including the fourth) propagate this
knowledge (Meek, 1995; Perkovic et al., 2017). The result is the MPDAG:
an arc is directed if and only if all DAGs of the class that respect the
banned and retained arcs have it, in the same direction. `cpdag(dag)` is
`mpdag(dag)`.

A common maximal number of parents never excludes only part of a class:
all DAGs of a class have the same numbers of parents, only at different
nodes. A maximal number of parents that differs between the nodes can;
it is not taken into account here.

## Value

A square matrix of zeros and ones with the dimnames of `dag`, in the
convention `[child, parent]`: `m[i, j] = 1` and `m[j, i] = 0` for the
directed arc `j -> i`, `m[i, j] = m[j, i] = 1` for the undirected edge
between `i` and `j`.

## References

Meek, C. (1995). Causal inference and causal explanation with background
knowledge. Proceedings of the Eleventh Conference on Uncertainty in
Artificial Intelligence, 403-410.

Perkovic, E., Kalisch, M. and Maathuis, M. H. (2017). Interpretation and
identification of causal mediation and of total causal effects in
MPDAGs. Proceedings of the 33rd Conference on Uncertainty in Artificial
Intelligence.

Verma, T. and Pearl, J. (1990). Equivalence and synthesis of causal
models. Proceedings of the Sixth Conference on Uncertainty in Artificial
Intelligence, 220-227.

## See also

[`moralGraph`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md)

## Examples

``` r
v <- c("A", "B", "C", "D")
dag <- matrix(0, 4, 4, dimnames = list(v, v))
dag["B", "A"] <- dag["C", "A"] <- dag["D", "B"] <- dag["D", "C"] <- 1  # A->B, A->C, B->D, C->D
cpdag(dag)    # B -> D <- C directed (v-structure), A - B and A - C undirected
#>   A B C D
#> A 0 1 1 0
#> B 1 0 0 0
#> C 1 0 0 0
#> D 0 1 1 0

## banning B -> A orients A -> B; A - C stays undirected (C -> A -> B is still possible)
ban <- matrix(0, 4, 4, dimnames = list(v, v))
ban["A", "B"] <- 1
mpdag(dag, banned = ban)
#>   A B C D
#> A 0 0 1 0
#> B 1 0 0 0
#> C 1 0 0 0
#> D 0 1 1 0

## in the chain A -> B -> C the same ban orients B -> C as well (Meek's first rule)
chain <- dag[1:3, 1:3] * 0
chain["B", "A"] <- chain["C", "B"] <- 1
cpdag(chain)                                 # A - B - C undirected
#>   A B C
#> A 0 1 0
#> B 1 0 1
#> C 0 1 0
mpdag(chain, banned = ban[1:3, 1:3])         # A -> B -> C
#>   A B C
#> A 0 0 0
#> B 1 0 0
#> C 0 1 0
```
