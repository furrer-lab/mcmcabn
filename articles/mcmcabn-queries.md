# Questions to the sample: edges, features and equivalence classes

[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
returns a sample of DAGs from their posterior distribution. Every
question to the sample is answered in the same way: by the proportion of
sampled DAGs that have the property asked for, an estimate of its
posterior probability. This vignette goes through the questions that are
usually asked, the functions that answer them and the difficulties
behind them:

- Which DAGs are probable?
  [`posteriorGraphs()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md).
- Which DAGs can the data distinguish at all? Markov equivalence
  classes, represented by CPDAGs and MPDAGs:
  [`cpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md),
  [`mpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md),
  `posteriorGraphs(type = "mpdag")`.
- Which DAGs or classes do these data not distinguish from the best one?
  Occam’s window: `posteriorGraphs(window = 1)`.
- How strongly are two nodes connected, and in which direction?
  [`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
  with arcs, directed arcs, adjacencies and Markov blankets.
- Any other property of a DAG:
  [`posteriorFeature()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md).

We use an example with four nodes. It has only 543 DAGs, so the
posterior can be computed exactly, and every answer of the sample is
shown next to its exact value.

## The example

The data are the first four variables of `sim5`: 75 observations
simulated from the DAG $`A \to B`$, $`A \to C`$, $`B \to D`$,
$`C \to D`$ (Figure 1). $`A`$, $`C`$ and $`D`$ are binary, $`B`$ is
Gaussian. The score cache `abnCache.sim4` shipped with the package
contains the log marginal likelihood of every node for each of its eight
possible parent sets; it was built with
`abn::buildScoreCache(data.df = sim5[, 1:4], data.dists = dist.sim5[1:4], max.parents = 3)`.

``` r

library(mcmcabn)
cache <- abnCache.sim4
vars <- names(cache$data.dists)
G.true <- dag.sim5[vars, vars]       # the data-generating DAG, restricted to A, B, C, D
```

![Figure 1: The data-generating DAG. Binary nodes white, the Gaussian
node gray.](mcmcabn-queries_files/figure-html/truedag-1.png)

Figure 1: The data-generating DAG. Binary nodes white, the Gaussian node
gray.

We sample with the default prior (all parent sets of the same size
equally probable) and the default moves, without thinning (second
element of `mcmc.scheme` zero): the state after a burn-in of 1000 steps
and the DAGs of the next 20 000 steps are returned.

``` r

out <- mcmcabn(score.cache = cache, mcmc.scheme = c(20001, 0, 1000), seed = 1)
```

**Exact answers for comparison.** With four nodes we can list all DAGs:
all $`2^{12} = 4096`$ matrices of zeros and ones off the diagonal, of
which 543 are acyclic. The posterior probability of a DAG is
proportional to the product of its local marginal likelihoods (from the
cache) and its prior probability. The exact probability of any property
`f` of a DAG (a function that returns `TRUE` or `FALSE`) is then the sum
of the posterior probabilities of the DAGs that have it,
i.e. `exact(function(d) <does DAG d have the property?>)`, e.g.
`exact(function(d) d["D", "B"] == 1)` is the exact probability of the
arc $`B \to D`$. Throughout the vignette, `dags` (the list of all 543
DAGs) and `post` (their exact posterior probabilities, in the same
order) are the two objects the exact answers are computed from:

``` r

## exact(f): exact posterior probability of a property f of a DAG, a function returning TRUE
## or FALSE, e.g. exact(function(d) d["D", "B"] == 1) for the arc B -> D
off <- which(row(diag(4)) != col(diag(4)))          # positions of the 12 possible arcs
bits <- as.matrix(expand.grid(rep(list(0:1), 12)))
dags <- lapply(seq_len(nrow(bits)), function(k) {
  d <- matrix(0L, 4, 4, dimnames = list(vars, vars))
  d[off] <- bits[k, ]
  d
})
is.dag <- function(d) {                             # remove nodes without parents until none
  while (length(d) > 0) {                           # is left (acyclic) or none can be removed
    root <- rowSums(d) == 0
    if (!any(root)) return(FALSE)
    d <- d[!root, !root, drop = FALSE]
  }
  TRUE
}
dags <- dags[sapply(dags, is.dag)]                  # dags: all 543 DAGs
key <- paste(cache$children, apply(cache$node.defn, 1, paste, collapse = ""))
log.ml <- sapply(dags, function(d)                  # log marginal likelihood
  sum(cache$mlik[match(paste(1:4, apply(d, 1, paste, collapse = "")), key)]))
log.post <- log.ml - sapply(dags, function(d) sum(lchoose(3, rowSums(d))))  # + default prior
post <- exp(log.post - max(log.post))
post <- post / sum(post)                            # post: exact posterior of each DAG
exact <- function(f) sum(post[sapply(dags, f)])
c(DAGs = length(dags), total = exact(function(d) TRUE))
#>  DAGs total 
#>   543     1
```

## Which DAGs are probable?

[`posteriorGraphs()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md)
lists the distinct DAGs of the sample, ordered by decreasing frequency;
the DAGs themselves are in the attribute `graphs`, in the order of the
rows.

``` r

g <- posteriorGraphs(out)
nrow(g)
#> [1] 145
print(head(g), digits = 6)
#>   frequency cumulative count    score    log.bf arcs first
#> 1 0.0925454  0.0925454  1851 -240.696 0.0011666    4   258
#> 2 0.0902955  0.1828409  1806 -240.695 0.0000000    4   268
#> 3 0.0824459  0.2652867  1649 -240.852 0.1571475    3   144
#> 4 0.0789461  0.3442328  1579 -240.989 0.2936302    4    25
#> 5 0.0674966  0.4117294  1350 -240.988 0.2925959    4    47
#> 6 0.0662967  0.4780261  1326 -241.166 0.4710685    3    50
```

The columns are:

- `frequency` and `count`: the proportion and the number of sampled DAGs
  equal to this DAG; the frequency estimates the posterior probability
  of the DAG.
- `cumulative`: the sum of the frequencies of this and all more frequent
  DAGs. The first rows up to a cumulative frequency of, say, 0.9 form an
  estimated 90% credible set of DAGs: here 28 DAGs.
- `score`: the score of the DAG (the log marginal likelihood here), from
  the cache, thus exact.
- `log.bf`: the log Bayes factor of the best sampled DAG against this
  DAG, see [below](#occam); 0 for the DAG with the best score.
- `arcs`: the number of arcs.
- `first`: the index in `out$dags` where the DAG occurs for the first
  time; `out$dags[, , first]` is the DAG, and 1 is the state at the end
  of the burn-in. A frequent DAG that occurs for the first time late in
  the run indicates that the chain needed long to find it, and that a
  longer run or burn-in may be needed.

For the exact probability of one particular DAG $`G`$, the property is
“equal to $`G`$”: the function `function(d) all(d == G)` is `TRUE` for
$`G`$ only, so `exact()` returns the posterior probability of $`G`$.
Below, $`G`$ runs through the sampled DAGs `top[, , k]` in the order of
the rows of `g`:

``` r

top <- attr(g, "graphs")
g$exact <- sapply(1:nrow(g), function(k) exact(function(d) all(d == top[, , k])))
print(head(g[, c("frequency", "exact", "score", "arcs")]), digits = 6)
#>   frequency     exact    score arcs
#> 1 0.0925454 0.0956635 -240.696    4
#> 2 0.0902955 0.0957752 -240.695    4
#> 3 0.0824459 0.0818474 -240.852    3
#> 4 0.0789461 0.0714054 -240.989    4
#> 5 0.0674966 0.0714793 -240.988    4
#> 6 0.0662967 0.0597958 -241.166    3
```

The sample contains 145 different DAGs; the most probable one has a
posterior probability of only 10%. Many DAGs share the posterior, and
several have almost the same probability (Figure 2). A single “best”
DAG, as a search for the highest score returns it, is a poor summary of
what the data say.

![Figure 2: The four most frequent DAGs of the sample with their
frequency and exact probability. Arcs not in the data-generating DAG in
color (also reversed ones), arcs of the data-generating DAG without
counterpart dashed.](mcmcabn-queries_files/figure-html/topdags-1.png)

Figure 2: The four most frequent DAGs of the sample with their frequency
and exact probability. Arcs not in the data-generating DAG in color
(also reversed ones), arcs of the data-generating DAG without
counterpart dashed.

## Which DAGs can the data distinguish? Equivalence classes, CPDAG and MPDAG

### Markov equivalence

A DAG encodes conditional independences: each node is independent of its
non-descendants given its parents. Different DAGs can encode the same
independences. The chains $`A \to B \to C`$ and
$`A \leftarrow B \leftarrow C`$ and the fork $`A \leftarrow B \to C`$
all say that $`A`$ and $`C`$ are independent given $`B`$, and nothing
else. They are *Markov equivalent* and form an *equivalence class*. The
collider $`A \to B \leftarrow C`$ is different: $`A`$ and $`C`$ are
independent, but dependent given $`B`$.

Verma and Pearl (1990) showed that two DAGs are Markov equivalent if and
only if they have

- the same *skeleton*, i.e. the same arcs if the directions are ignored,
  and
- the same *v-structures*, i.e. the same pairs of arcs
  $`a \to c \leftarrow b`$ with $`a`$ and $`b`$ not adjacent.

Observational data are explained equally well by all DAGs of a class:
with a *score-equivalent* score (e.g. BDeu for discrete nodes, or the
Gaussian BGe) all DAGs of a class have the same score. The scores of abn
are not exactly score equivalent, because a regression of a binary child
on a Gaussian parent is a different model than a regression of a
Gaussian child on a binary parent, and because the marginal likelihoods
are approximated. The differences within a class are small, though, and
the structural priors `prior.choice = 1` (uniform) and `2` (the default)
are the same for all DAGs of a class: equivalent DAGs have the same
numbers of parents, only at different nodes. (The user prior,
`prior.choice = 3`, differs between equivalent DAGs.)

### CPDAG

A class is represented by a single graph, the *completed partially
directed acyclic graph* (CPDAG, also essential graph): an arc is
directed if all DAGs of the class have it in the same direction (it is
*compelled*), and undirected otherwise.
[`cpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)
computes it from any DAG of the class. For the data-generating DAG:

``` r

cpdag(G.true)
#>   A B C D
#> A 0 1 1 0
#> B 1 0 0 0
#> C 1 0 0 0
#> D 0 1 1 0
```

An undirected edge has a one in both directions.
$`B \to D \leftarrow C`$ is a v-structure ($`B`$ and $`C`$ are not
adjacent) and therefore directed; the arcs between $`A`$ and $`B`$ and
between $`A`$ and $`C`$ are undirected. The class contains three DAGs:
$`A`$ can be the source of both arcs, or one of the two arcs can be
reversed. Reversing both would create the v-structure
$`B \to A \leftarrow C`$, i.e. a different class (Figure 3).

![Figure 3: The CPDAG of the data-generating DAG (left) and the three
DAGs of its class.](mcmcabn-queries_files/figure-html/cpdag-1.png)

Figure 3: The CPDAG of the data-generating DAG (left) and the three DAGs
of its class.

Arcs are compelled not only in v-structures. In
$`A \to C \leftarrow B`$, $`C \to D`$ the arc $`C \to D`$ is directed as
well: $`D \to C`$ would make $`A \to C \leftarrow D`$ and
$`B \to C \leftarrow D`$ new v-structures. Such consequences are drawn
by Meek’s rules (Meek, 1995), which
[`cpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)
applies until no further arc can be directed.

``` r

G2 <- matrix(0L, 4, 4, dimnames = list(vars, vars))
G2["C", c("A", "B")] <- G2["D", "C"] <- 1L
cpdag(G2)
#>   A B C D
#> A 0 0 0 0
#> B 0 0 0 0
#> C 1 1 0 0
#> D 0 0 1 0
```

### MPDAG: background knowledge

Often some directions are known in advance: a variable measured before
another, an exposure that cannot be caused by the outcome. In `mcmcabn`
such knowledge enters through the banned and retained arcs of the score
cache (`dag.banned` and `dag.retained` of
[`abn::buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html));
the sampler only visits DAGs that respect them. Within a class, only the
DAGs that respect the knowledge remain. They are represented by the
*maximally oriented PDAG* (MPDAG; Meek, 1995; Perković et al., 2017): an
arc is directed if all remaining DAGs of the class have it in the same
direction. Without knowledge the MPDAG is the CPDAG (`cpdag(dag)` is
`mpdag(dag)`).

Suppose that $`B`$ cannot cause $`A`$, i.e. the arc $`B \to A`$ is
banned:

``` r

ban <- matrix(0L, 4, 4, dimnames = list(vars, vars))
ban["A", "B"] <- 1L                          # [child, parent]: the arc B -> A is banned
mpdag(G.true, banned = ban)
#>   A B C D
#> A 0 0 1 0
#> B 1 0 0 0
#> C 1 0 0 0
#> D 0 1 1 0
```

$`A \to B`$ is now directed. The edge between $`A`$ and $`C`$ stays
undirected: $`C \to A \to B`$ does not contain $`B \to A`$ and creates
no new v-structure, so it is still a DAG of the class. Knowledge can
also propagate. In the chain $`A - B - C`$, banning $`B \to A`$ directs
$`A \to B`$, and then $`B \to C`$ by Meek’s first rule ($`C \to B`$
would form the v-structure $`A \to B \leftarrow C`$):

``` r

chain <- matrix(0L, 3, 3, dimnames = list(vars[1:3], vars[1:3]))
chain["B", "A"] <- chain["C", "B"] <- 1L
cpdag(chain)
#>   A B C
#> A 0 1 0
#> B 1 0 1
#> C 0 1 0
mpdag(chain, banned = ban[1:3, 1:3])
#>   A B C
#> A 0 0 0
#> B 1 0 0
#> C 0 1 0
```

**Maximal number of parents.** `max.parents` also restricts the DAGs,
but it is not knowledge on directions. A maximal number of parents that
is the same for all nodes never excludes only part of a class: all DAGs
of a class have the same numbers of parents, only at different nodes
(they are connected by reversals of *covered* arcs $`X \to Y`$, those
whose parents of $`Y`$ are the parents of $`X`$ and $`X`$, and such a
reversal only swaps the numbers of parents of $`X`$ and $`Y`$;
Chickering, 1995). A maximal number of parents that differs between the
nodes can exclude some DAGs of a class and thus direct arcs that the
MPDAG leaves undirected.
[`posteriorGraphs()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md)
and
[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
report this with `max.parents = "flag"`.

### The classes of the sample

`posteriorGraphs(type = "mpdag")` groups the sampled DAGs by their MPDAG
(with the banned and retained arcs of the sample, here none):

``` r

cl <- posteriorGraphs(out, type = "mpdag")
nrow(cl)
#> [1] 36
print(head(cl), digits = 6)
#>   frequency cumulative count n.dags score.min score.max   log.bf edges
#> 1 0.2610369   0.261037  5221      4  -241.222  -240.852 0.157147     3
#> 2 0.2350882   0.496125  4702      3  -241.066  -240.695 0.000000     4
#> 3 0.2090895   0.705215  4182      3  -241.044  -240.988 0.292596     4
#> 4 0.0647968   0.770011  1296      8  -243.728  -242.576 1.880429     4
#> 5 0.0524474   0.822459  1049      4  -242.823  -242.766 2.070491     3
#> 6 0.0367482   0.859207   735      3  -244.420  -244.048 3.353183     5
#>   undirected first
#> 1          3    41
#> 2          2   247
#> 3          2    25
#> 4          4     9
#> 5          3     1
#> 6          2   249
```

`n.dags` is the number of distinct sampled DAGs of the class,
`score.min` and `score.max` the range of their scores, `edges` and
`undirected` count the edges of the MPDAG. The exact probability of a
class is the sum over its DAGs:

``` r

mp <- attr(cl, "graphs")
class.of <- sapply(dags, function(d) paste(cpdag(d), collapse = ""))  # class of every DAG
cl$exact <- sapply(1:nrow(cl), function(k) sum(post[class.of == paste(mp[, , k], collapse = "")]))
print(head(cl[, c("frequency", "exact", "n.dags", "score.min", "score.max")]), digits = 6)
#>   frequency     exact n.dags score.min score.max
#> 1 0.2610369 0.2579091      4  -241.222  -240.852
#> 2 0.2350882 0.2575135      3  -241.066  -240.695
#> 3 0.2090895 0.2104624      3  -241.044  -240.988
#> 4 0.0647968 0.0689226      8  -243.728  -242.576
#> 5 0.0524474 0.0476204      4  -242.823  -242.766
#> 6 0.0367482 0.0270179      3  -244.420  -244.048
```

The 145 sampled DAGs belong to 36 classes. The most probable class has a
probability of 26%, compared with 10% for the most probable DAG. Within
a class the scores differ by at most 1.15 log units among the five most
frequent classes. Figure 4 shows the MPDAGs of the four most probable
classes.

![Figure 4: The MPDAGs of the four most probable classes with their
frequency and exact probability. Undirected edges are drawn as lines;
edges not in the data-generating DAG in
color.](mcmcabn-queries_files/figure-html/classes-1.png)

Figure 4: The MPDAGs of the four most probable classes with their
frequency and exact probability. Undirected edges are drawn as lines;
edges not in the data-generating DAG in color.

The class of the data-generating DAG has rank 3 with an exact
probability of 0.21. With 75 observations the data do not clearly
distinguish it from its competitors.

## Which DAGs can the data not tell apart? Occam’s window

Markov equivalence says which DAGs *no* data can distinguish, as they
encode the same conditional independences. A different question is which
DAGs *these* data do not distinguish from the best one, whether they are
equivalent or not. The evidence of the data for one DAG against another
is the Bayes factor, the ratio of their marginal likelihoods; the column
`log.bf` is its natural log for the best sampled DAG against each DAG
(for a class, against its best sampled DAG). The scores come from the
cache, so `log.bf` is exact and does not depend on how often a DAG was
sampled. Kass and Raftery (1995) call a log Bayes factor below 1 “not
worth more than a bare mention”, 1 to 3 “positive”, 3 to 5 “strong” and
above 5 “very strong” evidence. The argument `window` keeps the DAGs or
classes with a log Bayes factor of at most `window`, Occam’s window of
Madigan and Raftery (1994):

``` r

print(posteriorGraphs(out, window = 1), digits = 4)
#>    frequency cumulative count  score   log.bf arcs first
#> 1    0.09255    0.09255  1851 -240.7 0.001167    4   258
#> 2    0.09030    0.18284  1806 -240.7 0.000000    4   268
#> 3    0.08245    0.26529  1649 -240.9 0.157147    3   144
#> 4    0.07895    0.34423  1579 -241.0 0.293630    4    25
#> 5    0.06750    0.41173  1350 -241.0 0.292596    4    47
#> 6    0.06630    0.47803  1326 -241.2 0.471069    3    50
#> 7    0.06265    0.54067  1253 -241.0 0.348725    4   121
#> 8    0.05980    0.60047  1196 -241.2 0.472103    3    41
#> 9    0.05250    0.65297  1050 -241.2 0.527198    3   119
#> 10   0.05225    0.70521  1045 -241.1 0.371217    4   247
print(posteriorGraphs(out, type = "mpdag", window = 1), digits = 4)
#>   frequency cumulative count n.dags score.min score.max log.bf edges undirected
#> 1    0.2610     0.2610  5221      4    -241.2    -240.9 0.1571     3          3
#> 2    0.2351     0.4961  4702      3    -241.1    -240.7 0.0000     4          2
#> 3    0.2091     0.7052  4182      3    -241.0    -241.0 0.2926     4          2
#>   first
#> 1    41
#> 2   247
#> 3    25
```

Within a log Bayes factor of 1 of the best DAG there are 10 DAGs, and
they form 3 classes, which together have 71% of the sample; the column
`cumulative` now sums over the rows of the window only. For larger
windows:

``` r

win <- sapply(c(1, 3, 5), function(w) {
  d <- posteriorGraphs(out, window = w)
  c(window = w, DAGs = nrow(d), classes = nrow(posteriorGraphs(out, "mpdag", window = w)),
    frequency = sum(d$frequency), all.DAGs = sum(max(log.ml) - log.ml <= w))
})
t(win)
#>      window DAGs classes frequency all.DAGs
#> [1,]      1   10       3     0.705       10
#> [2,]      3   22       6     0.842       22
#> [3,]      5   67      13     0.973       67
```

The last column counts the DAGs of the window among all 543 DAGs (from
the exact enumeration): the sample contains all DAGs that the data
cannot distinguish from the best one, as expected, since they have a
high posterior probability. Only far out in the window, among DAGs of
very small probability, could a sample miss some.

Three remarks:

- The Bayes factor measures the data alone, the posterior probability
  includes the structural prior, so the two orders can differ. Madigan
  and Raftery (1994) define the window with posterior odds, which equal
  the Bayes factors for a uniform prior. Here, the exact posterior
  probabilities of the DAGs of the window are in the order of `log.bf`;
  the frequencies are not quite, by Monte Carlo error: the DAG with the
  best score (`log.bf` 0) has rank 2 in frequency, and the log Bayes
  factor between the two most frequent DAGs is only 0.001.
- The window and the credible set (first rows up to a `cumulative`
  frequency) answer different questions: the window “which DAGs fit the
  data about as well as the best one?”, the credible set “which DAGs
  carry most of the posterior probability?”. A large class of DAGs with
  moderate scores can carry much probability without being in the
  window.
- “Not distinguishable” is not transitive: DAG 2 may be within the
  window of DAG 1, DAG 3 within that of DAG 2, but not DAG 3 within that
  of DAG 1. Hence the window is a set around the best DAG, not a
  partition of the DAGs into groups.

## How are two nodes connected? Edges

[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
gives, for all pairs of nodes at once, the probability of an edge
feature. Its argument `type` selects the question:

| `type` | `m[i, j]` is the probability that … | question |
|----|----|----|
| `"arc"` | the DAG has the arc `j -> i` | is there an arc in this direction? |
| `"directed"` | the arc `j -> i` is directed in the MPDAG | is the direction determined by the data (and the knowledge)? |
| `"adjacency"` | `i` and `j` are joined by an arc in either direction | is there a direct dependence? |
| `"blanket"` | `j` is in the Markov blanket of `i` | are `i` and `j` dependent given all other nodes? |

The matrices are `[child, parent]` like the DAGs; `"adjacency"` and
`"blanket"` are symmetric.

``` r

arc <- posteriorEdges(out, "arc")
dir <- posteriorEdges(out, "directed")
adj <- posteriorEdges(out, "adjacency")
blk <- posteriorEdges(out, "blanket")
```

For a pair of nodes $`i, j`$ the arc probabilities in both directions
add up to the adjacency probability, and the adjacency splits into a
directed part (in one of the two directions) and an undirected part,
`adj - dir - t(dir)`. A table per pair of nodes (`pair`: first-second),
with the columns

- `adjacency`: proportion of sampled DAGs in which the two nodes are
  joined by an arc (in either direction); `adj.exact`: its exact value,
  the property `d[i, j] + d[j, i] > 0`;
- `arc.fwd`, `arc.bwd`: the arc first $`\to`$ second and second $`\to`$
  first; they add up to `adjacency`;
- `dir.fwd`, `dir.bwd`: the same arcs, directed in the MPDAG of the
  sampled DAG;
- `undirected`: adjacent, but the edge is undirected in the MPDAG;
  `dir.fwd + dir.bwd + undirected = adjacency`;
- `blanket`: each node is in the Markov blanket of the other.

``` r

pairs <- t(combn(4, 2))
pp <- function(m, i, j) m[cbind(i, j)]               # m[i, j] for the pairs
edges <- data.frame(
  pair = paste0(vars[pairs[, 1]], "-", vars[pairs[, 2]]),
  adjacency = pp(adj, pairs[, 1], pairs[, 2]),
  adj.exact = apply(pairs, 1, function(p) exact(function(d) d[p[1], p[2]] + d[p[2], p[1]] > 0)),
  arc.fwd = pp(arc, pairs[, 2], pairs[, 1]),         # first -> second
  arc.bwd = pp(arc, pairs[, 1], pairs[, 2]),         # second -> first
  dir.fwd = pp(dir, pairs[, 2], pairs[, 1]),
  dir.bwd = pp(dir, pairs[, 1], pairs[, 2]),
  undirected = pp(adj - dir - t(dir), pairs[, 1], pairs[, 2]),
  blanket = pp(blk, pairs[, 1], pairs[, 2]))
edges
#>   pair adjacency adj.exact arc.fwd arc.bwd dir.fwd dir.bwd undirected blanket
#> 1  A-B    1.0000    1.0000  0.4190  0.5810 0.00095 0.27804     0.7210   1.000
#> 2  A-C    0.9805    0.9820  0.5060  0.4745 0.03800 0.27804     0.6644   0.980
#> 3  A-D    0.2250    0.2060  0.1254  0.0996 0.02305 0.03790     0.1641   0.263
#> 4  B-C    0.0265    0.0234  0.0199  0.0066 0.00360 0.00055     0.0223   0.536
#> 5  B-D    0.9221    0.9317  0.5641  0.3579 0.23439 0.00095     0.6867   0.922
#> 6  C-D    0.6085    0.6128  0.3646  0.2439 0.23434 0.03800     0.3362   0.610
```

How to read it:

- **Adjacency: is there a direct dependence?** $`A`$ and $`B`$ are
  adjacent in 100% of the sampled DAGs, $`A`$ and $`C`$ in 98%, $`B`$
  and $`D`$ in 92%. The adjacency is the same for all DAGs of a class:
  it is what the data determine best. For distributions faithful to the
  DAG, adjacent nodes are dependent given any set of other nodes, and
  non-adjacent nodes are independent given some set.
- **Arc: in which direction?** The arc between $`A`$ and $`B`$ points
  from $`A`$ to $`B`$ in 42% and from $`B`$ to $`A`$ in 58% of the DAGs.
  A probability around one half of an arc is therefore not weak evidence
  for a dependence: here the dependence is certain, its direction is
  not.
- **Directed: is the direction determined?** The edge between $`A`$ and
  $`B`$ is undirected in the MPDAG in 72% of the sampled DAGs: in these
  DAGs the data cannot tell its direction, whatever the arc
  probabilities are. Within a class, the split between the two
  directions of an undirected edge depends only on how many DAGs of the
  class have each direction and on the small score differences between
  them, not on evidence about the direction.
- **Blanket: are the nodes dependent given all others?** $`B`$ and $`C`$
  are almost never adjacent (0.03) but in each other’s Markov blanket
  with probability 0.54: as two parents of a common child ($`D`$ or
  $`A`$) they are dependent given that child. The Markov blanket of a
  node (its parents, its children and the other parents of its children)
  separates it from all other nodes; two nodes are in each other’s
  blanket if they are joined in the *moral graph*
  ([`moralGraph()`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md)),
  which “marries” the parents of every node. It is the same for all DAGs
  of a class and contains no direction.

``` r

moralGraph(G.true)          # B and C married as parents of D
#>   A B C D
#> A 0 1 1 0
#> B 1 0 1 1
#> C 1 1 0 1
#> D 0 1 1 0
```

**Arc strength and thresholds.** A common question is how “strong” or
“relevant” an edge is. Each probability of
[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
is the average of a property over valid DAGs; it quantifies the
uncertainty about the edge given the data and the model. This differs
from counting how often an arc appears in the best DAGs of bootstrap
samples, which measures the stability of a point estimate under
resampling, not a posterior probability. Moreover, keeping the arcs
whose bootstrap or posterior frequency exceeds a threshold can produce a
graph with a cycle, i.e. no DAG at all: if each of three equally
frequent DAGs contains two of the arcs $`A \to B`$, $`B \to C`$ and
$`C \to A`$, every arc has frequency 2/3. Thresholds on adjacency
probabilities give an undirected graph, which is always the skeleton of
some DAG, and thresholds on blanket probabilities an undirected graph,
which is always a valid undirected graphical model; the directions of
the adjacencies can then be read from the `"directed"` probabilities.
Such thresholded graphs summarize pairs of nodes one at a time and need
not be among the sampled graphs.

## Any other property: features

[`posteriorFeature()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
answers a question about one property of the DAGs. Sets of arcs are
given by a formula: `~ child|parent` requires an arc, `:` lists several
nodes, `+` joins terms, and `-` in front of a term excludes its arcs
(see
[`?posteriorFeature`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)).
Is $`D`$ a common child of $`B`$ and $`C`$, without an arc between $`B`$
and $`C`$ (a v-structure in the DAG)?

``` r

f.v <- ~ D|B:C - B|C - C|B
c(sample = posteriorFeature(out, f.v),
  exact = exact(function(d) d["D", "B"] == 1 && d["D", "C"] == 1 && d["B", "C"] + d["C", "B"] == 0))
#> sample  exact 
#>  0.234  0.236
```

The same feature as a matrix `[child, parent]` with 1 (arc required) and
-1 (arc excluded):

``` r

m <- matrix(0, 4, 4, dimnames = list(vars, vars))
m["D", c("B", "C")] <- 1
m["B", "C"] <- m["C", "B"] <- -1
posteriorFeature(out, m)
#> [1] 0.234
```

Any other property is given as a function of a DAG (a matrix
`[child, parent]` named by the variables) that returns `TRUE` or
`FALSE`. **Is $`D`$ a descendant of $`A`$?** That is, is there a
directed path from $`A`$ to $`D`$, possibly through other nodes:

``` r

## path(from, to) returns a function of a DAG that is TRUE if the DAG has a directed path
## from 'from' to 'to': starting from 'from', it adds the children of the nodes reached so far
## (rows with a one in their columns, as dag is [child, parent]) until no new node is reached,
## then checks whether 'to' is among the reached nodes
path <- function(from, to) function(dag) {
  reached <- from
  repeat {
    new <- setdiff(rownames(dag)[rowSums(dag[, reached, drop = FALSE]) > 0], reached)
    if (length(new) == 0) return(to %in% reached)
    reached <- c(reached, new)
  }
}
c(sample = posteriorFeature(out, path("A", "D")), exact = exact(path("A", "D")))
#> sample  exact 
#>  0.482  0.468
c(sample = posteriorFeature(out, path("D", "A")), exact = exact(path("D", "A")))
#> sample  exact 
#>  0.446  0.457
```

A path in the opposite direction has a similar probability: the
directions are poorly determined in this example, as seen above.
Class-level properties use
[`mpdag()`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md)
inside the function. **Are both arcs into $`D`$ directed in the MPDAG?**

``` r

into.D <- function(dag) {
  m <- mpdag(dag, out$dag.banned, out$dag.retained)
  all(m["D", c("B", "C")] == 1 & m[c("B", "C"), "D"] == 0)
}
c(sample = posteriorFeature(out, into.D), exact = exact(into.D))
#> sample  exact 
#>  0.234  0.236
```

This is close to the probability of the v-structure
$`B \to D \leftarrow C`$ above, but not the same feature: the arcs into
$`D`$ can also be directed without a v-structure at $`D`$, by other
parts of the graph, e.g. in $`A \to C \leftarrow B`$ with $`B \to D`$
and $`C \to D`$ (the v-structure at $`C`$ directs $`C \to D`$ and then
$`B \to D`$). Such DAGs are improbable for these data.

**Conditional probabilities** are ratios of two features. Given that
$`B`$ and $`D`$ are adjacent, how probable is the direction $`B \to D`$?

``` r

posteriorFeature(out, ~ D|B) / posteriorFeature(out, function(d) d["D", "B"] + d["B", "D"] > 0)
#> [1] 0.612
```

## Knowledge changes the answers

Background knowledge restricts the sampled DAGs, and the MPDAGs direct
more edges. Suppose that $`A`$ is known to be exogenous (e.g. a
treatment assigned at random): no arc into $`A`$. The cache is then
built with these arcs banned,
`abn::buildScoreCache(..., dag.banned = ban.A)`; here we remove the
parent sets of $`A`$ from the shipped cache, which gives the same
result.

``` r

ban.A <- matrix(0L, 4, 4, dimnames = list(vars, vars))
ban.A["A", c("B", "C", "D")] <- 1L                     # no arc into A
cache.A <- cache
keep <- cache$children != 1 | rowSums(cache$node.defn) == 0
cache.A$node.defn <- cache$node.defn[keep, ]
cache.A$children <- cache$children[keep]
cache.A$mlik <- cache$mlik[keep]
cache.A$dag.banned <- ban.A
out.A <- mcmcabn(score.cache = cache.A, mcmc.scheme = c(20001, 0, 1000), seed = 1)
```

The output records the banned arcs (`out.A$dag.banned`), and the MPDAGs
of the sample take them into account:

``` r

cl.A <- posteriorGraphs(out.A, type = "mpdag")
print(head(cl.A), digits = 6)
#>   frequency cumulative count n.dags score.min score.max   log.bf edges
#> 1 0.3438328   0.343833  6877      1  -240.989  -240.989 0.000000     4
#> 2 0.3142343   0.658067  6285      1  -241.167  -241.167 0.178473     3
#> 3 0.0856457   0.743713  1713      2  -243.728  -242.925 1.935733     4
#> 4 0.0645468   0.808260  1291      1  -242.768  -242.768 1.778623     3
#> 5 0.0510474   0.859307  1021      1  -242.998  -242.998 2.009537     4
#> 6 0.0471476   0.906455   943      1  -244.272  -244.272 3.282777     5
#>   undirected first
#> 1          0     1
#> 2          0    61
#> 3          1    28
#> 4          0   181
#> 5          0    74
#> 6          0    35
round(posteriorEdges(out.A, "directed"), 2)
#>      A    B   C    D
#> A 0.00 0.00 0.0 0.00
#> B 1.00 0.00 0.0 0.00
#> C 0.98 0.00 0.0 0.08
#> D 0.25 0.79 0.4 0.00
```

Most of the frequent classes now consist of a single DAG (`n.dags`,
`undirected`). The arcs $`A \to B`$ and $`A \to C`$ are directed
whenever they are present (directed 1 and 0.98, adjacent 1 and 0.98),
and directions propagate further: the arc between $`B`$ and $`D`$ is
directed $`B \to D`$ with probability 0.79, compared with 0.23 without
the knowledge. Note that the knowledge also changes the posterior
itself, not only its representation: DAGs with arcs into $`A`$ are
excluded.

## Scores other than the marginal likelihood

With `score = "bic"`, `"aic"` or `"mdl"` (from a cache built with
`method = "mle"`) the sampler weights a DAG by $`\exp(-\text{score}/2)`$
times its prior. For BIC this approximates the posterior for large
samples; in general the frequencies are score-based weights rather than
posterior probabilities. All functions of this vignette apply unchanged,
with this interpretation.

## Summary

| question | function |
|----|----|
| Which DAGs are probable? | `posteriorGraphs(x)` |
| Which classes of equivalent DAGs are probable? | `posteriorGraphs(x, type = "mpdag")` |
| Which DAGs or classes fit about as well as the best? | `posteriorGraphs(x, type, window = 1)` |
| Is there an arc `j -> i`? | `posteriorEdges(x, "arc")` |
| Is there a direct dependence between `i` and `j`? | `posteriorEdges(x, "adjacency")` |
| Is the direction `j -> i` determined? | `posteriorEdges(x, "directed")` |
| Are `i` and `j` dependent given all other nodes? | `posteriorEdges(x, "blanket")` |
| Any set of arcs, any property of a DAG | `posteriorFeature(x, feature)` |
| The class of a DAG | `cpdag(dag)`, `mpdag(dag, banned, retained)` |
| The Markov blankets of a DAG | `moralGraph(dag)` |

- The data determine equivalence classes and adjacencies much better
  than single DAGs and directions; report these, and directions only
  where the MPDAG directs them.
- Every answer is a proportion of valid DAGs and has a Monte Carlo
  error; compare two runs (see
  [`vignette("mcmcabn-advanced")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-advanced.md))
  to see its size.

## References

- Chickering, D. M. (1995). A transformational characterization of
  equivalent Bayesian network structures. Proceedings of the Eleventh
  Conference on Uncertainty in Artificial Intelligence, 87-98.
- Kass, R. E. and Raftery, A. E. (1995). Bayes factors. Journal of the
  American Statistical Association, 90(430), 773-795.
- Madigan, D. and Raftery, A. E. (1994). Model selection and accounting
  for model uncertainty in graphical models using Occam’s window.
  Journal of the American Statistical Association, 89(428), 1535-1546.
- Meek, C. (1995). Causal inference and causal explanation with
  background knowledge. Proceedings of the Eleventh Conference on
  Uncertainty in Artificial Intelligence, 403-410.
- Perković, E., Kalisch, M. and Maathuis, M. H. (2017). Interpretation
  and identification of causal mediation and of total causal effects in
  MPDAGs. Proceedings of the 33rd Conference on Uncertainty in
  Artificial Intelligence.
- Verma, T. and Pearl, J. (1990). Equivalence and synthesis of causal
  models. Proceedings of the Sixth Conference on Uncertainty in
  Artificial Intelligence, 220-227.
