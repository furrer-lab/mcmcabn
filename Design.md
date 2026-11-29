# Design decisions: post-processing of the sample (version 1.1.0)

Each entry gives the question, the options considered, the decision, who decided and when, and
the rationale. Code is written only for decided entries; every commit cites its entry (P*n*) and
its Improvements number (section 12). Proposals that are not decided are marked *open*.

## Background

`query()` (1.0.0) returns either the matrix of arc probabilities (`formula = NULL`) or the
probability of one feature given by a formula or a matrix. Questions raised by the third
external review and in the discussion with the maintainer (2026-11-29):

* Markov equivalent DAGs encode the same conditional independences; the data hardly
  distinguish them (abn's scores are not exactly score equivalent, but nearly so). Summaries
  at the level of equivalence classes (CPDAG) or, with banned and retained arcs, of maximally
  oriented PDAGs (MPDAG) are needed, computed *after* sampling.
* Scientists ask for "arc strength" or "arc relevance". Counting arcs over bootstrap samples
  and thresholding can give a graph that is not a DAG. Averaging a feature over the sampled
  DAGs is coherent: every sampled graph is a valid DAG. Proposed features: arc, arc directed
  in the MPDAG, adjacency, membership in the Markov blanket (moral graph; the same for all DAGs
  of a class, no direction).
* `abn::essentialGraph()` is not a correct CPDAG: on the 543 DAGs with four nodes it differs
  from the CPDAG for 228 (`PDAG = "minimal"`) and 216 (`"completed"`) DAGs. It treats every
  node with two or more parents as a v-structure (also with adjacent parents) and does not
  apply Meek's rules. It cannot be used.

Principle: the sample is a set of DAGs; every summary is the average over the sample of a
property of each DAG. Layer 1: functions of a single graph. Layer 2: summaries of a sample.
Layer 3: further summaries (consensus DAG, score-based arc strength, ancestor probabilities).

## P1. `query()` is removed

* Options: keep `query()`; keep it for the probability of one feature only; remove it.
* **Decision:** remove `query()`. Its help topic is kept as `\alias{query}` on the help page of
  the new functions, which says that `query()` was removed and what replaces it.
* Decided by the maintainer, 2026-11-29.
* Rationale: one name for two different outputs (a matrix or one number); no backward
  compatibility needed (only the maintainer's group uses the package).
* Implemented: Improvements 12.g.

## P2. Names

* Options: `edgeProbabilities()` / `featureProbability()` / `graphFrequencies()` (rejected by
  the maintainer: singular and plural of almost the same name are confusing);
  `edgeProb()` / `featureProb()` / `graphFreq()`; one function `posterior(x, what = )`;
  common prefix `posterior`.
* **Decision:**
  * `posteriorEdges(x, type = c("arc", "directed", "adjacency", "blanket"))`: matrix of the
    posterior probabilities of the edge features of all pairs of nodes.
  * `posteriorFeature(x, feature)`: posterior probability of one feature, given by a formula
    or a matrix (as `query()`) or by a function of a DAG returning `TRUE`/`FALSE`.
  * `posteriorGraphs(x, type = c("dag", "mpdag"))`: the distinct DAGs or MPDAGs of the sample
    with their frequencies.
  * `mpdag(dag, banned = NULL, retained = NULL)` with alias `cpdag()` (the CPDAG is the MPDAG
    without banned and retained arcs); `moralGraph(dag)`.
* Decided by the maintainer, 2026-11-29.
* Rationale: the prefix says that the result is computed from the posterior sample, the noun
  what is returned. For `score = "bic"`, `"aic"`, `"mdl"` the help says that the values are
  score-based weights.

## P3. Scope of version 1.1.0

* **Decision:** layers 1 and 2 (P2). Layer 3 (consensus DAG, score-based arc strength,
  ancestor probabilities) later, each with its own entry.
* Decided by the maintainer, 2026-11-29.
* Consequence: the output of `mcmcabn()` and `mcmcabnHeated()` stores the banned and retained
  arcs of the cache (needed by `type = "directed"` and `type = "mpdag"`) and, for completeness,
  `max.parents` (maintainer, 2026-11-29). Whether and how `max.parents` is taken into account
  or checked for MPDAGs: P7.

## P4. Version

* **Decision:** development on branch `postprocessing` as `1.0.0.9000`, released as `1.1.0`.
  NEWS lists the removal of `query()` under breaking changes.
* Decided by the maintainer, 2026-11-29.

## P5. Correct CPDAG/MPDAG for abn

* Offer `mpdag()` to abn to replace `essentialGraph()`: later, not part of 1.1.0.
* Decided by the maintainer, 2026-11-29.

## P6. Query vignette

* **Decision:** at the end, a detailed vignette on all post-processing functions and the
  questions they answer, on the four-node example (`abnCache.sim4`), including the difficulties
  (equivalent DAGs, direction versus adjacency, Markov blanket, constraints). The other
  vignettes are updated at the same time. Possibly two vignettes, one on the four-node example
  and one on the queries: to be decided when they are written.
* **Decision (2026-11-29):** one new vignette, no separate four-node vignette. The vignettes are:
  (1) the introduction, short and motivating; (2) the advanced vignette (model and sampler
  choices), whose parts on queries and on the landscape of sampled DAGs move to (3); (3) the
  query vignette on the four-node example, with definitions and examples of CPDAG and MPDAG and
  exact values for comparison; (4) the extensive validation vignette, shipped as PDF only.
  Decided by the maintainer.
* Implemented: Improvements 12.i.
* Decided by the maintainer, 2026-11-29.

## P7. `max.parents` and MPDAGs

* Banned and retained arcs are background knowledge about orientations, which Meek's rules
  propagate. `max.parents` is not: it excludes DAGs with too many parents, which can remove
  some members of a class (the remaining members need not form the class of an MPDAG).
* Finding (2026-11-29): all DAGs of a class are connected by reversals of covered arcs
  X -> Y (Pa(Y) = Pa(X) + X; Chickering, 1995), and such a reversal only swaps the numbers of
  parents of X and Y. Hence the multiset of the numbers of parents is the same for all DAGs of
  a class. Consequences, verified by enumeration (all DAGs with four and five nodes):
  * a common `max.parents` (the same for all nodes) never excludes only part of a class: it is
    taken into account automatically;
  * a per-node `max.parents` can (four nodes: 89 of the classes split for `c(0, 3, 3, 3)`, 21
    for `c(1, 1, 2, 2)`): then the MPDAG may leave arcs undirected whose direction is fixed by
    `max.parents`;
  * the structural priors `prior.choice = 1` and `2` are constant within a class (not the user
    prior, `prior.choice = 3`).
* Options for a per-node `max.parents`: document only; a flag per class in `posteriorGraphs()`
  whether all its members respect `max.parents`; take it into account (the remaining members
  need not be the class of an MPDAG).
* **Decision:** the functions that compute MPDAGs of the sample get an argument
  `max.parents = c("ignore", "flag", "strict")`: `"ignore"` uses the MPDAG of the banned and
  retained arcs only; `"flag"` also reports, per class, whether all its DAGs respect
  `max.parents`; `"strict"` takes `max.parents` into account. `"strict"` may be implemented
  later, depending on the effort. The output of the samplers stores `max.parents` (P3).
* Decided by the maintainer, 2026-11-29.

## P8. `posteriorEdges()`: details

* `type = "directed"`: matrix `[child, parent]`, `m[i, j]` the posterior probability that
  `j -> i` is directed in the MPDAG of the sampled DAG (banned and retained arcs of the
  sample). The probability of an undirected edge is `adjacency - m - t(m)` (shown in the help).
  Decided by the maintainer, 2026-11-29.
* `max.parents = "flag"` (only used for `type = "directed"`): if `max.parents` differs between
  the nodes, the result has an attribute with the proportion of sampled DAGs whose class
  contains DAGs with more parents than `max.parents` allows, and a warning says that some
  edges reported as undirected may be directed by `max.parents`. With a common `max.parents`
  nothing is reported (it cannot split a class, P7). Decided by the maintainer, 2026-11-29.
  Implementation: the members of the class of an MPDAG are enumerated by orienting one
  undirected edge after the other and closing under Meek's rules (every branch gives a DAG of
  the class, Meek, 1995); the same enumeration will serve `"strict"`.
* Details proposed with the implementation (review at the commit): `type = "arc"` equals
  `query(x)` of 1.0.0; all returned DAGs are used (the state after the burn-in included, as
  `query()`); `"adjacency"` and `"blanket"` are symmetric; the result has the dimnames of the
  variables and an attribute `type`; the MPDAG is computed once per distinct DAG; objects of
  1.0.0 (without `dag.banned`, `dag.retained`) give an error for `type = "directed"`.
* Changed while writing the vignettes (2026-11-29): no attribute `type`, as it is printed with
  every matrix and the caller knows the type asked for (`posteriorGraphs()` keeps it: attributes
  of a data.frame are not printed).

## P9. `posteriorFeature()`: details

* Proposed with the implementation (review at the commit): `feature` is a one-sided formula
  or a matrix with the grammar of `query()` (one code path: arcs required and arcs excluded),
  or a function of a DAG (matrix `[child, parent]` named by the variables) returning `TRUE` or
  `FALSE`; the function is called once per distinct DAG and must depend on the DAG only; the
  result is one number. Several features at once (a list) are not supported.

## P10. `posteriorGraphs()`: details

* Output: a data.frame, one row per distinct graph, ordered by decreasing frequency (ties: first
  occurrence), with the attribute `graphs`, a `p x p x K` array of the graphs in the same order
  (DAGs or MPDAGs, `[child, parent]`), and the attribute `type`. Decided by the maintainer,
  2026-11-29.
* Scores: for `type = "mpdag"` the columns `score.min` and `score.max` over the sampled DAGs of
  the class (abn's scores are not exactly score equivalent); for `type = "dag"` one column
  `score`. Decided by the maintainer, 2026-11-29.
* Proposed with the implementation (review at the commit): columns `frequency`, `count`,
  `first` (index in `x$dags` of the first occurrence) for both types; `arcs` (number of arcs)
  for `"dag"`; `n.dags` (distinct sampled DAGs of the class), `edges` and `undirected` (numbers
  of edges and of undirected edges of the MPDAG) for `"mpdag"`; with `max.parents = "flag"`
  (only for `"mpdag"`) a logical column `max.parents.split` and a warning if it is `TRUE` for a
  class, as in `posteriorEdges()`; objects of 1.0.0 give an error for `"mpdag"` only.

## P11. Occam's window and cumulative frequency

* Question of the maintainer (2026-11-29): a grouping of the DAGs that the data do not
  distinguish significantly (abn's scores are not score equivalent, so the DAGs of a class differ
  slightly in score, and DAGs of different classes can be nearly as good). Options discussed:
  (a) Occam's window (Madigan and Raftery, 1994), the DAGs or classes within a log Bayes factor
  `window` of the best; (b) greedy classes; (c) connected components of one-arc neighbours
  within the window; (d) the window on classes. "Not significantly different" is not
  transitive, so only (a)/(d) need no arbitrary rule. Decided by the maintainer, 2026-11-29:
  (a), for DAGs and classes, as an argument of `posteriorGraphs()`.
* Decided by the maintainer, 2026-11-29: wherever there is a column `frequency`, also a
  cumulative frequency; explain the column `first` in the query vignette.
* Proposed with the implementation (review at the commit): argument `window = NULL` (all rows)
  or a non-negative number; new column `log.bf` (always), the natural log Bayes factor of the
  best sampled DAG against the DAG (for a class: against its best sampled DAG), i.e. the
  difference of the log marginal likelihoods, or half the difference of bic/aic/mdl (the log
  target of the sampler); without the structural prior (evidence of the data only); rows with
  `log.bf <= window` are kept, in the order by frequency. Column `cumulative` after
  `frequency`: `cumsum(frequency)` over the rows returned (after the window). Only sampled DAGs
  are considered; in the four-node example the sample contains all DAGs of the windows 1, 3 and
  5 (checked by enumeration in the query vignette).

## Verification (applies to all entries)

* `mpdag()`: compared by enumeration with its definition (an edge is directed if and only if all
  DAGs of the class that respect the constraints agree on its direction), for all DAGs with
  four nodes, without and with random banned and retained arcs; and with `bnlearn::cpdag()`.
* `posteriorEdges()`, `posteriorFeature()`, `posteriorGraphs()`: compared with exact values
  from the enumeration of the 543 DAGs of the four-node example.
