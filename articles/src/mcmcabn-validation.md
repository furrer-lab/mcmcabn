# Validating the mcmcabn sampler against an exact posterior

This vignette explains how
[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
([Kratzer and Furrer 2022](#ref-mcmcabn); [Kratzer et al.
2020](#ref-Kratzer2020)) samples the structure of Bayesian networks,
typically additive Bayesian networks fitted with the R package **abn**
([Kratzer et al. 2023](#ref-Kratzer2023)), and how one can check that a
structural MCMC sampler is *correct*, i.e. that the sampled DAGs follow
the posterior distribution and not merely that the chain finds good
DAGs. [Section 1](#sec-procedure) describes the target distribution, the
three Metropolis-Hastings moves (MC3, REV and MBR) and tempering.
[Section 2](#sec-realdata) explains why a real data set says little
about the correctness of a sampler. Sections [3](#sec-synthetic) and
[4](#sec-comparison) introduce a small synthetic problem whose posterior
can be computed exactly, by enumerating all DAGs, and compare the
sampler with it. [Section 5](#sec-moves) looks at what each move
contributes on its own, [Section 6](#sec-samplesize) at larger samples,
and [Section 7](#sec-summary) summarizes the results and gives
recommendations for the use of the sampler.

``` r

library(mcmcabn)
library(abn)
library(ggplot2)
```

## The sampling procedure

**Notation.** A DAG $`G`$ on the nodes $`1, \dots, p`$ is stored as an
adjacency matrix with `dag[child, parent] = 1`. For a node $`i`$,
$`\mathrm{pa}_G(i)`$, $`\mathrm{ch}_G(i)`$ and $`\mathrm{de}_G(i)`$ are
its parents, children and descendants. For a parent set $`P`$ of node
$`i`$, $`s_i(P)`$ is the local (log) network score of $`i`$ given $`P`$
and $`\log p_i(P)`$ the contribution of $`i`$ to the log structural
prior; $`w_i(P) = s_i(P) + \log p_i(P)`$ is the local log posterior.
$`P`$ is *admissible* if it is in the score cache, i.e. has at most
`max.parents` elements, contains the retained and none of the banned
parents of $`i`$. $`\beta \le 1`$ is the inverse temperature (Sections
[1.3](#sec-tempering) and [1.4](#sec-parallel); $`\beta = 1`$ without
tempering). REV and MBR draw parent sets from the local posterior: for a
set $`\mathcal{P}`$ of admissible candidates, $`P \in \mathcal{P}`$ is
drawn with probability
``` math
Q_i(P \mid \mathcal{P}) = \frac{\exp\{\beta\, w_i(P)\}}{\sum_{P' \in \mathcal{P}} \exp\{\beta\, w_i(P')\}}.
```

### Target distribution

For data $`D`$ and a DAG $`G`$ on $`p`$ nodes,
[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
samples from
``` math
\pi(G) \;\propto\; p(D \mid G)\, p(G),
\qquad
\log p(D\mid G) = \sum_{i=1}^{p} s_i\big(\mathrm{pa}_G(i)\big).
```
All local scores are pre-computed in a *score cache*, usually by
[`abn::buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html),
for every admissible parent set. The structural prior $`p(G)`$ is
uniform (`prior.choice = 1`), the prior of Koivisto and Sood
([2004](#ref-Koivisto2004)),
$`p(G) \propto \prod_i \binom{p-1}{|\mathrm{pa}_G(i)|}^{-1}`$
(`prior.choice = 2`), or a user prior
$`p(G) \propto \exp(-\lambda \sum_{ij} |G_{ij} - G^\ast_{ij}|)`$ around
a prior DAG $`G^\ast`$ (`prior.choice = 3`) as in Werhli and Husmeier
([2007](#ref-Werhli2007)). Both $`\log p(D\mid G)`$ and $`\log p(G)`$
decompose over nodes, which all moves exploit.

### Metropolis-Hastings moves

Each iteration picks one of three moves (probabilities
`1 - prob.rev - prob.mbr`, `prob.rev`, `prob.mbr`). Each move proposes
$`G'`$ from a proposal distribution $`q(G \to G')`$ and accepts it with
the Metropolis-Hastings probability ([Metropolis et al.
1953](#ref-Metropolis1953); [Hastings 1970](#ref-Hastings1970))
``` math
\alpha = \min\left\{1,\; \frac{\pi(G')^{\beta}}{\pi(G)^{\beta}}\,
\frac{q(G' \to G)}{q(G \to G')}\right\},
```
computed on the log scale. Since each move satisfies detailed balance
with respect to $`\pi^\beta`$, so does any mixture of them. Figure shows
examples of each move.

- **MC3** ([Madigan and York 1995](#ref-Madigan1995)). The move types
  are $`t \in \{`$addition, removal, reversal$`\}`$ of a single arc.
  $`T(G)`$ is the set of types available in $`G`$: only addition from
  the empty DAG, otherwise all three. $`n_t(G)`$ is the number of DAGs
  obtained from $`G`$ by one move of type $`t`$ that respect
  `max.parents`, the banned and retained arcs and acyclicity. MC3 picks
  $`t \in T(G)`$ uniformly and then one of these $`n_t(G)`$ neighbors
  uniformly: $`q(G \to G') = 1 / \big(|T(G)|\, n_t(G)\big)`$. The
  reverse move has the reverse type $`t'`$ (addition $`\leftrightarrow`$
  removal, reversal $`\leftrightarrow`$ reversal), hence
  ``` math
  \frac{q(G'\to G)}{q(G\to G')} = \frac{|T(G)|\, n_t(G)}{|T(G')|\, n_{t'}(G')}.
  ```
- **REV**, new edge reversal ([Grzegorczyk and Husmeier
  2008](#ref-Grzegorczyk2008)). Let $`N(G)`$ be the number of reversible
  arcs of $`G`$ (not retained, reversal not banned). REV picks one of
  them, $`i \to j`$, uniformly, deletes all parents of $`i`$ and $`j`$
  (graph $`G_\bullet`$), draws a new parent set $`\tilde P_i \ni j`$ of
  $`i`$ without descendants of $`i`$ in $`G_\bullet`$ (graph
  $`G_\times`$), and then a new parent set $`\tilde P_j`$ of $`j`$
  without descendants of $`j`$ in $`G_\times`$:
  ``` math
  q(G \to \tilde G) = \frac{1}{N(G)}\,
  Q_i\big(\tilde P_i \mid \mathcal{P}_i\big)\, Q_j\big(\tilde P_j \mid \mathcal{P}_j\big).
  ```
  The reverse move reverses $`j \to i`$ in $`\tilde G`$ and redraws the
  old parent sets from the same $`G_\bullet`$, so $`q(\tilde G \to G)`$
  is available in closed form as well.
- **MBR**, Markov blanket resampling ([Su and Borsuk
  2016](#ref-Su2016)). MBR picks a node $`i`$ uniformly, deletes its
  parents and the other parents of its children (graph $`G_0`$), draws a
  new parent set of $`i`$ without descendants of $`i`$ in $`G_0`$ and
  then, in a random order $`\sigma`$ of $`\mathrm{ch}_G(i)`$, a new
  parent set for each child that contains $`i`$ and no descendant of the
  child in the current graph. $`q(G \to G')`$ is
  $`1/(p\, |\mathrm{ch}_G(i)|!)`$ times the product of the $`Q`$’s; the
  reverse move starts from the same $`G_0`$ with the same order.

![Proposals of the three moves from the DAG \$G\$ (top left). Arcs of
the parent sets drawn by the move are in color, deleted arcs dashed
(hidden where an arc is reversed). REV of \$i \to j\$: new parent set of
\$i\$ containing \$j\$, then of \$j\$; MBR of \$i\$ (filled node): new
parent set of \$i\$, then of each child of \$i\$ (containing
\$i\$).](mcmcabn-validation_files/figure-html/moves-1.png)

Proposals of the three moves from the DAG $`G`$ (top left). Arcs of the
parent sets drawn by the move are in color, deleted arcs dashed (hidden
where an arc is reversed). REV of $`i \to j`$: new parent set of $`i`$
containing $`j`$, then of $`j`$; MBR of $`i`$ (filled node): new parent
set of $`i`$, then of each child of $`i`$ (containing $`i`$).

### Tempering of a single chain

- `heating` $`= \beta < 1`$ in
  [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
  targets the flattened distribution $`\pi^\beta`$.
- `heating` $`= H > 1`$ in
  [`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
  lowers the temperature $`1/\beta`$ linearly from $`H`$ to one over the
  first $`H`$ steps (burn-in first); afterwards $`\beta = 1`$. Only the
  samples after these $`H`$ steps follow $`\pi`$.

### Parallel tempering

[`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
is a different sampler, based on parallel tempering ([Geyer
1991](#ref-Geyer1991)): it runs `n.chains` chains in parallel, chain
$`c`$ with inverse temperature $`\beta_c = 1/(1 + H \cdot (c-1))`$,
i.e. targeting $`\pi^{\beta_c}`$ ($`H=`$`heating`). Each iteration makes
one move (MC3, REV or MBR as above) in every chain and then proposes to
exchange the states $`G_i`$, $`G_j`$ of two randomly chosen chains with
inverse temperatures $`\beta_i`$, $`\beta_j`$,
$`i,j=1,\dots,`$`n.chains`. The exchange is accepted with probability
``` math
\min\big\{1, \exp[(\beta_i-\beta_j)(\ell_i-\ell_j)]\big\},
\qquad \ell_c = \log p(D \mid G_c) + \log p(G_c),
```
the log posterior (up to a constant) of the state of chain $`c`$; it
includes the structural prior, since every chain targets a power of the
posterior, not of the likelihood. The hot chains move easily between
regions of the space, and accepted exchanges carry their states to the
cold chain. Only the first, cold chain ($`\beta_1 = 1`$) is returned in
`dags` and `scores`; it targets $`\pi`$. The element `swap.acceptance`
gives the proportion of accepted exchanges per pair of chains, the main
diagnostic of the temperatures.

## Why a real data set cannot validate the sampler

The `asia` example shipped with the package ([Lauritzen and
Spiegelhalter 1988](#ref-Lauritzen1988); data from [Scutari
2010](#ref-Scutari2010)) has $`n = 5000`$ observations. (The score
caches and samples shipped with the package use a random subsample of
1000 observations, see
[`?abnCache.asia`](https://furrer-lab.github.io/mcmcabn/reference/abnCache_asia.md);
here we use all 5000 and sample as for the shipped `mcmc.2par.asia`.)
Log scores of neighboring DAGs then differ by tens or hundreds of units,
e.g. for the parent sets of `LungCancer`:

``` r

abnCache.2par.asia <- buildScoreCache(data.df = asia, data.dists = dist.asia, max.parents = 2)
mcmc.2par.asia <- mcmcabn(score.cache = abnCache.2par.asia, score = "mlik",
                          mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random",
                          prob.rev = 0.03, prob.mbr = 0.03, prior.choice = 2)
summary(mcmc.2par.asia$scores)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -11160  -11152  -11151  -11152  -11151  -11151
range(abnCache.2par.asia$mlik[abnCache.2par.asia$children == 4])
#> [1] -1229.89725   -21.47634
```

A difference of 20 log units is a posterior ratio of
$`e^{-20} \approx 2\cdot 10^{-9}`$: the posterior is essentially a point
mass on one Markov equivalence class. A sampler that just climbs to the
best DAG and stays there looks perfect on such data, and a sampler with
a wrong acceptance probability can look perfect too. The package tests
(best sampled score $`=`$ score of
[`abn::mostProbable()`](https://r-bayesian-networks.org/reference/mostProbable.html))
are of this kind; versions up to 0.6 passed them although the chain did
not sample from the posterior. To test correctness we need a posterior
that puts noticeable mass on many DAGs, and we need to know it exactly.

## A synthetic problem with a known posterior

### Data: three binary and two Gaussian nodes

We simulate $`n = 75`$ observations from the DAG of Figure ,
$`A \to B`$, $`A \to C`$, $`B \to D`$, $`C \to D`$, $`D \to E`$, where
$`A`$, $`C`$, $`D`$ are binary and $`B`$, $`E`$ are Gaussian, the
typical mixed setting of **abn**. Binary variables are factors, as
required by **abn**.

``` r

sim.data <- function(n, seed = 11) {
  set.seed(seed)
  A <- rbinom(n, 1, 0.5)
  B <- rnorm(n, -0.7 + 1.4 * A)
  C <- rbinom(n, 1, ifelse(A == 1, 0.25, 0.75))
  D <- rbinom(n, 1, plogis(-0.5 + 1.2 * B - 1.5 * C))
  E <- rnorm(n, 1.2 * D)
  data.frame(A = factor(A), B, C = factor(C), D = factor(D), E)
}
dat <- sim.data(75)
identical(dat, sim5)   # shipped with the package as sim5 (with dist.sim5 and dag.sim5)
#> [1] TRUE
dists <- list(A = "binomial", B = "gaussian", C = "binomial", D = "binomial", E = "gaussian")
p <- ncol(dat)
G.true <- matrix(0, p, p, dimnames = list(names(dat), names(dat)))
G.true["B", "A"] <- G.true["C", "A"] <- G.true["D", "B"] <- G.true["D", "C"] <- G.true["E", "D"] <- 1
```

![The data-generating DAG. Binary nodes white, Gaussian nodes
gray.](mcmcabn-validation_files/figure-html/truedag-1.png)

The data-generating DAG. Binary nodes white, Gaussian nodes gray.

Fitting the data-generating DAG with
[`abn::fitAbn()`](https://r-bayesian-networks.org/reference/fitAbn.html)
(maximum likelihood, on the original scale of the Gaussian variables:
`centre = FALSE`) recovers the parameters of the simulation: logistic
regression coefficients for the binary nodes, linear regression
coefficients for the Gaussian ones.

``` r

fit <- fitAbn(dag = G.true, data.df = dat, data.dists = dists, method = "mle", centre = FALSE)
true.coef <- c(0, -0.7, 1.4, log(3), -2 * log(3), -0.5, 1.2, -1.5, 0, 1.2)
data.frame(parameter = unlist(lapply(fit$coef, colnames)), true = round(true.coef, 2),
           estimate = round(unlist(fit$coef), 2), std.error = round(unlist(fit$Stderror), 2),
           row.names = NULL)
#>      parameter true estimate std.error
#> 1  A|intercept  0.0    -0.63      0.24
#> 2  B|intercept -0.7    -0.74      0.13
#> 3            A  1.4     1.69      0.21
#> 4  C|intercept  1.1     1.63      0.39
#> 5            A -2.2    -2.63      0.59
#> 6  D|intercept -0.5    -0.25      0.50
#> 7            B  1.2     1.40      0.41
#> 8            C -1.5    -1.90      0.71
#> 9  E|intercept  0.0    -0.13      0.12
#> 10           D  1.2     1.67      0.24
```

### Local scores and score cache

The local scores are computed with
[`abn::buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html)
and its default `method = "bayes"`: $`s_i(P)`$ is the log marginal
likelihood of node $`i`$ given the parent set $`P`$ (Laplace
approximation, default priors of **abn**; Kratzer et al.
([2023](#ref-Kratzer2023))), the score `mlik` that
[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
uses by default. With `max.parents = 4` the cache contains all
$`5 \cdot 2^4 = 80`$ parent sets, so every DAG on the five nodes can be
scored. For testing the *sampler* the precise form of the score is
irrelevant: any fixed, decomposable score defines a target posterior
that the sampler has to reproduce.

``` r

cache <- buildScoreCache(data.df = dat, data.dists = dists, max.parents = p - 1)
nrow(cache$node.defn)
#> [1] 80
```

### The exact posterior

There are 29 281 DAGs on five nodes. We enumerate them through their
topological orders: for each of the $`5! = 120`$ node orders, every
subset of the $`\binom52 = 10`$ “forward” arcs is a DAG, and removing
duplicates gives each DAG exactly once. A DAG is encoded as an integer
whose bits are its off-diagonal adjacency entries (convention of the
package: `dag[child, parent] = 1`).

``` r

off.pos <- function(p) which(row(diag(p)) != col(diag(p)))
dag.to.code <- function(d) { off <- off.pos(nrow(d)); sum(d[off] * 2^(seq_along(off) - 1)) }
code.to.dag <- function(code, p) {
  off <- off.pos(p); d <- matrix(0, p, p)
  d[off] <- (code %/% 2^(seq_along(off) - 1)) %% 2; d
}
permutations <- function(v) if (length(v) <= 1) list(v) else
  do.call(c, lapply(seq_along(v), function(k)
    lapply(permutations(v[-k]), function(r) c(v[k], r))))
enumerate.dags <- function(p) {
  off <- off.pos(p); pr <- t(combn(p, 2))
  masks <- as.matrix(expand.grid(rep(list(0:1), nrow(pr))))
  sort(unique(unlist(lapply(permutations(1:p), function(o) {
    pos <- match((o[pr[, 1]] - 1) * p + o[pr[, 2]], off)   # arc o[pr1] -> o[pr2]
    as.vector(masks %*% 2^(pos - 1))
  }))))
}
## log score of every DAG: sum of the local scores looked up in the cache
dag.logscores <- function(codes, cache, p) {
  off <- off.pos(p)
  bits <- outer(codes, seq_along(off) - 1, function(c, b) (c %/% 2^b) %% 2)
  cache.key <- paste(cache$children, apply(cache$node.defn, 1, paste, collapse = ""))
  total <- 0
  for (v in 1:p) {
    pa <- sapply(1:p, function(u)
      if (u == v) rep(0, length(codes)) else bits[, match((u - 1) * p + v, off)])
    key <- paste(v, apply(pa, 1, paste, collapse = ""))
    total <- total + cache$mlik[match(key, cache.key)]
  }
  total
}
normalize <- function(l) { w <- exp(l - max(l)); w / sum(w) }
```

``` r

codes <- enumerate.dags(p)
logscore <- dag.logscores(codes, cache, p)
post <- normalize(logscore)
c(n.dags = length(codes), largest = max(post), n.above.1pct = sum(post > 0.01),
  effective.n = 1 / sum(post^2))
#>       n.dags      largest n.above.1pct  effective.n 
#> 2.928100e+04 4.370873e-02 3.100000e+01 5.740200e+01
```

The posterior is spread over many DAGs: the most probable DAG has a
probability of 4.4%, and the “effective number” $`1/\sum_G \pi(G)^2`$ of
DAGs is about 57.

``` r

arcs <- function(d) {
  e <- which(d == 1, arr.ind = TRUE)
  if (!nrow(e)) return("(empty)")
  paste(sort(paste0(names(dat)[e[, 2]], "->", names(dat)[e[, 1]])), collapse = ", ")
}
top <- order(post, decreasing = TRUE)[1:8]
data.frame(DAG = sapply(top, function(k) arcs(code.to.dag(codes[k], p))),
           posterior = round(post[top], 4))
#>                            DAG posterior
#> 1 A->B, A->D, B->E, C->A, E->D    0.0437
#> 2 A->B, A->C, A->D, B->E, E->D    0.0437
#> 3 A->C, A->D, B->A, B->E, E->D    0.0413
#> 4 A->C, A->D, B->A, E->B, E->D    0.0413
#> 5 B->A, C->A, C->D, D->B, D->E    0.0302
#> 6 B->A, C->A, D->B, D->C, D->E    0.0302
#> 7       A->C, B->A, D->B, D->E    0.0258
#> 8 A->B, B->D, C->A, C->D, D->E    0.0225
```

## Comparing the sampler with the exact posterior

### One run

``` r

N <- 20000
out <- mcmcabn(score.cache = cache, score = "mlik",
               max.parents = p - 1, mcmc.scheme = c(N + 1, 0, 500), seed = 1,
               prior.choice = 1)          # default moves: prob.rev = prob.mbr = 0.05
summary(out)$AR
#>     Accepted Rejected Unavailable
#> MC3     3637    14374           0
#> REV      512      490           0
#> MBR      949       38           0
```

With no thinning (`mcmc.scheme = c(N + 1, 0, 500)`) the state at the end
of the burn-in and every one of the $`N`$ iterations after it are
returned; we use the $`N`$ DAGs after the burn-in. We map each sampled
DAG to its index in the enumeration and compare relative frequencies
with the exact probabilities (Figure ); Figure shows the three most
probable DAGs.

``` r

sampled.index <- function(out) match(apply(out$dags[, , -1], 3, dag.to.code), codes)
freq <- function(s, M = length(codes)) tabulate(s, M) / length(s)
s.all <- sampled.index(out)
mcmc.freq <- freq(s.all)

top20 <- order(post, decreasing = TRUE)[1:20]
ggplot(data.frame(rank = rep(1:20, 2), prob = c(post[top20], mcmc.freq[top20]),
                  source = rep(c("exact", "MCMC"), each = 20)),
       aes(x = rank, y = prob, fill = source)) +
  geom_col(position = "dodge", width = 0.8) +
  scale_fill_manual(values = c(exact = "gray60", MCMC = "#56B4E9")) +
  labs(x = "DAG (ordered by exact posterior probability)", y = "probability", fill = NULL) +
  theme_minimal()
```

![The 20 most probable DAGs: exact posterior probability and MCMC
frequency.](mcmcabn-validation_files/figure-html/freq-1.png)

The 20 most probable DAGs: exact posterior probability and MCMC
frequency.

![The three most probable DAGs with their exact posterior probability
and MCMC frequency. Arcs that are not in the data-generating DAG in
color, arcs of the data-generating DAG that are missing
dashed.](mcmcabn-validation_files/figure-html/top3-1.png)

The three most probable DAGs with their exact posterior probability and
MCMC frequency. Arcs that are not in the data-generating DAG in color,
arcs of the data-generating DAG that are missing dashed.

In practice one mostly reports *arc posterior probabilities*, which is
what
[`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md)
returns. They can be compared to their exact values as well (Figure ):

``` r

off <- off.pos(p)
bits <- outer(codes, seq_along(off) - 1, function(c, b) (c %/% 2^b) %% 2)
exact.arc <- matrix(0, p, p); exact.arc[off] <- colSums(bits * post)
mcmc.arc <- posteriorEdges(out)
lab <- paste0(names(dat)[col(exact.arc)[off]], "->", names(dat)[row(exact.arc)[off]])
o <- order(-exact.arc[off])
df.arc <- data.frame(arc = factor(rep(lab[o], 2), levels = lab[o]),
                     prob = c(exact.arc[off][o], mcmc.arc[off][o]),
                     source = rep(c("exact", "MCMC (posteriorEdges())"),
                                  each = length(off)))
true.arc <- lab[o][G.true[off][o] == 1]       # arcs of the data-generating DAG
ggplot(df.arc, aes(x = arc, y = prob, fill = source)) +
  geom_col(position = "dodge", width = 0.8) +
  geom_point(data = data.frame(arc = factor(true.arc, levels = lab[o]), prob = -0.03),
             aes(x = arc, y = prob, shape = "arc of the data-generating DAG"),
             inherit.aes = FALSE, size = 2.5) +
  scale_shape_manual(values = 17, name = NULL) +
  scale_fill_manual(values = c("exact" = "gray60", "MCMC (posteriorEdges())" = "#56B4E9")) +
  labs(x = NULL, y = "posterior probability of the arc", fill = NULL) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
```

![Arc posterior probabilities: exact and from the MCMC sample. Triangles
mark the arcs of the data-generating
DAG.](mcmcabn-validation_files/figure-html/arcs-1.png)

Arc posterior probabilities: exact and from the MCMC sample. Triangles
mark the arcs of the data-generating DAG.

``` r

max(abs(exact.arc - mcmc.arc))
#> [1] 0.04787126
```

### A summary statistic and its reference value

A single number for the agreement of the two distributions is the total
variation (TV) distance,
``` math
\mathrm{TV} = \tfrac12 \sum_{G} \big|\hat\pi_N(G) - \pi(G)\big| \in [0, 1].
```
Even a perfect sampler has $`\mathrm{TV} > 0`$ because of Monte Carlo
error. As a reference we use the TV distance of an *ideal* sampler that
produces independent draws: we draw $`N`$ DAGs independently, with
replacement, from the enumerated DAGs with the exact probabilities
$`\pi(G)`$, compute the TV distance of their relative frequencies to
$`\pi`$ and average over 10 repetitions (function `tv.iid()` below). We
call this the *i.i.d. reference*. MCMC samples are autocorrelated, so a
correct sampler is above this reference, roughly by the factor
$`\sqrt{\tau}`$ with $`\tau`$ the integrated autocorrelation time (e.g.
[Geyer 1992](#ref-Geyer1992)), but of the same order.

``` r

tv <- function(f, target) 0.5 * sum(abs(f - target))
tv.iid <- function(N, target, reps = 10)
  mean(replicate(reps, {
    x <- sample(length(target), N, replace = TRUE, prob = target)
    tv(tabulate(x, length(target)) / N, target)
  }))
set.seed(1)
tv.run <- c(MCMC = tv(mcmc.freq, post), iid.reference = tv.iid(N, post))
tv.run
#>          MCMC iid.reference 
#>    0.13526028    0.05047929
```

The TV distance of the run is 2.7 times the i.i.d. reference. A large
part of this autocorrelation comes from rejected proposals: a rejected
proposal repeats the current DAG. If a proportion $`a`$ of the proposals
were accepted and every accepted move led to an independent draw from
$`\pi`$, the autocorrelation at lag $`k`$ would be $`(1-a)^k`$ and
$`\tau = 1 + 2\sum_{k \ge 1}(1-a)^k = (2-a)/a`$. With the acceptance
rate $`a = 0.25`$ of the run this gives $`\tau \approx 6.8`$ and
$`\sqrt{\tau} \approx 2.6`$; since accepted moves change only part of
the DAG, the actual autocorrelation is larger.

Why not thin the chain? Keeping only every $`k`$-th iteration (the
second element of `mcmc.scheme`) does not reduce the autocorrelation of
the chain, it discards samples. For the same number $`N`$ of returned
DAGs a thinned run needs $`k`$ times as many iterations; its TV distance
approaches the i.i.d. reference once $`k`$ is large compared with
$`\tau`$, but only because of the additional iterations. For a fixed
number of iterations the full chain is at least as accurate as any
thinned version of it ([MacEachern and Berliner
1994](#ref-MacEachern1994)); thinning saves memory, not computing time.
For the validation we therefore keep every iteration.

The decisive check is how the error behaves as the chain gets longer.
For a correct sampler the TV distance decreases like $`N^{-1/2}`$,
parallel to the i.i.d. reference. A biased sampler levels off at a
positive value, no matter how long it runs. We evaluate the TV distance
on the first $`m`$ samples of the run for increasing $`m`$ (Figure ):

``` r

ms <- round(10^seq(2.5, log10(N), length.out = 10))
tv.curve <- function(s) sapply(ms, function(m) tv(freq(s[1:m]), post))
iid.curve <- sapply(ms, tv.iid, target = post)
ggplot(data.frame(m = rep(ms, 2), TV = c(tv.curve(s.all), iid.curve),
                  source = rep(c("MCMC", "i.i.d. reference"), each = length(ms))),
       aes(x = m, y = TV, color = source)) +
  geom_line() + geom_point() +
  scale_x_log10() + scale_y_log10() +
  scale_color_manual(values = c("MCMC" = "#56B4E9", "i.i.d. reference" = "gray40")) +
  labs(x = "number of samples (log scale)", y = "TV distance (log scale)", color = NULL) +
  theme_minimal()
```

![TV distance of the first \$m\$ samples of the run and the i.i.d.
reference: the MCMC error decreases with slope \$-1/2\$, parallel to the
reference.](mcmcabn-validation_files/figure-html/tvcurve-1.png)

TV distance of the first $`m`$ samples of the run and the i.i.d.
reference: the MCMC error decreases with slope $`-1/2`$, parallel to the
reference.

### Priors and tempering

The other priors and the tempered variants are compared with their own
targets: $`\pi^{0.5}`$ for `heating = 0.5`, and the (uniform or Koivisto
prior) posterior for the cold chain of
[`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).
With a non-uniform prior the exchange of states between chains has to
include the prior; the coupled run with the Koivisto prior checks this.

``` r

N2 <- 10000
indeg <- sapply(1:p, function(v) rowSums(bits[, match((setdiff(1:p, v) - 1) * p + v, off)]))
lp.koivisto <- -rowSums(lchoose(p - 1, indeg))
G.star <- matrix(0, p, p, dimnames = list(names(dat), names(dat)))
G.star["B", "A"] <- G.star["C", "A"] <- 1          # prior belief: A -> B, A -> C
lambda <- 1
G.star.bits <- matrix(G.star[off], length(codes), length(off), byrow = TRUE)
lp.user <- -lambda * rowSums(abs(bits - G.star.bits))

run <- function(prior = 1, heating = 1, rev = 0.05, mbr = 0.05, N = N2)
  mcmcabn(score.cache = cache, score = "mlik", max.parents = p - 1,
          mcmc.scheme = c(N + 1, 0, 500), seed = 7, prob.rev = rev, prob.mbr = mbr,
          prior.choice = prior, heating = heating,
          prior.dag = if (prior == 3) G.star else NULL,
          prior.lambda = if (prior == 3) lambda else NULL)
coupled <- function(prior)
  mcmcabnHeated(score.cache = cache, score = "mlik",
                       max.parents = p - 1, mcmc.scheme = c(N2 + 1, 0, 500), seed = 7,
                       prior.choice = prior,
                       heating = 1, n.chains = 4)
targets <- list("Koivisto prior" = normalize(logscore + lp.koivisto),
                "user prior" = normalize(logscore + lp.user),
                "heating = 0.5" = normalize(0.5 * logscore),
                "coupled, uniform prior" = post,
                "coupled, Koivisto prior" = normalize(logscore + lp.koivisto))
samples <- list("Koivisto prior" = run(prior = 2), "user prior" = run(prior = 3),
                "heating = 0.5" = run(heating = 0.5),
                "coupled, uniform prior" = coupled(1), "coupled, Koivisto prior" = coupled(2))
## largest error of the arc probabilities of a sample with respect to a target
arc.error <- function(s, target)
  max(abs(colMeans(bits[s, , drop = FALSE]) - colSums(bits * target)))
tab.prior <- t(sapply(names(targets), function(nm) {
  s <- sampled.index(samples[[nm]])
  c(TV = tv(freq(s), targets[[nm]]), iid.reference = tv.iid(N2, targets[[nm]]),
    max.arc.error = arc.error(s, targets[[nm]]))
}))
round(tab.prior, 3)
#>                            TV iid.reference max.arc.error
#> Koivisto prior          0.173         0.069         0.057
#> user prior              0.122         0.044         0.020
#> heating = 0.5           0.363         0.202         0.035
#> coupled, uniform prior  0.160         0.068         0.063
#> coupled, Koivisto prior 0.152         0.070         0.055
```

All five agree with their targets up to the usual factor for
autocorrelation, and the arc probabilities are within 0.06 of their
exact values. A wrong target shows most clearly in the arc
probabilities. Here is the `heating = 0.5` sample compared with the
untempered posterior $`\pi`$ instead of $`\pi^{0.5}`$:

``` r

s.heat <- sampled.index(samples[["heating = 0.5"]])
c(TV = tv(freq(s.heat), post), max.arc.error = arc.error(s.heat, post))
#>            TV max.arc.error 
#>     0.5442133     0.1314438
```

## One move at a time

[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
combines three moves. Each of them leaves the posterior invariant on its
own, but they explore the space of DAGs very differently. We look at
this from three angles: the synthetic problem, exact transition kernels,
and the real `asia` data.

### On the synthetic problem

``` r

single <- list("MC3 only" = run(rev = 0, mbr = 0, N = N),
               "REV only" = run(rev = 1, mbr = 0, N = N),
               "MBR only" = run(rev = 0, mbr = 1, N = N),
               "default mixture" = out)
s.single <- lapply(single, sampled.index)
tab.single <- t(sapply(names(single), function(nm) c(
  acceptance = 1 - mean(single[[nm]]$rejection, na.rm = TRUE),
  DAGs.visited = sum(tabulate(s.single[[nm]], length(codes)) > 0),
  TV = tv(freq(s.single[[nm]]), post))))
round(tab.single, 3)
#>                 acceptance DAGs.visited    TV
#> MC3 only             0.202          497 0.180
#> REV only             0.493          520 0.111
#> MBR only             0.951          253 0.609
#> default mixture      0.255          499 0.135

ggplot(data.frame(m = rep(ms, length(single) + 1),
                  TV = c(unlist(lapply(s.single, tv.curve)), iid.curve),
                  sampler = factor(rep(c(names(single), "i.i.d. reference"), each = length(ms)),
                                   levels = c(names(single), "i.i.d. reference"))),
       aes(x = m, y = TV, color = sampler)) +
  geom_line() + geom_point() +
  scale_x_log10() + scale_y_log10() +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#CC79A7", "#009E73", "gray40")) +
  labs(x = "number of samples (log scale)", y = "TV distance (log scale)", color = NULL) +
  theme_minimal()
```

![TV distance of each move used alone, of the mixture and the i.i.d.
reference.](mcmcabn-validation_files/figure-html/single-1.png)

TV distance of each move used alone, of the mixture and the i.i.d.
reference.

The three moves behave very differently (Figure ):

- **MC3** changes one arc at a time and is accepted in only 20% of the
  iterations, but it moves through the whole space and its error
  decreases steadily.
- **MBR** is accepted in 95% of the iterations, because it proposes
  parent sets in proportion to their posterior. But it hardly ever
  changes the *orientation* of the arcs around the chosen node: it stays
  in the region where it started and visits only 253 DAGs (MC3: 497),
  and its error does not decrease within $`2 \cdot 10^4`$ iterations.
- **REV** reverses an arc and resamples the parents of both end points.
  It mixes well here, but it can neither reach nor leave the empty DAG,
  since every proposal contains the reversed arc, so it cannot sample
  from $`\pi`$ on its own.

Whether a poor single-move result reflects a wrong acceptance
probability or only slow mixing cannot be decided from a finite run. For
that we compute the transition matrices exactly.

### Exact transition kernels

For a problem with a few hundred DAGs the transition matrix $`K`$ of a
move can be computed exactly by going through all random choices the
move makes. A move is correct if $`\pi K = \pi`$; the moves of `mcmcabn`
satisfy the stronger detailed balance condition
$`\pi(G) K(G, G') = \pi(G') K(G', G)`$. If $`K`$ is irreducible (every
DAG can be reached from every other), $`\pi`$ is its only stationary
distribution, and the speed of convergence is governed by the spectral
gap $`1 - |\lambda_2|`$, where $`\lambda_2`$ is the eigenvalue of
second-largest modulus; $`1/(1 - |\lambda_2|)`$ is the relaxation time
in iterations.

With 29 281 DAGs these matrices are too large for a vignette, so we use
the four-node sub-problem on $`A, B, C, D`$ (543 DAGs; the cache rows of
these nodes with parents among them). The kernels are built from the
internal building blocks of the package, so they are exactly those of
[`mcmcabn()`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md);
the code is in the Appendix. For each kernel we report the largest
deviation from stationarity and from detailed balance, the number of
DAGs reachable from the most probable one, the spectral gap and the
relaxation time:

    #>                                        stationarity detailed.balance reachable
    #> MC3                                        1.39e-17         8.67e-19       543
    #> REV                                        2.78e-16         3.47e-18       542
    #> MBR                                        1.94e-16         3.47e-18       543
    #> default: 0.9 MC3 + 0.05 REV + 0.05 MBR     1.39e-17         8.67e-19       543
    #> 0.8 MC3 + 0.1 REV + 0.1 MBR                4.16e-17         1.73e-18       543
    #> 0.5 MC3 + 0.5 MBR                          9.71e-17         3.47e-18       543
    #>                                        spectral.gap relaxation.time
    #> MC3                                        8.94e-03           112.0
    #> REV                                        0.00e+00             Inf
    #> MBR                                        7.10e-06        141000.0
    #> default: 0.9 MC3 + 0.05 REV + 0.05 MBR     1.70e-02            58.9
    #> 0.8 MC3 + 0.1 REV + 0.1 MBR                2.32e-02            43.2
    #> 0.5 MC3 + 0.5 MBR                          9.35e-03           107.0

All three kernels leave the posterior invariant up to rounding errors of
order $`10^{-16}`$: none of the moves is biased. Their differences are
about *mixing*:

- **REV** reaches only 542 of the 543 DAGs: the empty DAG is missing
  (and if the chain were in the empty DAG, it could not leave it). The
  kernel is reducible, the eigenvalue 1 is double and the spectral gap
  is 0.
- **MBR** is irreducible, but its relaxation time is about 1e+05
  iterations, against 112 for MC3. In practice MBR alone never leaves
  the region it starts in. This is the flat line of `MBR only` in Figure
  .
- The default mixture relaxes in 59 iterations, about 1.9 times faster
  than MC3 alone; with 10% REV and 10% MBR it takes 43 iterations, with
  half of the iterations MBR 107. An iteration of REV or MBR costs about
  three times as much computing time as one of MC3, and the best shares
  depend on the problem; occasional REV and MBR moves, as by default,
  already help a lot.

The exact kernel is the strongest available test of a move: it checks
the acceptance probability for every possible proposal and does not
depend on Monte Carlo error. The TV comparison of the previous sections
checks the whole sampler as a user runs it. Both are needed.

### On real data

On the `asia` data (eight nodes, $`n = 5000`$, a very peaked posterior)
the moves differ in another way: in how quickly they find the
high-posterior region at all. We start each move from the same random
DAG; the dashed line in Figure is the score of the optimal DAG, computed
exactly with
[`abn::mostProbable()`](https://r-bayesian-networks.org/reference/mostProbable.html)
(Koivisto prior, at most two parents).

``` r

asia.run <- function(rev, mbr)
  mcmcabn(score.cache = abnCache.2par.asia, score = "mlik",
          max.parents = 2, mcmc.scheme = c(2001, 0, 0), seed = 3,
          prob.rev = rev, prob.mbr = mbr, prior.choice = 2)
asia <- list("MC3 only" = asia.run(0, 0), "REV only" = asia.run(1, 0),
             "MBR only" = asia.run(0, 1), "default mixture" = asia.run(0.05, 0.05))
opt <- mostProbable(score.cache = abnCache.2par.asia, prior.choice = 2)$dag   # optimal DAG
#> Step1. completed max alpha_i(S) for all i and S
#> Total sets g(S) to be evaluated over: 256
best <- mcmcabn:::scoreDag(unname(opt), abnCache.2par.asia,
                            cbind(abnCache.2par.asia$node.defn, abnCache.2par.asia$mlik))
ggplot(data.frame(iteration = rep(0:2000, length(asia)),
                  score = unlist(lapply(asia, `[[`, "scores")),
                  sampler = factor(rep(names(asia), each = 2001), levels = names(asia))),
       aes(x = iteration, y = score)) +
  geom_hline(yintercept = best, linetype = "dashed", color = "gray40") +
  geom_line(color = "#56B4E9") +
  facet_wrap(~sampler, scales = "free_y") +
  labs(y = "log score of the current DAG") +
  theme_minimal()
```

![asia data: log score of the current DAG during the first 2000
iterations of each move used alone and of the mixture. Dashed: score of
the best DAG.](mcmcabn-validation_files/figure-html/asia-1.png)

asia data: log score of the current DAG during the first 2000 iterations
of each move used alone and of the mixture. Dashed: score of the best
DAG.

``` r

sapply(asia, function(o) c(best.score = max(o$scores), final.score = tail(o$scores, 1)))
#>              MC3 only  REV only  MBR only default mixture
#> best.score  -11923.44 -13304.33 -11154.97       -11156.04
#> final.score -11927.93 -13304.33 -11154.97       -11156.04
```

MC3 climbs slowly and gets stuck in a local optimum: with at most two
parents, many improvements require reversing an arc into a node that
already has two parents, which single-arc moves cannot do in one step.
REV alone moves fast at first but cannot change the network enough. MBR
alone gets close to the optimum but, as above, hardly changes arc
orientations. The default mixture gets within 4.9 log units of the
optimum in these 2000 iterations; longer runs reach it (the sample
`mcmc.2par.asia` above, about $`10^5`$ iterations, has the maximum score
-11151.13). Figure compares the best DAGs visited by MC3 alone, MBR
alone and the default mixture with the optimal DAG.

![asia data: the optimal DAG (left) and the best DAG visited in the
first 2000 iterations by MC3 alone, MBR alone and the default mixture,
with their scores. Arcs that are not in the optimal DAG in color, arcs
of the optimal DAG that are missing dashed. A: Asia, S: Smoking, T:
Tuberculosis, L: LungCancer, B: Bronchitis, E: Either, X: XRay, D:
Dyspnea.](mcmcabn-validation_files/figure-html/asiadags-1.png)

asia data: the optimal DAG (left) and the best DAG visited in the first
2000 iterations by MC3 alone, MBR alone and the default mixture, with
their scores. Arcs that are not in the optimal DAG in color, arcs of the
optimal DAG that are missing dashed. A: Asia, S: Smoking, T:
Tuberculosis, L: LungCancer, B: Bronchitis, E: Either, X: XRay, D:
Dyspnea.

## Increasing the sample size

With more observations the posterior concentrates on fewer DAGs, and the
sampler has to reproduce it all the same. We repeat the comparison of
[Section 4.1](#sec-onerun) for data sets with $`n = 150`$, $`1500`$ and
$`5000`$ observations from the same model. Figure shows, for all four
sample sizes, the ten DAGs that are most probable for $`n = 75`$ (in
this order; the first three are those of Figure ).

``` r

ns.obs <- c(150, 1500, 5000)
true.code <- dag.to.code(G.true)
res.n <- lapply(ns.obs, function(n) {
  dat.n <- sim.data(n)
  cache.n <- buildScoreCache(data.df = dat.n, data.dists = dists, max.parents = p - 1)
  post.n <- normalize(dag.logscores(codes, cache.n, p))
  out.n <- mcmcabn(score.cache = cache.n, score = "mlik",
                   max.parents = p - 1, mcmc.scheme = c(N + 1, 0, 500), seed = 1,
                   prior.choice = 1)
  list(post = post.n, freq = freq(sampled.index(out.n)))
})
res.all <- c(list(list(post = post, freq = mcmc.freq)), res.n)   # n = 75 from Section 4.1
n.all <- c(75, ns.obs)
t10 <- order(post, decreasing = TRUE)[1:10]                    # order of the n = 75 case
top.n <- do.call(rbind, lapply(seq_along(n.all), function(k)
  data.frame(n = paste("n =", n.all[k]), rank = rep(1:10, 2),
             prob = c(res.all[[k]]$post[t10], res.all[[k]]$freq[t10]),
             source = rep(c("exact", "MCMC"), each = 10))))
top.n$n <- factor(top.n$n, levels = paste("n =", n.all))
ggplot(top.n, aes(x = factor(rank), y = prob, fill = source)) +
  geom_col(position = "dodge", width = 0.8) +
  facet_wrap(~n, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(exact = "gray60", MCMC = "#56B4E9")) +
  labs(x = "DAG (rank for n = 75)", y = "probability", fill = NULL) +
  theme_minimal()
```

![Exact posterior probability and MCMC frequency of the ten most
probable DAGs for \$n = 75\$ (in this order), for increasing sample size
\$n\$ (all moves, default probabilities, \$2 \cdot 10^4\$
iterations).](mcmcabn-validation_files/figure-html/largen-1.png)

Exact posterior probability and MCMC frequency of the ten most probable
DAGs for $`n = 75`$ (in this order), for increasing sample size $`n`$
(all moves, default probabilities, $`2 \cdot 10^4`$ iterations).

``` r

set.seed(1)
round(t(sapply(seq_along(n.all), function(k) c(
  n = n.all[k], largest = max(res.all[[k]]$post), effective.n = 1 / sum(res.all[[k]]$post^2),
  p.true.DAG = res.all[[k]]$post[match(true.code, codes)],
  TV = tv(res.all[[k]]$freq, res.all[[k]]$post), iid.reference = tv.iid(N, res.all[[k]]$post)))), 3)
#>         n largest effective.n p.true.DAG    TV iid.reference
#> [1,]   75   0.044      57.402      0.023 0.135         0.050
#> [2,]  150   0.191      13.248      0.013 0.073         0.027
#> [3,] 1500   0.392       2.869      0.392 0.017         0.006
#> [4,] 5000   0.495       2.039      0.495 0.010         0.003
## the ten DAGs of the figure and their posterior probability for each n
tab10 <- data.frame(DAG = sapply(t10, function(k) arcs(code.to.dag(codes[k], p))),
                    sapply(res.all, function(r) round(r$post[t10], 3)))
names(tab10)[-1] <- paste0("n.", n.all)
tab10
#>                             DAG  n.75 n.150 n.1500 n.5000
#> 1  A->B, A->D, B->E, C->A, E->D 0.044 0.000  0.000  0.000
#> 2  A->B, A->C, A->D, B->E, E->D 0.044 0.000  0.000  0.000
#> 3  A->C, A->D, B->A, B->E, E->D 0.041 0.000  0.000  0.000
#> 4  A->C, A->D, B->A, E->B, E->D 0.041 0.000  0.000  0.000
#> 5  B->A, C->A, C->D, D->B, D->E 0.030 0.002  0.000  0.000
#> 6  B->A, C->A, D->B, D->C, D->E 0.030 0.002  0.000  0.000
#> 7        A->C, B->A, D->B, D->E 0.026 0.034  0.000  0.000
#> 8  A->B, B->D, C->A, C->D, D->E 0.023 0.013  0.392  0.495
#> 9  A->B, A->C, B->D, C->D, D->E 0.023 0.013  0.392  0.495
#> 10 A->C, B->A, B->D, C->D, D->E 0.021 0.033  0.202  0.002
## the two most probable DAGs for n = 5000
t2 <- order(res.n[[3]]$post, decreasing = TRUE)[1:2]
data.frame(DAG = sapply(t2, function(k) arcs(code.to.dag(codes[k], p))),
           posterior = round(res.n[[3]]$post[t2], 3),
           rank.n.75 = match(t2, order(post, decreasing = TRUE)))
#>                            DAG posterior rank.n.75
#> 1 A->B, A->C, B->D, C->D, D->E     0.495         9
#> 2 A->B, B->D, C->A, C->D, D->E     0.495         8
```

The first table gives, for each $`n`$, the largest posterior
probability, the effective number of DAGs, the probability of the
data-generating DAG and the TV distance with its i.i.d. reference; the
second the probabilities of the ten DAGs of Figure . For large $`n`$ the
mass is on the Markov equivalence class of the data-generating DAG: the
DAGs with its skeleton and its v-structure $`B \to D \leftarrow C`$,
i.e. the three orientations of the arcs between $`A`$, $`B`$ and $`C`$
without a collider at $`A`$. The score of **abn** for mixed data is not
score equivalent, so these DAGs get different probabilities; for
$`n = 5000`$ almost all the mass is on two of them, with $`A \to C`$ or
$`C \to A`$ (third table, with their rank for $`n = 75`$). The TV
distance then mainly measures how evenly the chain divides its time
between these two DAGs. The chain switches between them only
occasionally, so the TV distance is several times the i.i.d. reference
and fluctuates with the run length, but it remains small.

## Summary and recommendations

**What was validated.** On a problem small enough to enumerate:

- The exact transition kernels of MC3, REV, MBR and their mixtures leave
  the posterior invariant and satisfy detailed balance up to rounding
  errors: none of the moves is biased.
- The sampler as a user runs it reproduces the exact posterior, with an
  error that decreases like $`N^{-1/2}`$ as for independent draws: with
  the uniform, the Koivisto and a user prior, with `heating < 1` (target
  $`\pi^\beta`$) and for the cold chain of
  [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md).
  It also reproduces the much more concentrated posteriors of larger
  samples ($`n`$ up to 5000).
- The same checks with banned and retained arcs (exact kernels and exact
  posterior) are in the script `makedata/validation-constraints.R` of
  the package sources.

**Recommendations for users.**

- Use MC3 as the main move and REV and MBR as occasional additional
  moves, each with a share of about 5-10% (default
  `prob.rev = prob.mbr = 0.05`). Neither REV nor MBR should be used
  alone: REV cannot reach the empty DAG, MBR alone mixes extremely
  slowly.
- For data with a strongly peaked posterior (many observations), the
  chain may stay in a local optimum for a long time. Run several chains
  from different starting DAGs (`start.dag = "random"` with different
  seeds, or `"hc"`) and compare them; if they disagree, use
  [`mcmcabnHeated()`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
  and check `swap.acceptance`.
- For networks too large to enumerate, compare the arc posterior
  probabilities
  ([`posteriorEdges()`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md))
  of independent long runs with different seeds, starting DAGs and move
  mixtures.

New moves or priors can be tested in the same way: alone and in mixture
with the others, on a flat posterior (few observations), by checking
that the error to the exact target decreases like $`N^{-1/2}`$, and with
the exact transition kernel to tell a wrong acceptance probability from
slow mixing.

## References

Geyer, Charles J. 1991. “Markov Chain Monte Carlo Maximum Likelihood.”
*Computing Science and Statistics: Proceedings of the 23rd Symposium on
the Interface*, 156–63.

Geyer, Charles J. 1992. “Practical Markov Chain Monte Carlo.”
*Statistical Science* 7 (4): 473–83.
<https://doi.org/10.1214/ss/1177011137>.

Grzegorczyk, Marco, and Dirk Husmeier. 2008. “Improving the Structure
MCMC Sampler for Bayesian Networks by Introducing a New Edge Reversal
Move.” *Machine Learning* 71 (2–3): 265–305.

Hastings, W. Keith. 1970. “Monte Carlo Sampling Methods Using Markov
Chains and Their Applications.” *Biometrika* 57 (1): 97–109.
<https://doi.org/10.1093/biomet/57.1.97>.

Koivisto, Mikko, and Kismat Sood. 2004. “Exact Bayesian Structure
Discovery in Bayesian Networks.” *Journal of Machine Learning Research*
5: 549–73.

Kratzer, Gilles, and Reinhard Furrer. 2022. *mcmcabn: Flexible
Implementation of a Structural MCMC Sampler for DAGs*.
<https://CRAN.R-project.org/package=mcmcabn>.

Kratzer, Gilles, Fraser I. Lewis, Barbara Willi, et al. 2020. “Bayesian
Network Modeling Applied to Feline Calicivirus Infection Among Cats in
Switzerland.” *Frontiers in Veterinary Science* 7: 73.
<https://doi.org/10.3389/fvets.2020.00073>.

Kratzer, Gilles, Fraser Lewis, Arianna Comin, Marta Pittavino, and
Reinhard Furrer. 2023. “Additive Bayesian Network Modeling with the R
Package abn.” *Journal of Statistical Software* 105 (8): 1–41.
<https://doi.org/10.18637/jss.v105.i08>.

Lauritzen, Steffen L., and David J. Spiegelhalter. 1988. “Local
Computations with Probabilities on Graphical Structures and Their
Application to Expert Systems.” *Journal of the Royal Statistical
Society, Series B* 50 (2): 157–224.
<https://doi.org/10.1111/j.2517-6161.1988.tb01721.x>.

MacEachern, Steven N., and L. Mark Berliner. 1994. “Subsampling the
Gibbs Sampler.” *The American Statistician* 48 (3): 188–90.

Madigan, David, and Jeremy York. 1995. “Bayesian Graphical Models for
Discrete Data.” *International Statistical Review* 63 (2): 215–32.

Metropolis, Nicholas, Arianna W. Rosenbluth, Marshall N. Rosenbluth,
Augusta H. Teller, and Edward Teller. 1953. “Equation of State
Calculations by Fast Computing Machines.” *The Journal of Chemical
Physics* 21 (6): 1087–92. <https://doi.org/10.1063/1.1699114>.

Scutari, Marco. 2010. “Learning Bayesian Networks with the bnlearn R
Package.” *Journal of Statistical Software* 35 (3): 1–22.
<https://doi.org/10.18637/jss.v035.i03>.

Su, Chengwei, and Mark E. Borsuk. 2016. “Improving Structure MCMC for
Bayesian Networks Through Markov Blanket Resampling.” *Journal of
Machine Learning Research* 17 (118): 1–20.

Werhli, Adriano V., and Dirk Husmeier. 2007. “Reconstructing Gene
Regulatory Networks with Bayesian Networks by Combining Expression Data
with Multiple Sources of Prior Knowledge.” *Statistical Applications in
Genetics and Molecular Biology* 6 (1): Article 15.

## Appendix: code of the exact transition kernels

The kernels of [Section 5.2](#sec-kernels) are built as follows.
`draws()` lists all parent sets a move can draw for a node together with
their log proposal probabilities; `add.transition()` adds a proposal and
its acceptance to the kernel; the MC3, REV and MBR kernels go through
all random choices of the moves.

``` r

keep <- cache$children <= 4 & cache$node.defn[, 5] == 0
cache4 <- list(children = cache$children[keep], node.defn = cache$node.defn[keep, 1:4],
               mlik = cache$mlik[keep])
p4 <- 4
codes4 <- enumerate.dags(p4)
dags4 <- lapply(codes4, code.to.dag, p = p4)
lp4 <- dag.logscores(codes4, cache4, p4)
post4 <- normalize(lp4)
M4 <- length(codes4)
idx4 <- function(d) match(dag.to.code(d), codes4)

ns <- asNamespace("mcmcabn")
Z <- matrix(0, p4, p4)                        # no banned or retained arcs
sc4 <- cbind(cache4$node.defn, cache4$mlik)   # cache in the format used by the moves
## all parent sets of 'v' that contain 'include' and no descendant of v in 'dag',
## with their (log) proposal probabilities
draws <- function(v, dag, include = NULL) {
  cand <- ns$localCandidates(v, sc4, cache4, p4, include = include,
                              exclude = ns$dagDescendants(dag, v))
  w <- ns$localLogWeights(cand, v, 1, 1)
  list(parents = cand$parents, logq = w - ns$logSumExp(w))
}
add.transition <- function(K, a, b, log.q.fwd, log.q.rev) {
  acc <- exp(min(0, lp4[b] - lp4[a] + log.q.rev - log.q.fwd))
  K[a, b] <- K[a, b] + exp(log.q.fwd) * acc
  K[a, a] <- K[a, a] + exp(log.q.fwd) * (1 - acc)
  K
}
## MC3: q(G -> G') = 1 / (|T(G)| n_t(G)); the reverse move has the reverse type
reverse.type <- c(removal = "addition", addition = "removal", reversal = "reversal")
K.mc3 <- matrix(0, M4, M4)
for (a in 1:M4) {
  types <- ns$mc3MoveTypes(dags4[[a]], p4, 3)
  for (t in types) {
    nbs <- ns$mc3Neighbors(dags4[[a]], t, Z, Z, 3)
    if (!length(nbs)) { K.mc3[a, a] <- K.mc3[a, a] + 1 / length(types); next }
    for (g in nbs)
      K.mc3 <- add.transition(K.mc3, a, idx4(g),
        log.q.fwd = -log(length(types)) - log(length(nbs)),
        log.q.rev = -log(length(ns$mc3MoveTypes(g, p4, 3))) -
                    log(length(ns$mc3Neighbors(g, reverse.type[[t]], Z, Z, 3))))
  }
}
## REV: arc i -> j (prob 1/N), new parents of i (containing j), then new parents of j
K.rev <- matrix(0, M4, M4)
for (a in 1:M4) {
  G <- dags4[[a]]
  E <- ns$revArcs(G, Z, Z)                   # rows: (child j, parent i)
  if (!nrow(E)) { K.rev[a, a] <- 1; next }    # no arc to reverse: the chain stays
  for (e in 1:nrow(E)) {
    j <- E[e, 1]; i <- E[e, 2]
    M.dot <- G; M.dot[c(i, j), ] <- 0
    d.i <- draws(i, M.dot, include = j)
    for (m in seq_len(nrow(d.i$parents))) {
      M.cross <- M.dot; M.cross[i, ] <- d.i$parents[m, ]
      d.j <- draws(j, M.cross)
      for (k in seq_len(nrow(d.j$parents))) {
        G.new <- M.cross; G.new[j, ] <- d.j$parents[k, ]
        ## reverse: reverse j -> i in G.new, redraw old parents of j (containing i), then of i
        r.j <- draws(j, M.dot, include = i)
        back <- M.dot; back[j, ] <- G[j, ]
        r.i <- draws(i, back)
        K.rev <- add.transition(K.rev, a, idx4(G.new),
          log.q.fwd = -log(nrow(E)) + d.i$logq[m] + d.j$logq[k],
          log.q.rev = -log(nrow(ns$revArcs(G.new, Z, Z))) +
                      r.j$logq[ns$rowMatch(r.j$parents, G[j, ])] +
                      r.i$logq[ns$rowMatch(r.i$parents, G[i, ])])
      }
    }
  }
}
## MBR: node i (prob 1/p), child order sigma, then all parent sets of i and of its children
complete <- function(i, dag, sigma, logq) {   # all completions for the remaining children
  if (!length(sigma)) return(list(list(dag = dag, logq = logq)))
  d <- draws(sigma[1], dag, include = i)
  do.call(c, lapply(seq_len(nrow(d$parents)), function(m) {
    dag2 <- dag; dag2[sigma[1], ] <- d$parents[m, ]
    complete(i, dag2, sigma[-1], logq + d$logq[m]) }))
}
logq.of <- function(i, G0, sigma, target) {   # log q of drawing the parent sets of 'target'
  dag <- G0; lq <- 0
  for (v in c(i, sigma)) {
    d <- draws(v, dag, include = if (v == i) NULL else i)
    lq <- lq + d$logq[ns$rowMatch(d$parents, target[v, ])]
    dag[v, ] <- target[v, ]
  }
  lq
}
K.mbr <- matrix(0, M4, M4)
for (a in 1:M4) {
  G <- dags4[[a]]
  for (i in 1:p4) {
    ch <- which(G[, i] == 1)
    G0 <- G; G0[i, ] <- 0; G0[ch, -i] <- 0
    orders <- permutations(ch)
    for (sigma in orders) {
      d <- draws(i, G0)
      for (m in seq_len(nrow(d$parents))) {
        G1 <- G0; G1[i, ] <- d$parents[m, ]
        for (prop in complete(i, G1, sigma, d$logq[m]))
          K.mbr <- add.transition(K.mbr, a, idx4(prop$dag),
            log.q.fwd = -log(p4) - log(length(orders)) + prop$logq,
            log.q.rev = -log(p4) - log(length(orders)) + logq.of(i, G0, sigma, G))
      }
    }
  }
}
reachable <- function(K, from) {              # states reachable from 'from'
  r <- from
  repeat { r.new <- unique(c(r, which(colSums(K[r, , drop = FALSE] > 0) > 0)))
           if (length(r.new) == length(r)) return(r); r <- r.new }
}
check <- function(K) {
  flow <- post4 * K
  ev <- sort(Mod(eigen(K, only.values = TRUE)$values), decreasing = TRUE)
  start <- which.max(post4)
  c(stationarity = max(abs(post4 %*% K - post4)),
    detailed.balance = max(abs(flow - t(flow))),
    reachable = length(reachable(K, start)),
    spectral.gap = 1 - ev[2],
    relaxation.time = 1 / (1 - ev[2]))
}
kernels <- list("MC3" = K.mc3, "REV" = K.rev, "MBR" = K.mbr,
                "default: 0.9 MC3 + 0.05 REV + 0.05 MBR" = 0.9 * K.mc3 + 0.05 * K.rev + 0.05 * K.mbr,
                "0.8 MC3 + 0.1 REV + 0.1 MBR" = 0.8 * K.mc3 + 0.1 * K.rev + 0.1 * K.mbr,
                "0.5 MC3 + 0.5 MBR" = 0.5 * K.mc3 + 0.5 * K.mbr)
kc <- t(sapply(kernels, check))
signif(kc, 3)
```
