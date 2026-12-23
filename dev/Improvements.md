# Improvements (branch `bugfix-sampler`)

Changes that are not bug fixes (new output, warnings, usability). Each entry: the issue, why it
matters, and the change. Bug fixes are listed in `BugFixes.md`, which also explains how the
changes were made (with the AI coding assistant Claude) and which reviews were AI-generated.

| # | Area | Issue | Change |
|---|------|-------|--------|
| 1 | Swap diagnostic (`R/mcmc-heated.R`) | Follow-up of BugFixes.md #27: the swap acceptance is no longer reported, so there is no diagnostic of the exchange between the tempered chains. | New output `swap.acceptance`: proportion of accepted swaps per pair of chains after burn-in. |
| 2 | Prior arguments overridden or ignored silently (`R/mcmc.R`, `R/mcmc-heated.R`) | A given `prior.dag` replaces an explicit `prior.choice = 1/2` by 3 without notice; `prior.lambda` without `prior.dag` is ignored without notice. | Warnings in both cases (not when `prior.choice` is left at its default). |
| 3 | Validation with constraints, swap unit test (`tests/testthat/test.R`) | The exactness checks covered priors, per-node limits and tempering, but no banned/retained arcs; the swap was only checked against an exact posterior, and the vignette only ran the coupled sampler with a uniform prior. | Script `makedata/validation-constraints.R`: exact-kernel and exact-posterior checks with banned/retained arcs; analytic unit test of the swap acceptance with prior. |
| 4 | Scalar `max.parents` in internal helpers (`R/mc3.R`, `R/mcmcabn-utiles.R`) | Since BugFixes #22 `mc3.move.types()`, `mc3.neighbors()` and `random.start.dag()` require a per-node vector; a scalar gives `NA` comparisons (e.g. in the kernel chunk of the validation vignette). | A single number is used for all nodes (`node.vector()`), as in abn. |
| 5 | Performance of the moves (branch `perf-scoring`; `R/mcmcabn-utiles.R`, `R/mc3.R`, `R/REV.R`, `R/MBR.R`) | `score.dag()` rescores whole DAGs by linear search of the cache (twice per MC3 step), MC3 builds the full neighborhood of G and of G' only to count it (external AI-generated review A9). | Three commits: 5.a cache index, 5.b incremental local scores, 5.c MC3 neighbor counting without building the graphs; each with identical samples for the same seed. |
| 6 | Code style (`R/`, `tests/`) | Inconsistent layout: 4-space indentation, `if` bodies without braces, garbled file headers, missing spaces after commas, `#` and around operators, single quotes and `;` in the tests; commented-out code, `1:length()` loops. | Commits with the parsed code unchanged (6.a-6.g) or unchanged for every reachable input (6.h): 6.a indentation, 6.b braces, 6.c file headers, 6.d spacing after commas and `#`, 6.e operator spacing, 6.f quotes and semicolons in the tests, 6.g commented-out code, 6.h `seq_along()`. |
| 7 | Names and interface closer to abn, release 1.0.0 (stage 3, after tag `stage2-style`) | Internal function names that R takes for S3 methods (`formula.mcmcabn`, `update.local`, ...), a local copy of an abn function. | 7.a camelCase for the S3 look-alikes, `strsplits` from abn; 7.b camelCase for the other internal functions; 7.c `mcmcabnHeated()`; 7.d `query(object = )`; 7.e output `data.dists`; 7.f scores on the abn scale, output `score`; 7.g `data.dists` and `max.parents` from the cache; 7.h line length 100. |
| 8 | Release 1.0.0: DESCRIPTION, documentation, data, site (stage 4, after tag `stage3-abn-names`) | Authors, links and documentation still describe the archived CRAN version 0.x hosted at math.uzh.ch. | 8.a authors and maintainer; 8.b links and README; 8.c pkgdown site on GitHub pages; 8.d data regenerated, new data set `sim5`; 8.e advanced vignette; 8.f version 1.0.0, NEWS, CITATION; 8.g help pages. |
| 9 | Second external review of 1.0.0, AI-generated (G1-G15, C1-C16, see BugFixes.md #34) | Findings that are not bugs: tests check implementation consistency more than the invariant distribution; acceptance statistics, warnings, documentation of the target, packaging. | 9.a exact-kernel unit test; 9.b move counts over all steps; 9.c warning without MC3 moves; 9.d target with bic/aic/mdl documented; 9.e FCV script; 9.f shipped samples regenerated; 9.g packaging; 9.h NEWS; 9.i validation vignette re-rendered. |

## 1. Swap acceptance of `CoupledHeatedmcmcabn()` (follow-up of BugFixes.md #27; commit message: BugFixes.md #29)

**Issue.** Since BugFixes.md #27 `alpha` refers to the cold chain's move; the swap acceptance probability,
previously (inconsistently) returned as `alpha`, is not reported at all. Swap acceptance is the
main diagnostic of parallel tempering: too few accepted swaps between chains of neighboring
temperatures means the hot chains do not help the cold one (temperatures too far apart).

**Change.** The sampler counts proposed and accepted swaps per pair of chains after the burn-in
and returns `swap.acceptance`, an `n.chains x n.chains` symmetric matrix of acceptance
proportions (`NA` on the diagonal and for pairs never proposed). No additional random draws:
the samples are unchanged. Example (asia, 2 parents, `heating = 0.05`, 4 chains): rates
decrease with the temperature gap, 0.97 (chains 1-2) to 0.79 (chains 1-4); with `heating = 0`
all swaps are accepted. Help page updated; new tests. Test suite: 81/81 pass.

## 2. Warnings when prior arguments are overridden or ignored (commit message: BugFixes.md #30)

**Issue.** If `prior.dag` is given, both samplers set `prior.choice <- 3`, also when the user
explicitly asked for `prior.choice = 1` or `2`; a `prior.lambda` without `prior.dag` has no
effect. In both cases the run silently uses a different prior than the call suggests.

**Change.** Warning "prior.dag is given: the user prior (prior.choice = 3) is used instead of
prior.choice = k." if `prior.choice` was given explicitly (`!missing(prior.choice)`) and is not
3; no warning when it is left at its default, so `mcmcabn(..., prior.dag = G)` stays silent as
documented. Warning "prior.lambda is ignored without prior.dag." otherwise. The behavior
(prior used) is unchanged. All calls in the help pages, vignettes and tests stay silent. Help
pages document the rule; new tests. Test suite: 84/84 pass.

## 3. Validation with banned/retained arcs and unit test of the swap (external AI-generated review, C1/C5)

**Issue.** The external AI-generated static review recommends (C5) to compare MC3, REV, MBR and their mixtures
with the exact posterior on a small network with banned and retained arcs, and (C1) to test the
swap acceptance analytically with two DAGs of equal score and different priors. Our exactness
checks covered the priors, per-node `max.parents` and tempering, but never a cache with
constraints; the validation vignette runs `CoupledHeatedmcmcabn()` only with the uniform prior
(which is why BugFixes #21 was not caught there).

**Script.** `makedata/validation-constraints.R` (run from the package root with the current
version installed; it takes the data, cache and enumeration helpers from the vignette source).

**Exact kernels with constraints.** 4-node subproblem of the validation vignette with retained
A -> B and banned C -> A, B -> D (96 admissible DAGs): the exact transition kernels of MC3, REV,
MBR and of the mixtures 0.8/0.1/0.1 and 0.5/0.5, built with the package's own helpers, satisfy
stationarity and detailed balance to about 3e-17; no move ever proposes an inadmissible DAG.
With constraints REV and MBR can find no admissible parent set (the sampler then stays); this
"no move" mass has to be put on the diagonal of the reconstructed kernel (it does not occur
without constraints). Relaxation times: MC3 29, MBR 105, 0.8 MC3 + 0.1 REV + 0.1 MBR 16.

**Exact posterior with constraints.** 5-node problem of the vignette, retained A -> B, banned
C -> A, E -> D, B -> D (2 932 admissible DAGs, Koivisto prior, effective number 8.3). All samples
satisfy the constraints. TV distance at N = 5 000 / 20 000 (i.i.d. reference 0.037 / 0.019):
MC3 0.093 / 0.060, MC3 + REV 0.110 / 0.051, MC3 + MBR 0.075 / 0.030, all moves 0.075 / 0.044,
all moves with user prior 0.093 / 0.047, coupled (3 chains, Koivisto prior) 0.062 / 0.027;
MC3 at 80 000: 0.040 (i.i.d. 0.009), i.e. TV keeps decreasing (slow mixing, no plateau).

**Unit test.** New test "swap acceptance includes the structural prior": for two DAGs with
equal scores and prior choices 1-3, `.swap.alpha(.chain.log.post(...))` equals
`min(1, exp((beta1 - beta2)(lpost2 - lpost1)))`. Test suite: 115/115 pass.

**Update after the vignette rework (8a00f02).** The script takes its problem from the vignette
source, and the rework changed it (n = 75 instead of 150, local scores `mlik` of
`abn::buildScoreCache()` instead of hand-coded glm/lm scores), so the numbers above are not
comparable any more. The script also stopped running (the extracted chunks now draw a figure
with `draw.dag()`, and abn was loaded only in the vignette's setup chunk); it now loads abn and
stubs `draw.dag()`. Results on the reworked problem (code of stage 3, seed-identical samples as
tag `stage1-bugfixes`): exact kernels, retained A -> B, banned C -> A, B -> D (96 admissible
DAGs): stationarity and detailed balance to about 1e-16 for MC3, REV, MBR and the mixtures, no
inadmissible proposal; relaxation times MC3 21.5, MBR 23 600 (slow MBR-only mixing on this
score-equivalent problem), 0.8 MC3 + 0.1 REV + 0.1 MBR 12.4, 0.5 MC3 + 0.5 MBR 15.8. Exact
posterior on the 5-node problem (2 932 admissible DAGs, effective number 8.3), TV at N = 5 000 /
20 000 (i.i.d. reference 0.039 / 0.020): MC3 0.159 / 0.065, MC3 + REV 0.142 / 0.056, MC3 + MBR
0.083 / 0.051, all moves 0.104 / 0.088, all moves with user prior 0.136 / 0.084, coupled
(3 chains) 0.055 / 0.025; all samples satisfy the constraints.

## 4. Scalar `max.parents` in the internal helpers

**Issue.** Since BugFixes #22 the samplers pass `max.parents` as a vector with one value per
node, and the internal helpers `mc3.move.types()`, `mc3.neighbors()` and `random.start.dag()`
index it per node. Called with a single number (as abn allows for `max.parents`), they compare
with `max.parents[a] = NA` for `a > 1` and fail. This broke the exact-kernel chunk of the
validation vignette, which calls `mc3.move.types(dag, p4, 3)` and `mc3.neighbors(..., 3)` (the
shipped PDF was rendered before #22).

**Change.** New helper `node.vector()`: a single `max.parents` is expanded to
`rep(max.parents, n.var)` in these helpers, coherent with `abn::buildScoreCache()`. The vignette
source stays unchanged; its kernel chunk runs again with the same results (stationarity and
detailed balance of all kernels to about 1e-16, 543 states). The samplers already pass vectors,
so runs are unchanged. New test (scalar and vector give the same neighborhoods and move types).

## 5. Performance of the moves (external AI-generated review A9; branch `perf-scoring`)

Pure performance: the sampled DAGs and scores must stay identical for the same seed.

**Profile (before).** `mcmcabn()` on asia, 8 nodes, 4-parent cache, 2 000 steps, default mix
(90 % MC3): 1.8 s, about 0.9 ms per step. Shares of the run time: `MC3()` 78 %,
`score.dag()` 42 % (of which `row.match()` 29 %), `mc3.neighbors()` 35 % (of which
`topoSortMAT()` 7 %), REV + MBR 13 %.

**Where the time goes.**
1. `score.dag()` rescores whole DAGs: for each of the n nodes it selects that node's rows of the
   cache (a logical scan over the whole cache) and compares them elementwise with the parent set.
   MC3 calls it twice per step (G and G'), although the score of G is the current state and G'
   differs from G in one node (addition/removal) or two (reversal); REV changes two nodes, MBR
   the node and its children. Cost per call about n x (rows per node) x n instead of a lookup of
   one or two local scores.
2. MC3 builds the whole neighborhood twice to count it: `mc3.neighbors()` loops over all n^2
   ordered pairs, builds a full n x n copy for each admissible one and runs a topological sort
   (cycle check) on it; once for G (to draw a neighbor) and once for G', only for the count
   n_t'(G') in the Hastings ratio: O(n^2) copies and up to O(n^2) sorts of cost O(n^2), twice
   per step.

Both are negligible on asia but grow quickly with the number of nodes and parents: the cache has
about n * choose(n - 1, k) rows (about 23 000 for 20 nodes and 3 parents), the neighborhood
construction grows roughly like n^4.

**5.a Cache index.** At the start encode each parent set as an integer key (bit j set if node j
is a parent) and store, per node, the row indices in the cache and a lookup key -> local score
(`match()` on the key vector, or an environment). `score.dag()` and `local.candidates()` (REV,
MBR) use the precomputed per-node rows and the keys instead of scanning the cache and comparing
rows.

*Done (5.a).* `.cache.index()` builds per node the cache rows and parent-set keys once (after
the start DAG is scored) and stores them as `score.cache$index.mcmcabn` in the samplers' local
copy of the cache; `score.dag()` looks up the row by `match()` on the keys, `local.candidates()`
takes the precomputed rows. Without index (e.g. the helpers called by the exact-kernel code of
the vignette and of `makedata/validation-constraints.R` with their own caches, or more than 52
nodes) the cache is searched as before. Checks: bit-identical output (DAGs, scores, alpha,
method, rejection, heating, coupled scores, swap acceptance) of old and new code for 9
configurations (asia 2/4 parents, priors 1-3, heating < 1 and schedule > 1, bic cache with
retained/banned arcs, coupled sampler, the `makedata/makedata.R` call reproducing
`mcmc.2par.asia`); new test comparing indexed and unindexed lookups. Time: factor 1.5-1.9 on
asia (e.g. 4 parents 2.47 s -> 1.47 s; `makedata` call 78.5 s -> 42.1 s). Profile after 5.a
(same run as above: 1.0 s): `score.dag()` 8 % (was 42 %), `mc3.neighbors()` 50 % (of which
`topoSortMAT()` 18 %), `local.candidates()` 9 %.

**5.b Incremental local scores.** The state of the chain becomes the DAG plus the vector of its n
local scores (and local log priors; the structural prior is decomposable over nodes as well).
A move looks up the local scores of the changed nodes only; the score difference is the sum of
(new - old) over these nodes. Caveat: summing only the changed terms can differ from the full
sum in the last bits. The returned scores are therefore kept as full sums (exactly as now); for
the acceptance decision identical runs are checked empirically (an acceptance test on such a
boundary is practically impossible but not guaranteed).

*Done (5.b).* New helpers `local.score.of()` (lookup of one node, indexed or not),
`local.scores()` (all nodes), `sum.local()` (DAG score: sum node by node with
`sum(value, score)`, exactly as `score.dag()` always did) and `update.local()` (looks up only
the nodes whose parent set changed). `score.dag()` is now `sum.local(local.scores())`. MC3, REV
and MBR take and return the local scores of the current DAG (`local`, optional argument, computed
if missing); both samplers keep them as part of the state (per chain in the coupled sampler,
exchanged with the DAGs on accepted swaps). Since the DAG scores are still summed over all nodes
in the same order, scores and acceptance probabilities are bit-identical by construction (no
empirical caveat). Checks: same 9 configurations as in 5.a, bit-identical to the code before 5.a;
new test that the kept local scores and scores equal a full rescoring after every move.
Time on asia: 4 parents 2.47 s (before 5.a) -> 1.47 s (5.a) -> 1.27 s; `makedata` call 78.5 s ->
42.1 s -> 37.0 s. Synthetic cache with 15 nodes, up to 3 parents (7 050 rows, random scores),
500 steps: 2.5 s -> 0.6 s, identical samples; profile there: scoring 70 % -> about 3 %, the MC3
neighborhood construction is now 70 % (`topoSortMAT()` 21 %).

**5.c MC3 neighbor counting.** One transitive closure (reachability between nodes, O(n^3) or
cheaper) gives the valid moves as logical matrices: removals = non-retained arcs (no cycle check
needed); additions b -> a = admissible (not banned, room for a parent) and a does not reach b;
reversals of a -> b = admissible and b not reachable from a except via the direct arc. The
count is the sum, the drawn move an index into them; only the chosen G' is built, and the same
computation on G' gives the count of the reverse move.

*Done (5.c).* New helpers `dag.reach()` (transitive closure, n Warshall steps of vectorized
n x n operations), `mc3.moves()` (valid moves of one type as a logical matrix: removals = arcs
not retained; additions b -> a without a path a -> ... -> b; reversals of b -> a without another
child of b reaching a, i.e. `(A %*% D)[b, a] == 0`; plus the existing parent-limit, ban and
retain conditions) and `mc3.apply()` (builds the chosen neighbor). `MC3()` draws an index into
the valid pairs, listed in the order of the double loop of `mc3.neighbors()` (a outer, b inner),
with the same `sample()` call, and counts the reverse moves of G' as `sum(mc3.moves(...))`;
only the chosen G' is built. `mc3.neighbors()` is kept as reference (exact-kernel code of the
vignette and of `makedata/validation-constraints.R`). Checks: exhaustive comparison on all 543
DAGs on 4 nodes, all move types, `max.parents` 3, 2 and per node (1, 3, 2, 1), without and with
retained/banned arcs: identical neighbor lists including their order in all 6 939 cases (part
of it as new test); the 9 configurations of 5.a bit-identical to the code before 5.a; synthetic
caches bit-identical. Test suite: 2 090/2 090 pass (30 s).

**Result (code before 5.a -> after 5.c, identical samples).**

| Run | before | 5.a | 5.b | 5.c |
|---|---|---|---|---|
| asia, 2 parents, 3 000 steps (`m2.p2`) | 1.92 s | 1.28 s | 1.10 s | 0.77 s |
| asia, 4 parents, 3 000 steps (`m4.p2`) | 2.47 s | 1.47 s | 1.27 s | 0.81 s |
| `makedata/makedata.R` call (`mcmc.2par.asia`, 101 000 steps) | 78.5 s | 42.1 s | 37.0 s | 21.7 s |
| synthetic, 15 nodes, <= 3 parents (7 050 rows), 500 steps | 2.5 s | | 0.6 s | 0.2 s |
| synthetic, 20 nodes, <= 3 parents (23 200 rows), 500 steps | 8.0 s | | | 0.3 s |

Profile after 5.c (15 nodes): no dominant part left (`MC3()` 39 % in total, REV 9 %,
`local.candidates()` 9 %, local score lookups about 12 %).

**Guarantees and checks (each commit).**
- Same random draws: the same RNG calls in the same order; valid moves enumerated in the order
  of the current double loop (a outer, b inner), so `sample()` picks the same neighbor.
- Identical output: the `makedata/makedata.R` call reproduces `mcmc.2par.asia` (DAGs and
  scores), plus seed-identical comparison of old and new code for both samplers, all moves and
  priors, with and without banned/retained arcs (`makedata/validation-constraints.R` setting).
- Reference implementations: `mc3.neighbors()`, `mc3.move.types()` and `local.candidates()` are
  kept (used by the exact-kernel checks of the validation vignette and of
  `makedata/validation-constraints.R`); new tests compare the fast counts with them on all DAGs of
  the 4-node problems, with and without constraints.
- Test suite and the profile/benchmark above repeated after each commit.

**Expected gain.** On asia probably a factor 3-10; on larger networks orders of magnitude, since
the terms growing like n^4 and with the cache size disappear.

## 6. Code style (stage 2, after tag `stage1-bugfixes`)

Layout-only changes, one commit each. Checks after each commit: the parsed code is identical to
before (token comparison ignoring whitespace, comments and added braces) and the test suite
passes (`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 2090 ]`). styler 1.11.0 is run with its cache
deactivated (`styler::cache_deactivate()`): the cache skips code it considers already styled and
silently ignored a custom rule.

### 6.a Indentation

**Change.** Indentation of `R/` and `tests/` changed from 4 to 2 spaces (tidyverse style),
done with `styler::style_dir(d, scope = I("indention"), recursive = TRUE)`, i.e. indentation
only: no braces, line breaks, spacing or quotes changed. `git diff -w` is empty (1560 lines
re-indented in 12 files).

### 6.b Braces around `if` bodies

**Change.** `if` bodies without braces get `{ }` (73 cases: the input checks and one-line guards
such as `if (is.na(k)) return(NULL)`), as in the tidyverse style. Done with only the styler
rules `wrap_if_else_while_for_function_multi_line_in_curly` and `style_line_break_around_curly`;
the latter also puts the body of one-line braced `if`s on its own line and removes empty lines
directly after `{` or before `}`.

### 6.c Garbled file headers

**Issue.** An old automatic reformatting collapsed the file headers into one comment line
(e.g. `#### mcmcabn.R --- Author : Gilles Kratzer Document created: 22/10/2019 -`), partly with
wrong file names. **Change.** Removed in 8 files of `R/`; authorship is recorded in
`DESCRIPTION`. The intact header of `tests/testthat/test.R` is kept.

### 6.d Spacing after commas and in comments

**Change.** One space after every comma not followed by a line break (`tmp.dag[,,c]` ->
`tmp.dag[, , c]`, `score.dag(dag.tmp,score.cache,sc)` -> `score.dag(dag.tmp, score.cache, sc)`)
and comments start with `# ` / `## ` (`#EOF` -> `# EOF`, `##-----` -> `## -----`). Done with a
small custom styler rule for the commas plus styler's `start_comments_with_space`; spacing
around operators is not changed. lintr's `commas_linter` reports nothing afterwards.

### 6.e Spacing around operators

**Change.** Binary operators get one space on each side (`1/(1+heating*(j-1))` ->
`1 / (1 + heating * (j - 1))`, `x<-y` -> `x <- y`, `tol=0.0001` -> `tol = 0.0001`); unary
minus, `^` and `:` stay tight (`-log(n)`, `c(-1, 0)`, `y[-i]`). Formulas with a compound
right-hand side in the tests are written `~ A | B` (same formula object). Done with the styler
rules `spacing_around_op`, `style_space_around_math_token`, `style_space_around_tilde` and
`remove_space_after_unary_plus_minus_nested` only (without the last one the unary minus gets a
space). `git diff -w` is empty; lintr's `infix_spaces_linter` reports nothing in `R/` and
`tests/` afterwards.

### 6.f Quotes and semicolons in the tests

**Change.** In `tests/testthat/test.R` single-quoted strings use double quotes (3 cases) and
lines with several statements separated by `;` are split into one statement per line (22
lines). Done with the styler rules `fix_quotes` and `resolve_semicolon` only. `R/` had neither.

### 6.g Commented-out code

**Change.** Removed 13 lines of dead commented-out code: a debug `# print(score)` and an old
`# rejection <- 0` in `R/mcmc-heated.R`, an old `# utils::globalVariables(...)` note in
`R/plot-mcmcabn.R`, and in `tests/testthat/test.R` `# library(...)`, `# data(...)`, an old
`# colnames(asia) <- ...` (twice) and a superseded `# out.sim.0 <- simulateAbn(...)` call, each
with the blank line it left. lintr's `commented_code_linter` reports nothing afterwards.

### 6.h `seq_along()` instead of `1:length()`

**Issue.** `1:length(x)` gives `c(1, 0)` for an empty `x`, so a loop over it runs twice instead
of never. **Why not a bug fix.** None of the 5 cases (`formula.mcmcabn()` in
`R/mcmcabn-utiles.R`: loops over `name`, `f.p` and both sides of each `child|parent` term;
`plot.mcmcabn()`: index of `x$scores`) can get an empty vector: the name loop runs only if a
name contains a special character, the terms are checked to be non-empty `child|parent` just
before, and a sampler output has at least two scores. **Change.** `seq_along(x)`; same result
for every reachable input. lintr's `seq_linter` reports nothing afterwards.

## 7. Names and interface closer to abn, release 1.0.0 (stage 3, after tag `stage2-style`)

Decisions of the maintainer: version 1.0.0 without backward compatibility (the CRAN version has
been archived for a long time); internal *functions* follow abn's camelCase, arguments and
local variables keep their names; the S3 methods, `MC3`/`REV`/`MBR`, `%!in%`, the class
`"mcmcabn"` and `query()` keep their names.

### 7.a Internal functions that look like S3 methods; `strsplits`

**Issue.** `formula.mcmcabn` is, for R, the `formula()` method of class `"mcmcabn"` (the class of
the sampler output); `update.local`, `sum.local`, `rev.arcs` and `log.sum.exp` look like methods
of `update()`, `sum()`, `rev()` and `log()`. abn renamed its own parser `formula_abn` for the same
reason. `strsplits` is an identical copy of abn's exported `strsplits()` (abn is imported).
**Change.** `formulaMcmcabn`, `updateLocal`, `sumLocal`, `revArcs`, `logSumExp` (also in
`makedata/validation-constraints.R` and `vignettes/src/mcmcabn-validation.Rmd`); local
`strsplits` deleted, abn's is used. **Checks.** All `ns$...` / `mcmcabn:::...` references in
tests, `makedata/` and vignettes exist in the installed package; tests pass
(`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 2090 ]`).

### 7.b Other internal functions in camelCase

**Change.** The remaining 25 internal functions follow abn's camelCase: `scoreDag`,
`localScores`, `localScoreOf`, `localCandidates`, `localLogWeights`, `logPriorDag`, `mc3Apply`,
`mc3Moves`, `mc3MoveTypes`, `mc3Neighbors`, `dagDescendants`, `dagReach`, `isAcyclic`, `rowMatch`,
`nodeVector`, `randomStartDag`, `randomTopoOrder`, and with leading dot `.testsMcmcabn`,
`.cacheIndex`, `.chainLogPost`, `.checkStartSupport`, `.matchNames`, `.maxParentsCheck`,
`.querySupport`, `.swapAlpha` (formerly `score.dag`, ..., `.swap.alpha`). Also in the tests,
`makedata/validation-constraints.R` and `vignettes/src/mcmcabn-validation.Rmd`; none of the
names was used for a variable, list component or argument. **Checks.** No undefined function
(`codetools::checkUsagePackage()`), all `ns$...` / `mcmcabn:::...` references exist, tests pass
(`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 2090 ]`).

### 7.c `CoupledHeatedmcmcabn()` renamed `mcmcabnHeated()`

**Change.** The exported parallel-tempering sampler follows abn's camelCase (lowercase start)
and the package name: `mcmcabnHeated()`; no deprecated alias (release 1.0.0). Help page
`man/mcmcabnHeated.Rd` (alias `CoupledHeated` dropped), tests, `makedata/validation-constraints.R`
and the validation vignette source updated; the pkgdown site `docs/` is regenerated in stage 4.
**Checks.** `R CMD check --ignore-vignettes` (tests included): Status OK.

### 7.d `query(mcmcabn = )` renamed `query(object = )`

**Change.** The argument holding the sampler output is called `object`, as in abn
(`fitAbn(object = )`, `simulateAbn(object = )`), instead of having the name of the function
`mcmcabn()`. Help page, tests, `vignettes/mcmcabn.Rmd` and `inst/FCV-analysis/FCV-analysis.R`
updated; positional calls `query(x)` are unaffected. **Checks.** `R CMD build` (with
vignettes) and `R CMD check`: Status OK.

### 7.e Output component `data.dist` renamed `data.dists`

**Change.** The sampler output stores the node distributions as `data.dists`, the name of the
input argument and of the abn cache component (was `data.dist`). `query()` and the texts in
`man/query.Rd`, `vignettes/mcmcabn.Rmd` and `inst/FCV-analysis/FCV-analysis.R` follow. In
`data/mcmc_asia.rda` only this component of `mcmc.2par.asia` and `mcmc.4par.asia` is renamed
(all other content identical, same xz compression); the data are regenerated in stage 4.
**Checks.** `R CMD build` (with vignettes) and `R CMD check` (with examples): Status OK.

### 7.f Scores on the abn scale; the output records the score

**Issue.** For bic/aic/mdl the samplers returned `scores` (and `score.coupled`) as `-score`, the
negated cache value (2 times the log target `-score/2`, kept for backward compatibility after
BugFixes.md #19), while abn's `searchHeuristic()` and `fitAbn()` report the score itself
(smaller is better). The output did not record which score was used. **Change (decision of the
maintainer).** Scores are reported on the scale of the cache, as in abn: mlik as is, bic/aic/mdl
as the score itself; the sampled target is unchanged (`exp(-score/2)`). New output component
`score`. `plot()` and the summary printout use the direction: best score = minimum for
bic/aic/mdl (dashed line, cumulative minimum for `max.score = TRUE`, "Minimum score (bic, smaller
is better)"); objects without `score` (earlier versions) count as mlik, read with `[[ ]]` to
avoid the partial match of `$score` on `scores`. `plot()` selects its columns by name instead of
position. Help pages (`mcmc.Rd`, `mcmcabnHeated.Rd`, `plot.Rd`, `summary.Rd`) updated.
**Checks.** New test: for bic every returned score equals the bic of the sampled DAG in the
cache for both samplers (also `score.coupled[, 1]`), and `score` is recorded; the hill-climbing
start test now expects `min(hc$scores)`. Tests pass (`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 2096 ]`,
`tests/testthat.Rout.save` updated); `R CMD build` (with vignettes) and `R CMD check`: Status OK.

### 7.g `data.dists` from the cache; a smaller `max.parents` restricts the cache

**Issue.** `mcmcabn()` and `mcmcabnHeated()` required `data.dists`, although the abn cache
contains it (abn's `mostProbable()` and `searchHeuristic()` take it from the cache), and
checked that it repeats the cache's variables in the same order. `max.parents` had to equal the
cache value, so a search with fewer parents needed a new cache. **Change (decision of the
maintainer).** The argument `data.dists` is removed; the node distributions and variable names
are taken from `score.cache$data.dists` (an error if the cache has no named `data.dists`).
`max.parents = NULL` takes the cache value as before; a smaller value (scalar, per-node vector
or list) restricts the cache to parent sets of at most that size (new internal
`.restrictCache()`; the result equals the cache that `abn::buildScoreCache()` builds with this
`max.parents`, same rows in the same order); a larger value is an error, as is a restriction
that leaves a node without parent set (retained arcs). All calls in tests, help pages,
vignettes, `makedata/` and `inst/FCV-analysis/` updated (85 calls, by a call-aware rewrite that
removed the named argument or the third positional one); the hand-built cache of
`makedata/validation-constraints.R` gets `data.dists`. **Checks.** New tests: a cache without
or with unnamed `data.dists` is an error; `max.parents` larger than the cache is an error; a
smaller `max.parents` gives exactly the samples of a cache built with it, for both samplers; a
per-node restriction and `max.parents = 0` are respected. Old tests of the `data.dists` order
and of "max.parents must match the cache" replaced. Tests pass (`[ FAIL 0 | WARN 0 | SKIP 0 |
PASS 2098 ]`, `tests/testthat.Rout.save` updated); `R CMD build` (with vignettes) and
`R CMD check`: Status OK. Seed-identical samples (DAGs, moves, rejections, acceptance
probabilities, scores) as tag `stage1-bugfixes` for 9 settings (MC3, REV, MBR, mixtures, user
and uniform prior with heating, hill-climbing start, coupled sampler, bic up to the sign of
7.f): stages 2 and 3 do not change the sampler.

### 7.h Line length 100; rewrapped signatures

**Change.** All lines of `R/` (78) and `tests/testthat/test.R` (32) are at most 100 characters.
`mcmcabn()` and `mcmcabnHeated()` list one argument per line (the signature had been split inside
`mcmc.scheme = c(100, 1000,\n 1000)`); long calls (moves, `.testsMcmcabn()`, output list) are
broken after commas; `plot()` builds the ggplot objects one layer per line; long `stop()` /
`warning()` messages are split into several strings with the same text; the 5 x 5 parameter
matrices of the tests are written one row per line (`byrow = T`). Removed: the commented-out
`## start zero matrix ...` line (both samplers) and a commented-out ggplot layer, and in the
tests two `dists <- list(...)` definitions unused since 7.g. **Checks.** Same tokens as before
(adjacent string pieces counted as one string; tests: apart from the two removed definitions);
lintr `line_length_linter(100)`: no lint in `R/` and `tests/`; the styler rules of 6.a-6.f change
nothing; tests pass (`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 2098 ]`); `R CMD build` (with vignettes)
and `R CMD check`: Status OK.

## 8. Release 1.0.0 (stage 4, after tag `stage3-abn-names`)

The package moves to <https://github.com/furrer-lab/mcmcabn>.

### 8.a Authors and maintainer

**Change.** `DESCRIPTION`: Reinhard Furrer is maintainer again (`aut`, `cre`); Gilles Kratzer
stays `aut`; Annina Cincera becomes `ctb` (was `cre`); new contributors Georg R. Spinner and
Lea Bührer (`ctb`, with email and ORCID). The `Maintainer:` field is dropped (derived from
`Authors@R`). **Checks.** `Authors@R` parses (`utils::person`).

### 8.b Links to GitHub, new README

**Issue.** README, the package help page and `index.md` point to the archived CRAN page and to
`www.math.uzh.ch/pages/mcmcabn`; the README still says "15'000 lines of code which are not bug
free", installs Bioconductor 3.8 and ends with an empty "Future implementations" section; the
help page has the garbled name `. mcmcabn .` and refers to the nonexistent `inst/FCV_code`.
**Change.** `URL` and `BugReports` in `DESCRIPTION` point to GitHub (committed with 8.a).
README rewritten: what the package does, moves and priors, installation from GitHub (with
`graph`, `Rgraphviz` and INLA), a short example (cache, `mcmcabn()`, `summary()`, `plot()`,
`query()`), links to the site, NEWS and issues. `index.md` (second home page with CRAN badges and
0.x news) removed: pkgdown uses the README. `man/mcmcabn-package.Rd`: name `mcmcabn-package`,
link to the new site, directory `FCV-analysis`, https links, both authors. **Checks.** The README
example runs (short chain).

### 8.c pkgdown site, built by GitHub Actions

**Issue.** The site in `docs/` (pkgdown 1.x, Bootstrap 3) was committed by hand and published by
GitLab pages (`.gitlab-ci.yml`); it shows version 0.x and old function names.
**Change.** `_pkgdown.yml`: url `https://furrer-lab.github.io/mcmcabn/`, Bootstrap 5, navbar with
"Get started", reference, articles (advanced vignette, link to the validation PDF, which pkgdown
does not render) and news, GitHub link; reference index grouped (sampling, post-processing,
data, package). New workflow `.github/workflows/pkgdown.yaml` (r-lib/actions v2, INLA
repository added) builds the site on each push to master and deploys it to the branch
`gh-pages`. `docs/` is no longer tracked (`.gitignore`), `.gitlab-ci.yml` removed,
`.Rbuildignore` updated (`.github`, `pkgdown`). On GitHub: Settings > Pages > branch `gh-pages`.
**Checks.** `pkgdown::check_pkgdown()`: no problems; home, reference (with examples) and news
build without errors; the articles are built after the data of stage 4 are regenerated.

### 8.d Data regenerated: asia subsample, new data set `sim5`

**Issue.** The shipped caches and samples use all 5000 observations of `asia`. The posterior is
then concentrated on a few DAGs that differ only in the direction of some arcs (Markov
equivalence), so the examples show hardly any of the structural uncertainty that `mcmcabn`
quantifies; the main vignette ends a query with "So essentially zero!". `mcmc_asia.rda` still
held objects of the 0.x sampler (only `data.dist` renamed in 7.e). The synthetic data of the
validation vignette, whose exact posterior is known, were not available to users.
**Change.** `makedata/makedata.R` rewritten (styled, no exploratory code): `asia` and
`dist.asia` unchanged (`data/asia.rda` not rewritten); `abnCache.2par.asia`,
`abnCache.4par.asia` built on a random subsample of 1000 observations (`set.seed(1)`, all
factor levels present), `mcmc.2par.asia`, `mcmc.4par.asia` sampled with the current sampler
(same settings as before). Size chosen after comparing n = 200, 300, 500, 1000: with 1000 the
strong arcs stay certain (Bronchitis - Smoking, Either - Tuberculosis/LungCancer, Dyspnea -
Bronchitis/Either, XRay - Either: probability of the arc in either direction > 0.9) while e.g.
Smoking - LungCancer (0.47), Tuberculosis - LungCancer (0.38), Asia - Tuberculosis (0.14) are
uncertain; the most frequent DAG has 7% of the sample (370 distinct DAGs in 1001; before
23% and 116). New `data/sim5.rda`: `sim5` (75 observations, A, C, D binary, B, E Gaussian),
`dist.sim5`, `dag.sim5`, identical to the data of the validation vignette. Help pages
`abnCache.asia`, `mcmc_asia` (examples now show the arc probabilities), `asia` (5000, not 500,
observations) rewritten, new `sim5`; pkgdown reference index updated. README example uses the
shipped cache (runs without INLA). Main vignette: subsample code, burn-in 1000 (not 10000),
output components `score` and `heating`, numbers inline instead of -11151, text of the last
query. Validation vignette: builds its own cache and sample from all 5000 observations (same
settings and seed as the former shipped objects), so the section on the peaked real-data
posterior is unchanged; checks `identical(dat, sim5)`; re-rendered.
**Checks.** Tests pass (`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 2098 ]`); the README example and the
`sim5` example run; vignettes rendered; `R CMD check`: see the commit.

### 8.e Advanced vignette built and working again

**Issue.** `vignettes/mcmcabn-advanced.Rmd` had no vignette header, so it was never built by
`R CMD build` (the `.Rbuildignore` entry `mcmcabn-advanced.rmd` did not even match the file
name) and its last chunk failed: `abn::compareDag()` requires named adjacency matrices. Its text
claimed that heating 0.5 "approximately doubles" the acceptance rate and that "half of the
posterior distribution is represented by one DAG"; the y-axis of the diversity plot was fixed to
0-100%. `vignettes/mcmcabn.html` was a stale rendering under version control.
**Change.** Vignette header added (`html_vignette`, index entry "Advances with mcmcabn"),
`.Rbuildignore` entry removed; DAGs named after counting them; scores of the top DAGs refitted
on the data of the cache (`abnCache.2par.asia$data.df`) instead of the full `asia`; numbers
inline (acceptance rate 0.34 -> 0.44; most frequent DAG 2.4%, ten most frequent 17%); y-axis
scaled to the data, right margin widened; `vignettes/mcmcabn.html` removed.
**Checks.** Vignette renders; `R CMD build` builds it.

### 8.f Version 1.0.0, NEWS, CITATION

**Change.** `DESCRIPTION`: version 1.0.0 (and "its magnitude" in the description). `NEWS.md`: new
entry 1.0.0 that replaces the unreleased 0.7 entry and lists all changes since 0.6, grouped
into breaking changes (7.c-7.g), sampler correctness, input checks and output, performance (5),
data and documentation (8.d, 8.e, validation vignette), internal (6, 7.a, 7.b); old entries
with level-one headings `# mcmcabn 0.x`, newest first (as pkgdown expects). `inst/CITATION`:
the package entry cites version 1.0.0, 2026, the GitHub URL, maintainer first (was 0.7, 2022
and 2019 in the text version, CRAN URL, stray `}`).
**Checks.** `readCitationFile()` parses; NEWS renders with `pkgdown::build_news()`.

### 8.g Help pages

**Issue.** The help pages had leftover file headers (`% Author ... Last modification`), usage
indented like an old signature, typos ("Soly", "ergotic", "favourise", "DAGS"), wrong or
incomplete statements (`prior.choice` "1 or 2"; `start.dag = NULL` undocumented; `verbose`
"see output"; the heated sampler's temperature formula cut off mid-sentence ("following"); its
`heating` described as "the larger, the more probable to accept any move"; `query()` "the rows
indicated the set of parents" (rows are children); `summary()` "prints" (it returns an object);
`plot()` return value), unstructured `\value` sections, references with wrong authors (Koivisto
2004 without Sood) or old DOI formats, and long repetitive examples (`max.parents = 2` repeated,
which now restricts the cache).
**Change.** `mcmcabn.Rd` and `mcmcabnHeated.Rd` rewritten with common argument texts, sections
"Moves", "Start DAG" and "Structural priors", `\value` as `\item` list of all components,
the temperatures of the heated chains (`beta_j = 1/(1 + heating (j - 1))`), references with
`\doi{}` (Madigan and York 1995 added for MC3), short examples (start DAG, user prior,
restricted `max.parents`, heating; bic with an `mle` cache in `\dontrun`). `query.Rd`: formula
and matrix syntax, `[child, parent]`, an example with a matrix and one with both directions.
`plot.Rd`, `summary.Rd`, `print.Rd`, `print-summary.Rd`: what is plotted, returned and printed.
`mcmcabn-package.Rd`: overview with the vignettes and the website. `dist-asia.Rd`: description
and references. Authors: Gilles Kratzer, Reinhard Furrer. File headers removed.
**Checks.** All pages parse (`R CMD Rd2txt`); `R CMD check` (with the PDF manual): Status OK;
the `\dontrun` bic example runs.

## 9. Second external review of version 1.0.0 (AI-generated)

Review findings that are not bugs (numbering G/C as in BugFixes.md #34).

### 9.a Unit test of the exact transition kernels (G6, G7, G15)

**Issue.** The exactness of the moves (detailed balance of the exact transition kernels, MCMC
frequencies against the exact posterior) is shown in the validation vignette and in
`makedata/validation-constraints.R`, but neither runs with the tests: the test suite checks
implementation details (neighborhoods, scores, constraints) and that runs reach the optimum,
so a change that biases the target would go unnoticed (G15). The reviews ask for exact
detailed-balance tests of REV and MBR with non-uniform priors and temperatures (G6, G7).
**Change.** New test: 3 nodes (all 25 DAGs), complete cache with random local scores; for the
Koivisto prior, a user prior (`prior.lambda = 2`) and heating 0.5 the exact kernels of MC3, REV
and MBR are built from all random choices of the moves (code of the validation vignette, now
with prior and heating); each must be stochastic and satisfy detailed balance with respect to
(score x prior)^heating to 1e-14. To tie the kernels to the functions of the package, `REV()`
and `MBR()` are called from every DAG with 15 seeds; each accepted move must report the
acceptance probability of the kernel for that transition (> 100 such moves).
**Checks.** Passes in about 3 s. Mutations are caught: prior term dropped from the REV
acceptance (290 failures), from the MBR acceptance (8), proposal ratio of MBR multiplied by the
heating (49). Test suite: 3711/3711 pass.

### 9.b Acceptance statistics over all steps (G10, G2.2)

**Issue.** `alpha`, `method` and `rejection` describe only the last move before each returned
DAG; with thinning `k` the moves of the other `k` steps (and of the burn-in) are not recorded,
and `summary()` tabulated this subsample as "accepted/rejected" per move type and as global
acceptance rate. With the default thinning of 1000, 99.9% of the moves are not counted.
**Change.** New output component `moves`: numbers of proposed and accepted moves per type
(MC3, REV, MBR), counted at every step of the burn-in and of the sampling phase
(`[type, c("proposed", "accepted"), c("burnin", "sampling")]`; `mcmcabnHeated()` with a fourth
dimension for the chains). `summary()` reports in `AR` the moves of the sampling phase (of the
cold chain), the types used only; the print method computes the global acceptance rate from
them and says so. Objects of earlier versions (without `moves`) are summarized as before.
`alpha`, `method`, `rejection` unchanged. Help pages (`mcmcabn`, `mcmcabnHeated`, `summary`).
**Checks.** Samples of `mcmcabn()` identical to the previous commit. New tests: counts add up to
the number of steps per phase (and chain), accepted <= proposed, `summary()` uses them, a
single move type keeps its name. Test suite: 3719/3719 pass.

### 9.c Warning when no MC3 moves are proposed (C6)

**Issue.** `prob.rev + prob.mbr = 1` (MC3 probability zero) is accepted silently. REV alone is
not irreducible (it never leaves the empty DAG), and MBR alone mixes extremely slowly on
score-equivalent problems (exact kernels in `makedata/validation-constraints.R`: relaxation time
about 23 600 iterations against 22 for MC3; the review found 55% of an MBR-only sample on a DAG with posterior probability
0.7%). The help page only said that MBR "mixes slowly".
**Change.** `.testsMcmcabn()` warns ("no MC3 moves ... the sample may not represent the
posterior"); not an error, as MBR alone is a valid (if slow) sampler and is used for
validation. Help pages mention the warning. The two tests that run REV or MBR alone expect it
(were `expect_silent()`); the validation vignette hides warnings.
**Checks.** Test suite: 3719/3719 pass.

### 9.d Target distribution with bic, aic and mdl documented (G14)

**Issue.** With `score = "bic"`, `"aic"` or `"mdl"` the sampler targets
`exp(-score/2)` times the structural prior (#19). This is a score-based weighting of the DAGs
(for bic a large-sample approximation of the posterior), not the posterior distribution, but
the help pages of the samplers and of `query()` spoke of posterior probabilities throughout.
**Change.** `score` in `?mcmcabn` and `?mcmcabnHeated`: only `"mlik"` gives the posterior, the
other scores a score-based weighting, which `query()` estimates; `?query` says the same. No
code change. **Checks.** Help pages parse (`R CMD Rd2txt`).

### 9.e `inst/FCV-analysis/FCV-analysis.R` updated and marked as archival (C11)

**Issue.** The script that reproduces Kratzer et al. (2020) calls functions removed in abn 3.0,
which `DESCRIPTION` requires: `plotabn(dag.m = )` (5 calls), `tographviz(dag.m = )` (5),
`fitAbn(dag.m = )` (6). It also builds the input of `query()` as a plain list, which `query()`
rejects since #40, and it relies on the score scale of 0.x (`-bic`).
**Change.** `plotAbn(dag = )`, `toGraphviz(dag = )`, `fitAbn(dag = )`; the query object gets
class `"mcmcabn"`. A note at the top of the script and in its README: archival, written for
mcmcabn 0.x, calls updated but not rerun (more than 40 hours), scores of 1.0.0 on the abn scale
and bic target `exp(-bic/2)`, so numbers differ from the article.
**Checks.** The script parses; argument names checked against abn 3.1.13 (`plotAbn`,
`toGraphviz`, `fitAbn`); the data set `FCV` it loads is in abn. Not run.

### 9.f Shipped samples regenerated

**Issue.** `mcmc.2par.asia` and `mcmc.4par.asia` (`data/mcmc_asia.rda`) were produced before #37
and 9.b: their first element has the placeholder move (`"MC3"`, accepted) and they have no
`moves` component, so `summary()` of the shipped objects showed the old acceptance table.
**Change.** Regenerated with `makedata/makedata.R` (unchanged). **Checks.** All other objects
built by the script (`asia`, `dist.asia`, both caches, `sim5`, `dist.sim5`, `dag.sim5`) are
identical to the shipped ones, as are the DAGs, scores, `heating` and the diagnostics of the
returned DAGs of both samples; only `alpha`, `method`, `rejection` of the first element (now
`NA`) and the new `moves` differ. Only `data/mcmc_asia.rda` is replaced.

### 9.g Packaging: `Rplots.pdf`, `tests/testthat.Rout.save` (C12)

**Issue.** A stray `Rplots.pdf` at the top level (git-ignored, but not in `.Rbuildignore`) ends
up in the tarball when the package is built from the working directory (CRAN NOTE on a
non-standard file); the same holds for a local `mcmcabn.Rcheck/`. `tests/testthat.Rout.save`
was produced under R 4.2.1 and only its PASS line had been kept up to date, so
`R CMD check` reports noisy differences.
**Change.** `.Rbuildignore`: `^Rplots\.pdf$`, `^.*\.Rcheck$`. `tests/testthat.Rout.save`
regenerated as `R CMD check` does it (`R CMD BATCH --vanilla testthat.R`, current R-devel).
**Checks.** `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 3719 ]`.

### 9.h NEWS

**Change.** The 1.0.0 entry of `NEWS.md` (not yet released) lists the changes of BugFixes
#34-#45 and Improvements 9.a-9.g in its sections (breaking changes: `query()` needs an
`mcmcabn` object; sampler correctness; input checks and output; data and documentation).

### 9.i Validation vignette re-rendered

**Issue.** The static validation vignette was rendered before #36 (move type per chain in
`mcmcabnHeated()`), #37 (`NA` diagnostics of the first element; the source now uses
`na.rm = TRUE`) and 9.b (`summary()` from the move counts).
**Change.** Re-rendered (`vignettes/src/mcmcabn-validation.pdf`, copied to `vignettes/`).
**Checks.** Text differences to the previous PDF: the acceptance table of the first run has one
accepted MC3 move less (the former placeholder; rows in the order MC3, REV, MBR); the coupled
runs give TV 0.160 and 0.152 (before 0.158, 0.147) against i.i.d. references 0.068 and 0.070,
max. arc error 0.063 and 0.055: the cold chain still samples the exact posterior; the i.i.d.
reference of the Koivisto run changes in the third digit (0.070 -> 0.069, random draws after
the coupled runs); the inline bound on the arc errors reads 0.06 (was 0.07). All other numbers
unchanged.


## 10. Second iteration of the external AI-generated reviews

Items CB1-CB8 (Claude) and GB1-GB5 (ChatGPT) of the second iteration; triage in the local
`ReviewTriage.md`.

### 10.a Local review notes in the tarball (CB1)

**Issue.** `ReviewTriage.md`, `evalChatGPT.md` and `evalClaude.md` are local, untracked notes,
but `R CMD build` from the working directory puts them into the tarball (NOTE on non-standard
top-level files).
**Change.** `.Rbuildignore`: `^ReviewTriage\.md$`, `^eval.*\.md$`.

### 10.b NEWS.md in the package (CB3)

**Issue.** `.Rbuildignore` contained `^NEWS.md$`, so the changelog (updated in 9.h) was not in
the tarball and `news(package = "mcmcabn")` was empty, although 1.0.0 changes user-visible
behavior.
**Change.** Line removed from `.Rbuildignore`. **Checks.** `NEWS.md` parses with R's NEWS.md
reader (versions 1.0.0, 0.6, ..., 0.1).

### 10.c Unavailable moves counted separately (GB4)

**Issue.** A move for which no valid proposal exists (MC3: no neighbor of the chosen type;
REV: no reversible arc, or no admissible new parent set; MBR: no admissible new parent set)
leaves the chain where it is and was counted as a rejected move, together with the
Metropolis-Hastings rejections. A high rejection rate could thus mean either low acceptance
probabilities or a move that structurally cannot be applied (e.g. REV from sparse DAGs or under
many constraints).
**Change.** `MC3()`, `REV()` and `MBR()` also return `available`; the `moves` array of both
samplers has a third column `"unavailable"` (`[type, c("proposed", "accepted",
"unavailable"), phase(, chain)]`), and `summary()` reports `Accepted`, `Rejected`
(Metropolis-Hastings rejections only) and `Unavailable`; their sum is still the number of
proposed moves, so the global acceptance rate is unchanged. An MBR proposal whose reverse move
cannot return to the current DAG has acceptance probability 0 and stays a rejection.
`data/mcmc_asia.rda`: both samples regenerated from the shipped caches with the call of
`makedata/makedata.R`; all components except `moves` are identical, and `moves` equals the
previous one plus the new column (0 unavailable moves in both runs). Help pages of `mcmcabn()`,
`mcmcabnHeated()` and `summary()` updated.
**Checks.** Seeded DAGs, scores, `alpha`, `swap` and the proposed/accepted counts of both
samplers are identical to the previous commit. New tests: REV from the empty DAG is counted as
unavailable; unavailable <= proposed - accepted; column names of `summary()$AR`.

### 10.d Faster hill climbing for `start.dag = "hc"` (CB5, GB3)

**Issue.** `hillClimbDag()` (#38) evaluated every neighbor by building the whole DAG, updating
the local scores and recomputing the full log posterior and structural prior: about 8 s on a
15-node cache with at most two parents, against 0.3 s for 1000 sampler steps.
**Change.** The log posterior is a sum of per-node terms (local log score + local log prior;
this holds for all three priors), and a move changes one node's term (two for a reversal). The
climber keeps the current terms and, per node, the term after adding or removing each arc
(computed when first needed and recomputed only for the nodes whose parent sets change).
Neighbors are visited in the same order and compared with the same arithmetic, so the result
is unchanged; the search budget (100 restarts, at most 500 steps) is unchanged (decision D11).
**Checks.** Start DAGs identical to the previous commit for both asia caches, a per-node
`max.parents`, the three priors and three seeds (27 cases) and a synthetic 15-node cache. Time:
15 nodes 8.6 s -> 1.6 s, the 27 asia cases 11.4 s -> 4.3 s; 25 nodes 7.1 s (1000 sampler steps
0.6 s).

### 10.e Burn-in advised for a chosen start DAG (CB8)

**Issue.** The first element of `dags` (state after the burn-in) is used by `query()` and
`summary()` (decision D3, kept); without burn-in it is the start DAG itself, e.g. the
hill-climbing optimum, which is not a draw from the posterior.
**Change.** Section "Start DAG" of `mcmcabn()` and `mcmcabnHeated()`: the first element is
described, and a burn-in is advised for `"hc"` and user-defined start DAGs.

### 10.f Returned components in the vignette (CB6)

**Issue.** The list of returned components in `vignettes/mcmcabn.Rmd` did not mention `moves`,
nor the components of `mcmcabnHeated()` (`score.coupled`, `swap`, `swap.acceptance`), and
described `dags`, `alpha`, `method` and `rejection` imprecisely (e.g. "list of sampled DAGs",
nothing on the first element).
**Change.** List updated in line with the help pages, plus a paragraph on the components of
`mcmcabnHeated()`. **Checks.** The vignette renders.

### 10.g FCV script: data loading and DAGs of the stepwise models (CB4)

**Issue.** `inst/FCV-analysis/FCV-analysis.R` (archival, 9.e): (a) `dta <- data("FCV",
package = "abn")` assigns the *name* of the data set (`data()` returns it), so `dists[names(dta)]`
is empty, and `mice_output`, used by all later calls, is never defined (left over from an
imputation step that is not in the script); (b) `plotAbn(..., plot = FALSE)` returns a
`graphNEL` object in abn 3, which `toGraphviz()` rejects ("The DAG definition 'dag' must be in
a matrix").
**Change.** (a) `data("FCV", package = "abn"); dta <- mice_output <- FCV` (the abn data have no
missing values); (b) `createAbnDag(dag = ~..., data.df = mice_output, data.dists =
dists_shame)$dag`. Header note updated. Whether to keep the script is still decision D8.
**Checks.** With abn 3.1.13: the data block gives 15 distributions matching the data, both
DAGs (7 and 3 arcs) are written by `toGraphviz()`, and the first score cache of the loop
(`max.parents = 1`) builds. The rest is not run (more than 40 hours).

### 10.h NEWS

**Change.** The 1.0.0 entry of `NEWS.md` covers BugFixes #46-#50 and Improvements 10.a-10.g.

### 10.i Validation vignette re-rendered

**Issue.** The static validation vignette shows `summary(out)$AR`, which has a third column
since 10.c.
**Change.** Re-rendered (`vignettes/src/mcmcabn-validation.pdf`, copied to `vignettes/`).
**Checks.** The only text difference to the previous PDF is the new column `Unavailable` (all 0)
of that table; all numbers are unchanged.

### 10.j FCV script restored as written for the article (decision D8)

**Decision.** The maintainer keeps `inst/FCV-analysis` as an archive of the article, without
updating the script.
**Change.** `FCV-analysis.R` and `README.md` restored to their state before the 1.0.0 work
(5af1e54^): this undoes 9.e, 10.g and the renames of stage 3 (7.d, 7.e, 7.g) in the script.
The original README text is unchanged; a note below it says that the script is kept as is and
does not run with the current versions of abn and mcmcabn. NEWS updated.

### 10.k Objective and budget of `start.dag = "hc"` documented (decisions D2, D9, D11)

**Decision.** The maintainer keeps the internal hill climber on score plus structural prior
(D2, D9) and its fixed budget (D11): a different start DAG can be computed with abn.
**Change.** Section "Start DAG" of `mcmcabn()` and `mcmcabnHeated()`: the prior is part of the
objective, whereas abn's searches (e.g. `abn::searchHeuristic()`) use the score alone; the
budget (100 restarts, at most 500 steps) is fixed; other start DAGs, e.g. from the score alone,
are computed with abn and given as a matrix. NEWS says the same.

### 10.l Warning in the first line of the FCV script (D8)

**Change.** The only change to the original `FCV-analysis.R` is a new first line,
`warning(...)`, saying that the script was written for mcmcabn 0.x and abn 2.x, does not run
with the current versions, is unchanged and kept for archiving purposes. The README note says
that only this line was added.

### 10.m Vignettes rewritten (maintainer's request)

**Issue.** The introduction was not basic (many arguments, technical foundations, priors,
formula grammar, list of all returned components) and the advanced vignette covered only
heating (not `mcmcabnHeated()`) and the diversity of sampled DAGs.
**Change.** Content agreed with the maintainer. `vignettes/mcmcabn.Rmd`, "Getting started
with mcmcabn": asia, the shipped cache (its construction shown, not run),
`mcmcabn(abnCache.2par.asia, mcmc.scheme = c(1000, 19, 1000))` with all other arguments at
their defaults, `plot()`, `summary()`, `query()` (all arcs, one arc and its direction, a
clearly supported arc, joint arcs, an absent arc), how often the most probable DAG is visited,
practical rules. `vignettes/mcmcabn-advanced.Rmd`, "Advanced use of mcmcabn": target and
score (bic/aic/mdl caveat), the three priors (uniform vs Koivisto, user prior example),
`max.parents` and constraints (restricted 4-parent cache gives the same DAGs as the 2-parent
cache), the moves and the move counts, start DAG (`"hc"` on score + prior, a matrix such as
the most probable DAG), checking a run (second seed, Monte Carlo error from the effective
sample size), annealing within the burn-in, constant heating (tempered target), parallel
tempering with `mcmcabnHeated()` (swap acceptance, `swap`), queries in detail (formula grammar,
backticks, query matrix), landscape of sampled DAGs. Numbers in the text are inline R. The
pkgdown menu, `mcmcabn-package.Rd`, README and NEWS refer to the new titles.
**Checks.** Both vignettes render (about 10 s and 60 s).

### 10.n Default `mcmc.scheme` (maintainer's request)

**Issue.** The default `mcmc.scheme = c(100, 1000, 1000)` of `mcmcabn()` and `mcmcabnHeated()`
runs 101100 steps (per chain) and returns only 100 DAGs; the maintainer asks for at most
20000 steps in total.
**Change.** Default `c(1000, 9, 1000)`: 1000 returned DAGs, 9 discarded steps between two of
them, 1000 burn-in steps, 11000 steps in total. The help pages give the formula for the total
number of steps and call the second entry the number of discarded steps (thinning). NEWS
(breaking change). New test: the default of both samplers has at most 20000 steps.
**To be confirmed.** The values (any default with at most 20000 steps would do).

### 10.o Output of `print()` and `summary()`: steps and what each number is based on (maintainer's request)

**Issue.** The printout gave "Number of burn-in steps", "Number of MCMC steps" (after the
burn-in) and "Thinning", but not the total number of steps, and it did not say which numbers come
from the returned DAGs (scores, effective sample size, autocorrelations) and which from all
steps after the burn-in (move counts, acceptance rate). "Thinning" did not say that these steps
are discarded.
**Change.** `print.mcmcabn()` and `print.summary.mcmcabn()` start with
"Steps (total number of iterations): 11000 (1000 burn-in, 10000 after the burn-in)" and
"Returned DAGs: 1001 (the state after the burn-in, then one every 10 steps: 9 discarded steps in
between)" (per chain and cold chain for `mcmcabnHeated()`). The summary then labels its parts:
"Scores of the 1001 returned DAGs", "Moves of all 10000 steps after the burn-in (not only of
the returned DAGs)" (for objects of earlier versions: "Last move before each returned DAG"),
"From the scores of the returned DAGs: effective sample size, autocorrelations". Help pages
(`mcmcabn()`, `mcmcabnHeated()`, `summary()`, its print method, `mcmc_asia`) and the
`mcmc.scheme` error message say "discarded" instead of "thinned".

### 10.p Vignettes: default scheme, figure size, all former figures, heatmap (maintainer's request)

**Change.** Both vignettes use the new default `mcmc.scheme` (the introduction calls
`mcmcabn(score.cache = abnCache.2par.asia)` and explains the default scheme). Figures:
`fig.width = 7`, `fig.height = 4.5`, `fig.retina = 2`, `out.width = "90%"` instead of a
resolution of 200 dpi, which made them too large in the RStudio viewer. Figures of the former
vignettes restored: the cumulative best score (`plot(samp, max.score = TRUE)`, introduction),
the heating schedule and the trace plot of an annealed run (a run without burn-in, so that the
tempered steps are returned), and the landscape plot of the ten most frequent DAGs (proportion,
score, number of arcs, structural Hamming distance from `abn::compareDag()`). New: the arc
probabilities of `query()` as a heatmap (introduction). The texts on Monte Carlo error give the
ratio inline; the comparison of `mcmcabnHeated()` with `mcmcabn()` (largest difference 0.19 for
the arc between Either and Smoking) is explained as Monte Carlo error: checked with runs of
101000 steps (`mcmcabn()`, two seeds) and 51000 steps (`mcmcabnHeated()`), which agree to
within 0.05 and 0.035.
**Checks.** Both vignettes render (about 10 s and 80 s); figures inspected.

### 10.q `mcmc.scheme[1]` DAGs returned; default `c(1000, 15, 4000)` (maintainer's request)

**Issue.** `mcmc.scheme = c(n, k, b)` returned `n + 1` DAGs: the state at the end of the burn-in
(kept as part of the sample, decision D3) and `n` further DAGs. Asking for 1000 and getting
1001 is confusing. The default of 10.n, `c(1000, 9, 1000)`, has two identical numbers (hard to
tell which is which) and uses only 11000 of the 20000 steps the maintainer allows.
**Change.** (a) Both samplers return exactly `n` DAGs: the state after the burn-in (D3 kept),
then `n - 1` DAGs, each `k + 1` steps after the previous one; total `b + (n - 1)(k + 1)` steps
(`iterations` = `(n - 1)(k + 1)`). For a given seed the returned DAGs are those of before
without the last one (checked for both samplers, including `alpha`, `rejection`, `heating`,
`swap`, `score.coupled`). The count of tempered DAGs in the heating warning now includes the
first one (it was left out, although its power was below one). `n = 1` returns the state after
the burn-in only; `summary()` then has no moves and no effective sample size (it failed).
(b) Default `c(1000, 15, 4000)`: 19984 steps. With a fixed budget, steps beyond what the chain
needs to forget its start are wasted as burn-in, while discarded steps between returned DAGs
lower their autocorrelation; the burn-in of 4000 (20%) is a margin for networks larger than
asia. Help pages (formula for the total number of steps), `data/mcmc_asia.rda` (regenerated:
1000 DAGs, identical to the first 1000 of before), NEWS, tests (lengths, move counts, heating
warning, `n = 1`).

### 10.r Vignettes with the new default scheme, three chains

**Change.** The introduction explains `c(1000, 15, 4000)` (19984 steps); the advanced vignette
uses the default except where a run only demonstrates a call (restricted cache, start from the
most probable DAG: `c(100, 15, 400)`), anneals over the 4000 burn-in steps, and runs
`mcmcabnHeated()` with three chains. The text on Monte Carlo error is adapted (largest
differences now 0.07 between seeds and 0.09 to parallel tempering).
**Checks.** Render times about 10 s and 60 s (`mcmcabnHeated()`, 3 x 19984 steps, about 15 s;
six default runs of `mcmcabn()`, about 5 s each).

### 10.s Validation vignette adapted to `mcmc.scheme[1]` returned DAGs

**Issue.** The validation vignette assumed `n + 1` returned DAGs (it drops the first, the
state after the burn-in, and plots `0:2000` iterations); with 10.q its render failed.
**Change.** It asks for `N + 1` (`N2 + 1`, `2001`) DAGs, so that the same `N` DAGs after the
burn-in are compared; one sentence explains this. Re-rendered and copied to `vignettes/`.
**Checks.** Text differences to the previous PDF: only these calls and the sentence; all numbers
are identical.

### 10.t `plot()`: optional marks of all moves, title, label of the best score (maintainer's request)

**Issue.** The trace plot always marked the returned DAGs whose last move was REV or MBR,
rejected moves included, and split the score density by this last move. With thinning the last
move is one of `thinning + 1` and the split density is essentially arbitrary; MC3 was never
marked. Both plots were titled "Trace plot", and the label of the best score was placed outside
the panel for `mlik` (cut at the top).
**Change.** New argument `mark.moves = FALSE`; with `TRUE` every returned DAG is marked by the
type of its last move (color: MC3, REV, MBR), filled if accepted and open if rejected; only in
the trace plot. The density on the right is that of all scores. `max.score = TRUE` is titled
"Best score so far" (y axis likewise); x axis "Returned DAG". The label of the best score is
placed inside the panel. Help page, vignettes, NEWS. New tests (all variants, an object of an
earlier version, invalid `mark.moves`).
**Checks.** Plots inspected: default, `mark.moves = TRUE`, MC3 only, `max.score = TRUE`, old
`mcmc.2par.asia`.

## 11. Third external review (technical final report on 1.0.0, AI-generated, N1-N4)

### 11.a Test with an abn cache of mixed distributions and a grouping variable (N3)

**Issue.** The tests use caches of binomial or Gaussian nodes without random effects; a cache
that `abn::buildScoreCache()` builds with a multinomial node and `group.var` (random intercept)
was never run through the samplers.
**Change.** New test: nodes binomial, Gaussian, binomial and multinomial (from `sim5`), five
groups, a banned arc, `method = "mle"`, score `bic`, both samplers with REV and MBR moves. It
checks that the grouping variable is no node, that the banned arc and `max.parents` are
respected, that every returned DAG is acyclic, that the reported scores are the sums of the
local scores in the cache (computed independently of the package), and the names of `query()`.
**Checks.** The test passes. With the multinomial node built from `sim5$E`, abn itself fails
("object 'fit' not found"): the binomial fit of `D | F` with random intercept does not converge
(complete separation) and abn does not catch it; the test uses a multinomial node without
empty cells.

## 12. Post-processing of the sample, version 1.1.0 (branch `postprocessing`)

Decisions in `Design.md` (P1-P7). Each entry cites its decision.

### 12.a Score cache with four nodes `abnCache.sim4` (P3, verification)

**Issue.** The post-processing functions are to be checked against exact values from the
enumeration of all DAGs; the shipped asia caches have eight nodes, the validation vignette
builds its caches with abn (needs INLA).
**Change.** New data `abnCache.sim4`: score cache (`mlik`, all parent sets) of the nodes A, B,
C, D of `sim5`, built in `makedata/makedata.R` and saved in `data/sim5.rda`. Help page `sim5`
with an example.
**Checks.** Identical to the four-node sub-cache of the five-node cache of the validation
vignette (32 rows, largest difference of `mlik` 0); `sim5`, `dist.sim5` and `dag.sim5` in
`data/sim5.rda` unchanged (`identical()`).

### 12.b Constraints in the output of the samplers (P3, P7)

**Issue.** The output does not record the banned and retained arcs nor `max.parents`, which
the MPDAGs of the sampled DAGs need (and which document the sample).
**Change.** New components `dag.banned`, `dag.retained` (0/1 integer matrices
`[child, parent]` named by the variables, zero diagonal, zero matrices if the cache has none)
and `max.parents` (integer vector of the maximal numbers of parents used, named by the
variables), for `mcmcabn()` and `mcmcabnHeated()` (shared helper `.constraintsOutput()`).
Help pages. No change of the sampled DAGs (no random numbers involved).
**Checks.** New tests: banned arcs (cache with ones on the diagonal), retained arcs and a
per-node `max.parents`, both samplers.

### 12.c `mpdag()`, `cpdag()` and `moralGraph()` (P2, layer 1)

**Issue.** Summaries of the sample at the level of Markov equivalence classes and of Markov
blankets need the CPDAG/MPDAG and the moral graph of a DAG. `abn::essentialGraph()` is not a
correct CPDAG (Design.md, background).
**Change.** New file `R/graphs.R`, exported: `mpdag(dag, banned = NULL, retained = NULL)`
(v-structures, arcs directed by banned and retained arcs, Meek's rules R1-R4), `cpdag(dag)`
(`mpdag()` without constraints), `moralGraph(dag)`. Input checks (square 0/1 matrix, zero
diagonal, acyclic, `dag` respects the constraints, named constraints matched by name, diagonal
of `banned` ignored as in #51). Help pages `mpdag` (with `cpdag`) and `moralGraph`, pkgdown
reference section "Graphs", NEWS.
**Checks.** New tests: for all 543 DAGs with four nodes, `cpdag()` equals the definition (an
edge is directed iff all DAGs of the class agree on its direction) and `bnlearn::cpdag()`;
`mpdag()` equals the definition for ten random sets of banned and retained arcs; examples
(triangle, v-structure with Meek R1, chain with a retained or banned arc), names and errors;
`moralGraph()` equals `abn::mb()` for every node of the 543 DAGs and is the same for all DAGs
of a class.

### 12.d `posteriorEdges()` (P2, P7, P8)

**Issue.** `query(x)` gives only the probabilities of arcs, which depend on directions the data
cannot determine; scientists ask for the strength or relevance of edges.
**Change.** New file `R/posterior.R`, exported `posteriorEdges(x, type = c("arc", "directed",
"adjacency", "blanket"), max.parents = c("ignore", "flag", "strict"))`: the average over the
sampled DAGs of the arcs, the directed arcs of their MPDAGs (banned and retained arcs of the
sample), the skeleton and the moral graph; each distinct DAG is handled once. `"flag"`
(directed only): attribute `max.parents.split` and a warning when a per-node `max.parents`
excludes some DAGs of the classes of the sample; `"strict"` gives an error (not implemented).
Objects of 1.0.0 (no constraints stored) give an error for `"directed"` only. Internal
`.meekClosure()` (factored out of `mpdag()`) and `.mpdagMembers()` (the DAGs of an MPDAG, by
orienting one undirected edge after the other and closing under Meek's rules). Help page with
the question each type answers; pkgdown, NEWS.
**Checks.** New tests on the 543 DAGs with four nodes: `.mpdagMembers()` gives exactly the DAGs
of the class (also with random banned arcs); on a sample of all DAGs (with and without
constraints) each type equals the average computed independently (blanket by `abn::mb()`,
directed by the definition of the MPDAG), `"arc"` equals `query()`; a run of 20000 steps on
`abnCache.sim4` is within 0.05 of the exact posterior for all types; the flag equals the
proportion computed by enumeration for `max.parents = c(1, 1, 2, 2)` and is 0 (no warning) for
a common `max.parents`; errors.

### 12.e `posteriorFeature()` (P2, P9)

**Issue.** `query(x, formula)` covers only sets of arcs required or excluded; questions such
as "does A influence D (a directed path)?" or "is the arc directed in the MPDAG?" cannot be
asked.
**Change.** Exported `posteriorFeature(x, feature)` in `R/posterior.R`: `feature` a formula or
a matrix (grammar and checks of `query()`, one code path `.featureMasks()` for both; the
formula must be one-sided) or a function of a named DAG returning `TRUE` or `FALSE` (checked).
Each distinct DAG is evaluated once. Help page with examples (arcs, matrix, directed path,
arcs directed in the MPDAG); pkgdown, NEWS.
**Checks.** New tests: equal to `query()` for formulas (several children/parents, `.`,
excluded terms, starting with `-`) and matrices (also named in another order) on the shipped
asia sample; on the sample of all 543 DAGs with four nodes, functions (directed path, spouses
in the Markov blanket, arc directed in the CPDAG) equal the averages computed independently,
a formula equals the corresponding function, repeated DAGs are weighted; errors (return values,
type of `feature`, two-sided formula, no arc, matrix entries and size, object).

### 12.f `posteriorGraphs()` (P2, P7, P10)

**Issue.** The sample is an array of DAGs; its distinct DAGs and their frequencies had to be
computed by hand (as in the advanced vignette), and there was no summary by equivalence class.
**Change.** Exported `posteriorGraphs(x, type = c("dag", "mpdag"), max.parents = c("ignore",
"flag", "strict"))` in `R/posterior.R`: a data.frame ordered by decreasing frequency with
`frequency`, `count`, `first`, and `score`, `arcs` (DAGs) or `n.dags`, `score.min`,
`score.max`, `edges`, `undirected` (classes, MPDAG with the banned and retained arcs of the
sample); attributes `graphs` (array of the graphs) and `type`; `"flag"`: column
`max.parents.split` and a warning; `"strict"`: error. Help page, pkgdown, NEWS.
**Checks.** New tests on the 543 DAGs with four nodes (sample with repetitions, scores a fixed
function of the DAG): DAG counts, order, scores, arcs, first occurrences; classes give the same
partition as the definition (skeleton and v-structures), also with banned arcs, with counts,
numbers of DAGs, score ranges, MPDAGs, edges; a run of 20000 steps on `abnCache.sim4` within
0.03 of the exact class posterior; the flag equals the enumeration for
`max.parents = c(1, 1, 2, 2)` and is `FALSE` for a common `max.parents`; objects of 1.0.0.

### 12.g `query()` removed (P1)

**Issue.** `query()` returned either a matrix or one number under a vague name; it is replaced
by `posteriorEdges()` and `posteriorFeature()` (12.d, 12.e).
**Change.** `R/query.R` and `man/query.Rd` deleted, `query` no longer exported; the internal
`formulaMcmcabn()` (used only by `query()`) removed. `\alias{query}` on the help page of
`posteriorFeature()`, with a section that says what replaces `query()`. Help pages
(`mcmcabn`, `mcmcabnHeated`, package, `sim5`, `mcmc_asia`), README, pkgdown and the
vignettes use the new functions (mechanical replacement; the vignettes are revised later, P6;
inline expressions that became longer than 100 characters are computed in hidden chunks). The
source of the static validation vignette uses the new functions as well; its PDF is re-rendered
with the vignettes (P6). NEWS: section "Breaking changes", development section reordered.
**Checks.** The `query()` tests are converted (`posteriorEdges()` for all arcs,
`posteriorFeature()` for formulas and matrices); the comparison of `posteriorFeature()` with
`query()` (12.e) is replaced by a comparison with the corresponding function features and with
direct averages over the sampled DAGs. Vignettes rebuilt by `R CMD check`.

### 12.h Shipped samples regenerated (P3)

**Issue.** `mcmc.2par.asia` and `mcmc.4par.asia` were created by version 1.0.0: without
`dag.banned`, `dag.retained` and `max.parents`, `posteriorEdges(type = "directed")` and
`posteriorGraphs(type = "mpdag")` fail on them.
**Change.** Both samples recomputed with the calls of `makedata/makedata.R` on the shipped caches
(unchanged), saved in `data/mcmc_asia.rda`. NEWS.
**Checks.** All components of version 1.0.0 are identical (DAGs, scores, diagnostics,
`identical()` component by component); only the three new components are added. New test: the
shipped samples contain the constraints and can be summarized by class.

### 12.i Vignettes (P6)

**Issue.** The vignettes used `query()` (replaced mechanically in 12.g) and did not explain the
new functions, Markov equivalence, CPDAGs and MPDAGs.
**Change.**
* New vignette `mcmcabn-queries` ("Questions to the sample: edges, features and equivalence
  classes") on `abnCache.sim4`: a run of 20000 steps and the exact posterior of the 543 DAGs
  (a helper `exact(f)` gives the exact probability of any property `f`); which DAGs are probable
  (`posteriorGraphs()`); Markov equivalence (Verma and Pearl), CPDAG with figure of the class of
  the data-generating DAG, Meek's rules, MPDAG with banned arcs (propagation in a chain),
  `max.parents` (covered arc reversals), the classes of the sample with their exact
  probabilities; edges (`posteriorEdges()`, all four types, a table per pair, how to read it,
  arc strength versus bootstrap counts and thresholds); features (`posteriorFeature()`:
  formula, matrix, directed path, arcs into a node directed in the MPDAG and why this is not
  the v-structure, conditional probabilities); a run with an exogenous node (banned arcs); other
  scores; summary table. Every claim checked against the render, numbers inline.
* Introduction shortened and motivated: three steps; Smoking-Bronchitis (adjacent in all DAGs,
  direction uncertain); the best DAG of `abn::mostProbable()` (now with `prior.choice = 2`, the
  prior of the sampler; same DAG here) is 8% of the sample and alone in its class, whereas the
  most probable class (3 DAGs) has 16%; pointers to the other vignettes. The second trace plot,
  the arc heatmap and the list of formula examples removed (they are in the query vignette).
* Advanced vignette: "Queries in detail" and "The landscape of sampled DAGs" replaced by a short
  section "Questions to the sample" with `posteriorGraphs()` and a pointer.
* Validation vignette (static PDF): re-rendered with the new functions.
* pkgdown menu, NEWS.
* `posteriorEdges()` no longer sets the attribute `type` (printed with every matrix; Design.md
  P8); test and help page adjusted.

### 12.j Occam's window and cumulative frequency in `posteriorGraphs()` (P11)

**Issue.** `posteriorGraphs()` lists the DAGs or classes by frequency, but does not say which of
them the data cannot distinguish from the best one; abn's scores differ slightly within a class
and between nearly equally good classes. The credible set (rows up to a cumulative frequency)
had to be computed by hand.
**Change.** New argument `window` (log Bayes factor; default `NULL`, all rows) and columns
`log.bf` (log Bayes factor of the best sampled DAG against the DAG or the best DAG of the class;
half the score difference for bic/aic/mdl) and `cumulative` (cumulative frequency over the rows
returned). Help page (details with the scale of Kass and Raftery, 1995, and references), NEWS.
Query vignette: the columns of `posteriorGraphs()` explained (including `first` and
`cumulative`), new section "Which DAGs can the data not tell apart? Occam's window"; the exact
enumeration now keeps the log marginal likelihoods (`log.ml`).
**Checks.** New tests: `cumulative` is the cumulative sum, `log.bf` equals the score
differences for DAGs and classes, the window keeps exactly the rows with `log.bf <= window`
(graphs attribute subset consistently), bic scale, invalid `window`. In the vignette, the windows
1, 3 and 5 of the sample contain all DAGs of these windows among the 543 DAGs (exact).

## 13. Finalization before the move to GitHub (branch `postprocessing`)

### 13.a US English

**Issue.** British and US spelling mixed (neighbour/neighbor, colour, maximise, summarise,
modelling, grey, ...), in help pages, vignettes, NEWS, comments and messages.
**Change.** US English throughout (UZH standard), recorded as `Language: en-US` in DESCRIPTION
(used by spell checkers). Internal `mc3Neighbours()` is `mc3Neighbors()`; ggplot2 arguments
`color`, `scale_color_manual()`, colors `"grayNN"`. No exported name, argument or output
component has a spelling variant, so no aliases are needed. abn's argument `centre` and the
quoted typo "favourise" (8.g) are kept.
**Checks.** Tests pass.

### 13.b Links to the group and the maintainer

**Change.** README: Applied Statistics Group, <https://dm3l.uzh.ch/workgroup/furrer>
(Department of Mathematical Modeling and Machine Learning); pkgdown author link
<https://dm3l.uzh.ch/member/furrer>. Both checked (HTTP 200).

### 13.c Redundancies in the tests

**Issue.** Some tests repeated each other or checked nothing; two tests ran the same long chain.
**Change.** (a) The exact posterior of `abnCache.sim4` and the sample of 20001 DAGs are computed
once for the tests of `posteriorEdges()` and `posteriorGraphs()`. (b) The bnlearn tests of
`mcmcabn()` and `mcmcabnHeated()` (asia, marks) are merged and share their score caches.
(c) Test "posteriorEdges() and posteriorFeature(): formulas and matrices" (gaussian.test)
removed: its comparisons are in the exact four-node and asia tests; its four unique formula
errors moved to the four-node test. (d) Two calls of `REV(verbose = TRUE)` without any
expectation removed (covered by the exact transition kernels). (e) Five unnamed
`expect_error()` calls (one an exact duplicate, two duplicating earlier checks) replaced by
checks of the messages; new check of `prob.rev + prob.mbr > 1`; `mcmc.scheme = c(-1, 0, 0)` in
the loop of invalid schemes. (f) The duplicated "class 'mcmcabn'" checks removed.
The "reaches the optimum" tests (mc3, REV, MBR, asia, marks) are kept: weak, but the only ones
with `simulateAbn()`, Gaussian data and full-size caches.
**Checks.** 38 -> 35 tests, 12550 -> 12542 expectations, all pass; 64 s -> 57 s;
`tests/testthat.Rout.save` updated. `R CMD check` of a clean copy: Status OK after this update.

### 13.d NEWS of versions 0.1-0.6

**Change.** Full sentences, code in backticks, lines of at most 100 characters, DOI of the
article; two lines of 1.0.0 rewrapped.

### 13.e Layout of the validation vignette

**Issue.** Many code lines wrapped; cross-references "Section n" were plain text; links in black.
**Change.** Code and output one font size smaller (`\small`, fvextra); links, URLs and
citations in dark blue; every "Section n" links to its section (section labels `sec-*`).
Re-rendered (`vignettes/mcmcabn-validation.pdf`).

### 13.f Files of the repository

**Issue.** The root holds development notes next to the package files; pkgdown renders every
top-level `.md` as a page; local files (reviews, paper, notes) risk being copied to GitHub.
**Change.** `BugFixes.md`, `Improvements.md` and `Design.md` moved to `dev/` (references in
NEWS and comments updated, `^dev$` in `.Rbuildignore`). `.Rbuildignore` cleaned (stale entries
`README.Rmd`, `.gitlab-ci.yml`, `model.bug`, `pkgdown` removed, patterns anchored). Untracked
leftovers `makedata/mcmc-4pat-asia.Rd`, `makedata/mcmc-out-asia.Rd` (superseded by
`man/mcmc_asia.Rd`) and `makedata/makedata.R~` deleted. The local-only files are listed in
`LocalOnly.txt` (itself local, as are the reviews, `paper/` and `CLAUDE.md`, all in
`.git/info/exclude`).
The rendered copy `vignettes/src/mcmcabn-validation.pdf` is no longer tracked (duplicate of the
shipped `vignettes/mcmcabn-validation.pdf`; local only).

### 13.g Wording of the vignettes

**Issue.** The introduction asked "Does smoking cause bronchitis?" and the query vignette "Does
A influence D? In a causal reading ...", although the sampler makes no causal claim; in the
query vignette the helper `exact()`, the objects `dags` and `post`, the property "is this DAG",
the columns of the edge table and the function `path()` were not explained enough; in the
advanced vignette the percentage of returned DAGs that came from an exchange (22%) could not be
related to the swap acceptances shown.
**Change.** Introduction: "Are smoking and bronchitis directly linked, and in which direction
does the arc point?" and a remark that an arc is not by itself a causal statement. Query
vignette: usage of `exact()` with an example, `dags` and `post` marked as the two objects of the
exact answers, the property "equal to G" explained, the columns of the edge table listed, the
question "Is D a descendant of A?" and a comment explaining `path()`. Advanced vignette: what
`swap` records (the exchange in the step before the returned DAG involved the cold chain and was
accepted) and its expected value from the acceptances of the pairs 1-2 and 1-3 (21%, observed
22%).
**Checks.** The three vignettes render; the inline values read correctly.

### 13.h Statement of the use of generative AI

**Issue.** The contribution of the AI coding assistant Claude was visible only in the
`Co-Authored-By` trailers of the commits and in three different wordings of the vignette
bylines; the development notes called AI-generated reviews "external reviews" without saying so.
**Change.** README: new section "Development" (developed with Claude, Anthropic; every change
reviewed by the maintainer, who is responsible for the package; the external reviews generated
with ChatGPT by Georg Spinner and by the maintainer, and with Claude by the maintainer). NEWS 1.0.0: one sentence.
`?mcmcabn-package`: section "Development" (the README is not part of the built package).
Vignette bylines in one form ("...; written with the assistance of Claude (Anthropic)"); the
validation vignette re-rendered. `BugFixes.md`: section "How these changes were made" (the two
ways of working, the AI-generated reviews, the maintainer's review and approval of
2026-11-22); the reviews are called "external AI-generated" throughout `dev/`. Claude is not
listed in `Authors@R`: it cannot take responsibility for the package.

### 13.i Findings of win-builder (R-devel), CITATION, branch main

**Issue.** win-builder (R-devel, 2026-12-23): 2 WARNINGs, 1 NOTE. (a) "Please use permanent DOI
markup" for the dl.acm.org link of Koivisto and Sood (2004); "pre" flagged as misspelled.
(b) The shipped validation PDF could be compacted from 522 KB to 225 KB. (c) The test output
differs from `tests/testthat.Rout.save`: without INLA five abn-based tests are skipped, and
`abn::mostProbable()` prints progress messages. Not fixable here: abn is not on CRAN (archived),
and the pkgdown site gives 404 until it is deployed. `inst/CITATION` still gave version 1.0.0.
**Change.** (a) DESCRIPTION links the JMLR page of Koivisto and Sood (2004) (the 10.5555
"DOI" is an ACM placeholder, not a registered DOI); "precomputed" in DESCRIPTION, README and
`?abnCache.asia`. (b) `vignettes/mcmcabn-validation.pdf` compacted with
`tools::compactPDF(gs_quality = "ebook")` (522 KB -> 236 KB, vector figures, no visible change);
the command is in the header comment of the Rmd. (c) `tests/testthat.Rout.save` removed: with
testthat a failing test already fails the check, and the saved output can only agree on a
system with INLA; for the same reason no `tests/Examples/mcmcabn-Ex.Rout.save`. CITATION:
version 1.1.0. `_pkgdown.yml`: the link to the validation PDF points to branch `main` (the
repository moves to GitHub with branch `main`).
**Checks.** Clean build and `R CMD check`.

### 13.j Installing abn from GitHub

**Issue.** abn is archived on CRAN: the pkgdown workflow on GitHub stopped with "Can't install
dependency abn (>= 3.0.0)", and `remotes::install_github("furrer-lab/mcmcabn")` as given in the
README fails for the same reason.
**Change.** DESCRIPTION: `Remotes: furrer-lab/abn` (used by remotes, pak and the workflow; abn
3.1.13, as tested locally). README: abn comes from GitHub and needs JAGS.
**Checks.** Clean build and `R CMD check`; pkgdown workflow on GitHub.

### 13.k License file, contributing guide, GitHub settings

**Issue.** GitHub detected no license (R packages declare `License: GPL-3` only in
DESCRIPTION) and the repository had no contributing guide. The pkgdown workflow ran on every
push, pull request and release, and rendered the source of the static validation vignette as
an article (6 of 8 minutes); rjags 5 does not build against the JAGS 4.3 of Ubuntu.
**Change.** `LICENSE.md` (GPL-3 text, as in abn) and `CONTRIBUTING.md` (modeled on abn's:
issues, pull requests, setup with INLA, conventions, `dev/` notes, testing, validation
vignette, releases, use of generative AI), both in `.Rbuildignore`. Workflow: runs only on
pushes to `main` that change files shown on the site (or by hand), skips `vignettes/src`,
deploys with `clean: true`, installs rjags 4-18, `actions/checkout@v5`. Repository: description,
website and topics set, GitHub Pages from `gh-pages`. Tag `v1.1.0` moved to this commit.
**Checks.** Clean build and `R CMD check`; pkgdown workflow on GitHub.
