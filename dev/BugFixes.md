# Bug fixes (branch `bugfix-sampler`)

Each entry: the bug, why it is a bug, and the fix.

## How these changes were made

The changes in `BugFixes.md`, `Improvements.md` and `Design.md` were made with the AI coding
assistant Claude (Anthropic, used through Claude Code), in one of two ways: (1) a single task
discussed with the maintainer, implemented, approved and committed; or (2) a list of tasks
discussed and approved by the maintainer, implemented and refined, and committed in quick
succession after the maintainer had reviewed the diffs. Commits made with AI assistance carry a
`Co-Authored-By` trailer. Many of the bugs came up in the discussions between the maintainer and
Claude during this work; others were found by the external reviews below.

The external reviews cited here were generated with AI, outside the development sessions:

* "mcmcabn: Offene Befunde nach den Bugfixes" (2026-11-16, version 0.7, findings A1-A9) and
  "mcmcabn 1.0.0 - Bewertung der revidierten Sampling-Implementierung", the technical final
  report (2026-11-25, findings N1-N4): done by Georg Spinner with ChatGPT (OpenAI);
* the static audit of version 1.0.0 (G1-G15): done by the maintainer with ChatGPT (OpenAI);
* the review of version 1.0.0 with exact posterior checks (C1-C16): done by the maintainer with
  Claude (web version, outside Claude Code).

The responses to G and C (BugFixes #34-#50, Improvements 9-10) were made in the second way; the
maintainer reviewed the diffs, settled the open questions D1-D11 and approved publication on
2026-11-22.

## Overview

| # | Area | Bug | Fix |
|---|------|-----|-----|
| 1 | `.tests.mcmcabn()` (`R/mcmcabn-utiles.R`) | Checks `prob.rev > 1 && prob.rev < 0` (same for `prob.mbr`) can never be TRUE; `heating = 0` is accepted. | Use `||`; require scalar numerics; add `prob.rev + prob.mbr <= 1`; require `heating > 0`. |
| 2 | `range01()` (`R/mcmcabn-utiles.R`) | Tied candidate scores give weights `0,0` or `NaN`, so `sample()` errors in REV/MBR. | Return uniform weights when all values are tied. |
| 3 | `formula.mcmcabn()` (`R/mcmcabn-utiles.R`) | Variables located with `grep()`: partial/regex match, so `~X\|Z` also sets `XRay <- Z`. | Exact lookup with `match()`. |
| 4 | `query()` matrix interface (`R/query.R`) | Matrix queries always fail (`object 'm.1' not found`); the argument-type check can never fire. | Compute support directly from the 1/-1 mask via new `.query.support()`; fix the check; validate matrix. |
| 5 | `query()` formula with `-` terms (`R/query.R`) | Excluded arcs (`- child\|parent`) are counted as *required*; `+` terms after a `-` become excluded; `~ -a\|b` errors. | Parse signed terms individually and use `.query.support()` with present/absent masks. |
| 6 | `summary.mcmcabn()` (`R/summary-mcmcabn.R`) | `lag.max` ignored in `acf()` (error for any value other than 10); acceptance table breaks if all moves were accepted (or all rejected). | Pass `lag.max` to `acf()`; tabulate rejection as a factor with both levels. |
| 7 | `plot.mcmcabn()` (`R/plot-mcmcabn.R`) | Uses deprecated `aes_string()`; max-score label is a `geom_text()` with constant aesthetics, drawn once per sample (1001x) and clipped. | Use `aes()` with `.data`, `annotate()` for the label (left-aligned), `cummax()`. |
| 8 | `MC3()` reversal (`R/mc3.R`) | Arc reversal requires `retain[a,b]` to be TRUE, i.e. only *retained* arcs may be reversed; without constraints MC3 never proposes a reversal. | `retain[a,b] != 1`. |
| 9 | `CoupledHeatedmcmcabn()` swap (`R/mcmc-heated.R`) | Swap acceptance has the sign of the score difference inverted (and overflows to NaN); in burn-in the 'swap' copies one chain over the other. | `min(1, exp((beta1 - beta2)(s2 - s1)))` on log scale in `.swap.alpha()`; real exchange in burn-in. |
| 10 | `MC3()` acceptance (`R/mc3.R`) | `alpha = min(1, exp((s' - s) * n.G/n.G' * prior'/prior))`: proposal and prior ratios multiply the log-score difference inside `exp()`; prior computed as an underflowing product; heating applied to the proposal ratio too. | `log alpha = heating * (dlogscore + dlogprior) + log(n.G/n.G')`; new `log.prior.dag()`. |
| 11 | `MC3()` proposal ratio (`R/mc3.R`) | `n.Gprime` counts neighbors of G' of the *same* move type (removal after removal, addition after addition, built partly from G and ignoring constraints) instead of the reverse move; the move-type probabilities are ignored. | Shared helpers `mc3.move.types()` / `mc3.neighbors()`; Hastings ratio from the reverse move type. |
| 12 | `REV()` (`R/REV.R`) | Acceptance `exp((s' - s) * N/N~)` is not the Metropolis-Hastings ratio of the move (proposal probabilities of the sampled parent sets ignored, ratio in the exponent); structural prior ignored; new parent sets sampled with ad-hoc linear weights. | Rewritten after Grzegorczyk & Husmeier (2008): parent sets drawn proportional to the tempered local posterior, exact forward/reverse proposal probabilities, prior included. |
| 13 | `MBR()` (`R/MBR.R`) | Co-parents are deleted but never resampled (loop result discarded, loop over wrong indices); parents of *all descendants* deleted; new parent set of i must be a superset of the old one; acceptance not the MH ratio; prior ignored; latent crashes. | Rewritten after Su & Borsuk (2016) with exact forward/reverse proposal probabilities and prior. |
| 14 | Dead code (`R/mcmcabn-utiles.R`) | `range01()`, `exponent()`, `descendents()`, `is.integer0()` no longer used after #10-#13. | Removed. |
| 15 | `.tests.mcmcabn()` for `CoupledHeatedmcmcabn()` | Regression from #1: `heating = 0` rejected, but for the coupled sampler 0 is valid (no tempering) and used in `?CoupledHeatedmcmcabn`; negative values were never caught there. | Check depends on the caller: `> 0` for `mcmcabn()`, `>= 0` for `CoupledHeatedmcmcabn()`. |
| 16 | Heating schedule in `mcmcabn()` (`R/mcmc.R`) | For non-integer `heating > 1` with burn-in, the inverse temperature overshoots and stays at 2 or 2.5 for the whole run (sampling posterior^2); docs describe the schedule as 'exponential' and 'linear' inconsistently. | Single schedule `1/max(1, heating - t + 1)` over burn-in + returned steps; docs aligned. |
| 17 | `data/mcmc_asia.rda` | `mcmc.2par.asia` / `mcmc.4par.asia` were produced by the biased sampler and are used in all examples and vignettes. | Regenerated with the corrected sampler (same settings and seed as `makedata/makedata.R`); score caches unchanged. |
| 18 | Release metadata | Version/NEWS not updated; `inst/CITATION` still cites version 0.5. | Version 0.7, NEWS entry, CITATION updated. |
| 19 | `score = "bic"/"aic"/"mdl"` (`R/mcmc.R`, `R/mcmc-heated.R`) | abn stores these on the deviance scale (-2 log L + penalty), but the sampler used `-score` as log target, i.e. sampled the *squared* approximate posterior. | Log target `-score/2`; reported scores unchanged (`-score`); documented. |
| 20 | Examples / vignette (`man/query.Rd`, `vignettes/mcmcabn.Rmd`) | `data("mcmc_run_asia")` refers to a non-existent data set (file is `mcmc_asia.rda`) and warns; objects only appear because of LazyData. | `data("mcmc_asia")`; old help aliases kept. |
| 21 | `CoupledHeatedmcmcabn()` swap (`R/mcmc-heated.R`) | Swap acceptance uses only the log scores, although each chain targets the tempered *posterior* (score + structural prior); wrong for `prior.choice = 2` (default) and `3`. | Swap on the log posterior via new `.chain.log.post()`. |
| 22 | `max.parents` (`R/mcmcabn-utiles.R`, `R/mc3.R`, `R/mcmc.R`, `R/mcmc-heated.R`) | Check against the cache is off by one and one-sided: a larger `max.parents` makes MC3 propose parent sets missing from the cache (score `+Inf`, chain stuck); a smaller one breaks the MC3 Hastings ratio (REV/MBR draw larger sets from the cache). Per-node values (abn) not supported. | `max.parents` as scalar, per-node vector or list (default `NULL` = from cache), must equal the cache's values; per-node limits in MC3 and the random start. |
| 23 | `.tests.mcmcabn()` start DAG (`R/mcmcabn-utiles.R`) | Acyclicity check `is.null(topoSortMAT(start.dag))` never fires for a cyclic named matrix (`character(0)`, not `NULL`); cyclic graphs are then sampled and returned. | Explicit check with new helper `is.acyclic()`; names and both dimensions checked explicitly. |
| 24 | Start DAG (`R/mcmc.R`, `R/mcmc-heated.R`, `R/mcmcabn-utiles.R`) | Random start adds the retained arcs after drawing a random DAG: cycles and too many parents; a user `start.dag` is not checked against the cache (banned/retained arcs). Parent sets not in the cache get score `+Inf` and the chain never leaves. | Random start in a random topological order of the retained arcs (shared helper `random.start.dag()`); `.check.start.support()` stops if a parent set of the start DAG is not in the cache. |
| 25 | `start.dag = "hc"` (`R/mcmc.R`, `R/mcmc-heated.R`) | For bic/aic/mdl, `abn::searchHeuristic()` returns the scores on the abn scale (smaller is better), but the start DAG is chosen with `which.max()`: the *worst* of the 100 hill-climbing results. | `which.min()` for bic/aic/mdl, `which.max()` for mlik. |
| 26 | User prior checks (`R/mcmcabn-utiles.R`) | `prior.choice = 3` without `prior.dag` fails with "invalid argument to unary operator"; a non-square `prior.dag` with "non-conformable arrays"; a `data.frame` `prior.dag` is silently ignored (Koivisto prior used); entries outside [0, 1] and negative `prior.lambda` accepted. | Explicit checks with clear messages in `.tests.mcmcabn()`. |
| 27 | Reported `alpha` / `heating` (`R/mcmc-heated.R`, `R/mcmc.R`) | `CoupledHeatedmcmcabn()` returns the *swap* acceptance probability as `alpha` while `rejection`/`method` refer to the cold chain's move ("rejected" with `alpha = 1`); `mcmcabn()` reports for the first returned DAG the temperature of step 1 instead of the last burn-in step. | `alpha` of the cold chain's move; `heating[1]` after burn-in. Samples unchanged. |
| 28 | `query()` formula (`R/mcmcabn-utiles.R`, `R/query.R`) | Terms without `\|` are silently ignored (`~LungCancer\|Smoking + Asia` = `~LungCancer\|Smoking`); a formula without any arc returns 0 (`~LungCancer`, `~A\|A`) or 1 (`~ -Asia`). | Error for terms that are not `child\|parent` and for formulas without arcs. |
| 29 | Names of user matrices (`R/mcmcabn-utiles.R`, `R/mcmc.R`, `R/mcmc-heated.R`, `R/query.R`) | The names of a (required to be named) `start.dag`, of `prior.dag` and of a query matrix are ignored: the matrices are read by position, so a permuted named matrix puts arcs/beliefs on the wrong variables. | Named matrices are matched to `names(data.dists)` and reordered (new `.match.names()`); wrong names are an error; unnamed matrices positional as before. |
| 30 | `data.dists` vs. cache (`R/mcmcabn-utiles.R`) | The order of `data.dists` is not checked against the cache; nodes are identified by position, so `data.dists` in another order mislabels all output (e.g. `query()`). | Names and order of `data.dists` must equal those stored in the cache. |
| 31 | Input checks: `score`, `mcmc.scheme`, `start.dag` (`R/mcmcabn-utiles.R`, `R/mcmc.R`, `R/mcmc-heated.R`) | A score not in the cache, `mcmc.scheme` with 0 returned DAGs, and an unknown `start.dag` string or a data.frame fail with internal errors; non-integer `mcmc.scheme` is silently truncated. | Explicit checks with clear messages. |
| 32 | `score.dag()`, `n.chains` (`R/mcmcabn-utiles.R`, `R/mcmc-heated.R`) | A parent set missing from the cache still gets score `+Inf` (absorbing state) if the cache is incomplete; `n.chains` only checked with `< 2` (2.5, `NA`, vectors pass). | Error for a missing parent set; `n.chains` must be a single whole number >= 2. |
| 33 | Non-finite scores in the cache (`R/mcmc.R`, `R/mcmc-heated.R`) | `NA`, `NaN` or `±Inf` local scores (e.g. failed fits) give `NA`/`±Inf` DAG scores in MC3 (reported silently) and crash REV/MBR ("NA in probability vector"). | Error at the start listing the number of non-finite scores and their nodes. |
| 34 | Heating schedule after burn-in (`R/mcmc.R`) | For `heating > 1` the step counter advances once per returned DAG instead of once per step in the sampling phase: with thinning the temperature decreases `thinning + 1` times too slowly, tempered DAGs are returned without notice. | Count every step; warning if returned DAGs are tempered. |
| 35 | Diagnostics after a swap (`R/mcmc-heated.R`) | `method` is exchanged with the states in a swap, `alpha`/`rejection` are not; a cold-chain DAG that changed by a swap is reported as a rejected move, without any indication. | Only states are exchanged; new output `swap` marks returned DAGs obtained by a swap. |
| 36 | Move type per chain (`R/mcmc-heated.R`) | In burn-in each chain draws its move type, after burn-in all chains share one draw; undocumented, and inconsistent between the phases. | One draw per chain in both phases (confirmed, D1). |
| 37 | First element of the output (`R/mcmc.R`, `R/mcmc-heated.R`, `R/summary-mcmcabn.R`) | The state after burn-in gets placeholder diagnostics `"MC3"`, `alpha = 0`, accepted: `summary()` counts a move that never happened; help pages call it the start DAG. | Diagnostics `NA` for this element, not counted; docs describe it correctly. |
| 38 | `start.dag = "hc"` (`R/mcmc.R`, `R/mcmc-heated.R`, `R/mcmcabn-utiles.R`) | `abn::searchHeuristic()` ignores the banned/retained arcs and per-node `max.parents` (the `dag.retained = NULL`, `dag.banned = NULL` arguments are swallowed by `...`): its DAG is outside the cache and the run stops. | Internal hill climber with the MC3 moves of the sampler (confirmed, D2, D9). |
| 39 | `query()` formula parser (`R/mcmcabn-utiles.R`) | Names containing `.`, `+`, `\|` or `:` are rewritten with `_` in names and formula: `x.1` and `x_1` clash, `~ y\|x.1` returns the support of `y\|x_1`. | Formula split into tokens matched exactly to the names. |
| 40 | Input checks (`R/mcmcabn-utiles.R`, `R/mcmc.R`, `R/mcmc-heated.R`, `R/query.R`) | `heating = Inf` accepted (power 0: the prior is sampled); `NA` in `heating`, `prob.rev`, `prob.mbr`, `verbose`, vectors for `prior.choice`/`score`, a character `seed`, `query(NULL)` give internal errors; a `start.dag` with entries 2 or a self-loop is silently changed. | Single finite numbers required; `start.dag` must be 0/1 with zero diagonal; `query()` needs an `mcmcabn` object. |
| 41 | Single node (`R/mcmcabn-utiles.R`, `R/mcmc-heated.R`) | `1:(n.var - 1)` is `c(1, 0)` and 1 x 1 matrices drop to scalars: a one-node cache fails in the random start and in the coupled sampler. | `seq_len()`, `drop = FALSE`, explicit matrices. |
| 42 | Consistency of the score cache (`R/mcmcabn-utiles.R`) | MC3 needs every admissible parent set in the cache, REV/MBR draw from the cache rows without checking them: a cache with missing, duplicated or inadmissible parent sets (banned arc, self-parent, too many parents) gives an error mid-run, a different model space per move, or an arbitrary one of two scores. | Checked at the start: format, admissibility, uniqueness and completeness of the parent sets. |
| 43 | Tests without bnlearn (`tests/testthat/test.R`) | `data(asia, package = "bnlearn")` etc. at the top level, although bnlearn is only suggested: `R CMD check` without suggested packages fails. | Data loaded only if available; tests using them skipped otherwise. |
| 44 | Colors in `plot()` (`R/plot-mcmcabn.R`) | Unnamed manual colors are assigned to the move types present, in alphabetical order: REV is yellow without MBR moves and blue with them. | Named colors per move type; points only drawn if there are REV/MBR moves. |
| 45 | Vignettes (`vignettes/mcmcabn.Rmd`, `vignettes/mcmcabn-advanced.Rmd`) | The user prior matrix is described transposed (rows parents, columns children), as is the query matrix; an "Ellis prior" that does not exist; `prior.choice = 1` described as "all cardinalities equally likely"; query matrix "should not be named"; Markov blanket queries claimed; typo "Flate". | Text aligned with the code and help pages; example of a user prior. |

## 1. Input validation in `.tests.mcmcabn()`

**Bug.** `if (is.numeric(prob.rev) && prob.rev > 1 && prob.rev < 0) stop(...)` (identical for
`prob.mbr`) and `if (heating < 0 | !is.numeric(heating)) stop(...)`.

**Why it is a bug.** A number cannot be simultaneously larger than 1 and smaller than 0, so the
probability checks never trigger. `prob.rev = 1.5` passes and only fails later inside `sample()`
with an obscure "negative probability" error (since `prob.mc3 = 1 - prob.rev - prob.mbr < 0`);
`prob.rev + prob.mbr > 1` is never detected. `heating = 0` passes the check, after which the
acceptance probability is raised to the power 0, i.e. equals 1: every proposal is accepted and
the sampler silently degenerates into a random walk over DAGs.

**Fix.** Stop if the value is not a numeric scalar *or* outside [0, 1]; additionally stop if
`prob.rev + prob.mbr > 1`; require `heating` to be a numeric scalar `> 0` (type checked first).

## 2. Degenerate weights in `range01()`

**Bug.** `range01()` rescales the candidate parent-set scores to weights for `sample()` in REV
and MBR. For two candidates it returns `x - min(x)`, for more `(x - min(x)) / (max(x) - min(x))`.

**Why it is a bug.** When all candidate scores are tied, the two-candidate branch returns
`c(0, 0)` (`sample()` fails with "too few positive probabilities") and the general branch
divides 0 by 0 and returns `NaN` (`sample()` fails with "NA in probability vector"). Ties
occur e.g. with equivalent parent sets or rounded/user-supplied scores, and abort the whole run.

**Fix.** If the range is zero (or not finite), return uniform weights; otherwise return
`(x - min(x)) / (max(x) - min(x))` for every length (the 2-candidate case is just a rescaling
of the old weights, so the sampled distribution is unchanged). Whether these linear weights
are the right proposal at all is addressed later together with the REV/MBR acceptance ratios.

## 3. Partial name matching in the query formula parser

**Bug.** `formula.mcmcabn()` (used by `query()`) fills the query matrix with
`out[grep(child, name), grep(parent, name)] <- 1`.

**Why it is a bug.** `grep()` does regular-expression *substring* matching, so a variable
name that is contained in another one selects both. With variables `X`, `XRay`, `Z`, the query
`~ X|Z` marks both `X <- Z` and `XRay <- Z`, and `query()` then returns the probability of a
different (larger) set of arcs than requested. Names containing regex metacharacters can
match arbitrary other names as well.

**Fix.** Use exact lookup `match(child, name)` / `match(parent, name)`. The tokens have already
been validated against `name` earlier in the function, so `match()` always finds them.

## 4. `query()` with an adjacency matrix, and its argument check

**Bug.** (a) The matrix branch of `query()` builds
`matrix(mcmcabn$dags[prob.1], ncol = sum(m.1), byrow = TRUE)`, but `m.1` and `m.2` only exist
in the formula branch. (b) The argument check is
`if (!(!is.matrix(formula) || !is.null(formula) || !inherits(formula, "formula"))) stop(...)`.

**Why it is a bug.** (a) Every documented matrix query stops with `object 'm.1' not found`;
the interface has never worked. Even with the right counts, a matrix without `-1` entries
would give an empty `res.2` and hence a support of 0. (b) The condition is TRUE only if the
argument is simultaneously a matrix, `NULL` and a formula, which is impossible: e.g.
`query(x, "LungCancer|Smoking")` silently returns `NULL` instead of an error.

**Fix.** (a) New internal helper `.query.support(mcmcabn, present, absent)` returning the
proportion of sampled DAGs that contain all `present` arcs and none of the `absent` arcs; the
matrix branch calls it with `formula == 1` / `formula == -1` (as documented: 1 = requested
arc, -1 = excluded arc). The matrix dimension and entries are validated. (b) Stop unless the
argument is `NULL`, a matrix or a formula. Verified on `mcmc.2par.asia` against a brute-force
count over `x$dags`.

## 5. Excluded arcs in `query()` formulas

**Bug.** For formulas containing `-`, `query()` (a) builds `res.2` as the product of the
indicators of the *excluded* arcs, i.e. their presence, (b) rewrites the right-hand side as
`first - rest` and turns everything after the first `-` into one excluded group, and (c)
builds `~` + the part before the first `-` as a formula.

**Why it is a bug.** The documentation states that `- child|parent` *excludes* DAGs containing
that arc. (a) Instead, the excluded arcs are required to be present: the documented example
`~LungCancer|Smoking + Bronchitis|Smoking - Tuberculosis|Smoking - XRay|Bronchitis` on
`mcmc.2par.asia` returns 0.0020 (= probability that all four arcs are present) instead of
0.2168. (b) In `~a|b - c|d + e|f` the requested arc `e|f` is silently treated as excluded.
(c) The documented form `~ -node1|parent1` fails with a parse error since the left part is empty.

**Fix.** Split the right-hand side into signed terms, build one matrix for the requested and
one for the excluded terms (an empty set gives a zero matrix), and compute the support with
`.query.support(present = requested, absent = excluded)`. Verified against brute-force counts
for the documented example, a negative-only query, mixed `+`/`-` order and a positive query.

## 6. `summary.mcmcabn()`: `lag.max` and acceptance table

**Bug.** (a) `acf(object$scores, lag.max = 10, ...)` is hard-coded while the result matrix has
`ncol = lag.max + 1`. (b) The acceptance table is
`matrix(table(object$method, object$rejection), ncol = 2, dimnames = list(methods, c("Accepted", "Rejected")))`.

**Why it is a bug.** (a) The documented `lag.max` argument has no effect on the computation,
and any value other than 10 errors ("length of 'dimnames' [2] not equal to array extent").
(b) If `rejection` takes only one value (all moves accepted, e.g. with strong heating, or all
rejected), the table has a single column; `matrix(..., ncol = 2)` then recycles/reshapes the
counts and errors or mislabels them.

**Fix.** (a) Call `acf()` once with the user's `lag.max` and size the matrix from its result.
(b) Tabulate `factor(rejection, levels = c(0, 1))` so both columns always exist.

## 7. `plot.mcmcabn()` with current ggplot2

**Bug.** The trace plot uses `aes_string()` and draws the maximum-score label with
`geom_text(aes(0, max.score., label = ...))` on the full data set.

**Why it is a bug.** `aes_string()` is deprecated since ggplot2 3.0.0 and emits a deprecation
warning on every call (ggplot2 4.0.3 here), on the path to removal. The label layer has
constant aesthetics but inherits the 1001-row data, so the same text is drawn 1001 times on
top of itself (ggplot2 warns "All aesthetics have length 1, but the data has 1001 rows"); it
is also centered on x = 0, so its left part is cut off.

**Fix.** Use `aes()` with the `.data` pronoun, `annotate("text", ..., hjust = 0)` for the
label (one row, left-aligned) and `cummax()` instead of the explicit running-maximum loop.
Checked that both plot variants render without warnings.

## 8. MC3 arc reversal test inverted

**Bug.** The reversal neighborhood in `MC3()` is built with
`if ((dag.tmp[a, b] == 1 & sum(dag.tmp[b, ]) <= (max.parents - 1)) && retain[a,b] && ban[b,a] != 1)`.

**Why it is a bug.** `retain[a, b]` is TRUE exactly for arcs that must be *kept*; the removal
move correctly uses `retain[a, b] != 1`. As written, only retained arcs may be reversed (which
violates the constraint) and, in the default unconstrained case (`retain` all zero), no arc can
ever be reversed. On the 1001 DAGs of `mcmc.2par.asia` the reversal neighborhood is empty for
every DAG (mean 0) versus 4.08 reversible arcs on average with the fix. Since MC3 picks
removal/addition/reversal uniformly, about a third of all MC3 steps propose nothing and are
recorded as rejections, slowing mixing and deflating the reported acceptance rate.

**Fix.** Use `retain[a, b] != 1`, as in the removal move. (The MC3 Hastings ratio, which also
depends on these neighborhoods, is fixed in a later change.)

Note: the suspected crash paths in `MBR()` (`nrow == 0` fall-through, `new.parent.i` typo in
the child loop) turned out to be latent / in dead code (the child loop result is never used);
they are handled with the MBR rewrite rather than patched separately.

## 9. Parallel-tempering swap in `CoupledHeatedmcmcabn()`

**Bug.** (a) The swap acceptance between chains 1 and 2 (inverse temperatures `beta1`, `beta2`,
log scores `s1`, `s2`) is
`min(exponent(exp(s1 - s2), beta1) * exponent(exp(s2 - s1), beta2), 1)`
= `min(1, exp((beta1 - beta2) * (s1 - s2)))`. (b) During burn-in an accepted swap only does
`tmp.dag[,,c1] <- tmp.dag[,,c2]` (copy), not an exchange. (c) The score matrix is converted
to a `data.frame` inside the sampling loop.

**Why it is a bug.** (a) Chain c targets `p(G | D)^beta_c`. Exchanging states is accepted with
`min(1, [p(G2)^beta1 p(G1)^beta2] / [p(G1)^beta1 p(G2)^beta2]) = min(1, exp((beta1 - beta2)(s2 - s1)))`.
The code has the sign of the score difference inverted: with `beta = (1, 0.5)` and the hot
chain better by 10 log units the swap probability is 0.0067 instead of 1, and a worse hot state
is moved into the cold chain with probability 1. The cold chain - the one returned in
`scores`/`dags` - is pushed towards *worse* DAGs. Moreover `exp()` of score differences of a
few hundred overflows (`Inf * 0 = NaN`), which the code silently turns into 0. (b) A copy
discards the state of one chain and duplicates the other; it is not a valid replica exchange
move. (c) Repeated conversion is wasteful (harmless otherwise).

**Fix.** New helper `.swap.alpha()` computing `exp(min(0, (beta1 - beta2)(s2 - s1)))` on the log
scale; burn-in performs a true exchange; conversion to `data.frame` once after the loop.
Check on `abnCache.2par.asia` (4 chains, heating 5, 3 seeds): before, the cold chain had the
*lowest* mean score of all chains (e.g. -11344 vs -11176 for the hottest); after, chain means
decrease from cold to hot as expected and the cold chain reaches the exact optimum -11151.13.

## 10. MC3 Metropolis-Hastings acceptance probability

**Bug.** `alpha <- min(exp((score.Gprime - score.G) * (n.G/n.Gprime) * (prior.Gprime/prior.G)), 1)`,
then accept if `runif(1) < alpha^heating`. The Koivisto prior is computed as a product of
`1/choose(n.var - 1, |pa|)` terms; the score loop duplicates `score.dag()`.

**Why it is a bug.** The Metropolis-Hastings acceptance probability for target
`pi(G) = p(D | G) p(G)` is
`min(1, exp(s' - s) * p(G')/p(G) * q(G' -> G)/q(G -> G'))`, i.e. the proposal and prior
ratios *multiply* the likelihood ratio. The code puts them into the exponent, multiplying the
*log*-score difference. With log-score differences of tens or hundreds this changes the
acceptance probability by many orders of magnitude, e.g. a prior ratio of 2 doubles the
log-likelihood difference instead of doubling the probability; a prior/proposal ratio smaller
than one makes a worse DAG *more* likely to be accepted. The chain therefore does not sample
from the posterior. Tempering (`heating`) should flatten the target, `pi(G)^heating`, but
raising the whole acceptance probability to `heating` also tempers the proposal ratio.
Products of many `1/choose()` terms can underflow for large networks.

**Fix.** Work on the log scale:
`log alpha = heating * [(s' - s) + (log p(G') - log p(G))] + log(n.G) - log(n.Gprime)`,
`alpha = exp(min(0, log alpha))`. New helper `log.prior.dag()` (uniform / Koivisto via
`lchoose()` / user prior), reused later by REV and MBR. Scores via `score.dag()`.

The proposal ratio `n.G / n.Gprime` itself is still computed incorrectly; this is the next
change (#11). Validation of both together against an exactly enumerated posterior is
reported there.

## 11. MC3 proposal (Hastings) ratio

**Bug.** MC3 first picks a move type (removal / addition / reversal; only addition from the
empty DAG, only removal from a DAG with `n.var * max.parents` arcs), then a neighbor of that
type uniformly; `n.G` is the number of such neighbors. `n.Gprime` is computed by repeating the
*same* move type on G': after a removal it counts the removals of G', after an addition the
additions - and the addition/reversal conditions test `dag.tmp` (G) instead of `dag.gprime`,
while retained/banned arcs are ignored. The probability of the move-type choice is not part
of the ratio.

**Why it is a bug.** The Hastings ratio is `q(G' -> G) / q(G -> G')`, and the move from G' back
to G is of the *reverse* type: an addition is undone by a removal and vice versa (a reversal by
a reversal). With
`q(G -> G') = 1/|T(G)| * 1/n_t(G)` (T = available move types), the correct ratio is
`|T(G)| n_t(G) / (|T(G')| n_t'(G'))` with `t'` the reverse type. Counting the wrong
neighborhood biases the chain, e.g. towards sparse or dense DAGs depending on the
number of possible additions vs. existing arcs; the mixed G/G' conditions also count
neighbors that do not exist (and, with `tmp[a, b] <- 1` on an already present arc, G' itself).

**Fix.** Two helpers used for both directions: `mc3.move.types(dag)` (available move types) and
`mc3.neighbors(dag, move, retain, ban, max.parents)` (all DAGs one move away, with the
constraint and acyclicity checks); the Hastings ratio uses the reverse move type on G'. The
MC3 code shrinks from ~160 to ~100 lines.

**Validation (#10 + #11).** 4-node problem extracted from `abnCache.2par.asia` (scores scaled
by 1/150 so the posterior is spread over many DAGs; all 443 DAGs with at most 2 parents
enumerated), MC3 only, uniform prior. Total variation distance between the MCMC sample and the
exact posterior:

| | N = 20 000 | N = 80 000 |
|---|---|---|
| before (#7 state) | 0.299 | 0.282 |
| after #10 + #11 | 0.083 | 0.045 |
| i.i.d. sample from exact posterior | 0.058 | 0.029 |

The old sampler's error does not decrease with N (bias); the corrected one decreases like
`1/sqrt(N)` and is within the autocorrelation-inflated Monte Carlo error. Same picture with
the Koivisto prior (TV 0.379 before vs 0.085 after at N = 20 000).

## 12. New edge reversal move (REV)

**Bug.** `REV()` chooses a reversible arc `i -> j`, removes the parents of `i` and `j`, draws a
new parent set for `i` (containing `j`) and then for `j`, with weights `range01(score - sum(score))`
(linear in the log score, the worst candidate gets weight 0), and accepts with
`A = min(1, exp((s.proposed - s.current) * n.edges / n.edges.tilde))`. `n.edges` is the total
number of arcs, not the number of reversible arcs. The structural prior is not used.

**Why it is a bug.** For a Metropolis-Hastings move the acceptance probability must be
`min(1, pi(G~)/pi(G) * q(G~ -> G)/q(G -> G~))`, where `q` includes the probabilities with which
the new parent sets were drawn. In Grzegorczyk & Husmeier (2008) the parent sets are drawn
proportional to their local posterior, so the ratio reduces to `N/N~` times ratios of local
partition functions. Here (a) the parent sets are drawn with other weights, but their
probabilities are not in the ratio at all, (b) the edge-count ratio again multiplies the
log-score difference inside `exp()` (cf. #10), (c) `n.edges` counts all arcs instead of the
arcs that can actually be chosen (retained / banned ones excluded), and (d) the prior is
missing, so with `prior.choice = 2/3` REV targets a different distribution than MC3. Also,
the weight 0 for the worst candidate makes some proposals impossible while their reverse is
possible, which breaks reversibility. On the 4-node exact test, adding REV moves to the
corrected MC3 raises the TV distance from 0.083 to 0.331.

**Fix.** REV rewritten following the paper. Parent sets are drawn proportional to
`exp(heating * (local score + local log prior))` (exactly the tempered local posterior). Both
the forward probability `q(G -> G~)` and the reverse probability `q(G~ -> G)` (reverse `j -> i`
in `G~`, re-draw the old parent sets of `j` and then `i` from the same `M.dot`) are computed
explicitly; `log A = heating * (dlogscore + dlogprior) + log q(G~ -> G) - log q(G -> G~)`.
`N` and `N~` are the numbers of reversible arcs. New helpers in `R/mcmcabn-utiles.R`:
`rev.arcs()`, `dag.descendants()` (iterative), `local.candidates()`, `local.log.weights()`,
`log.sum.exp()`, `row.match()`. `REV()` gets the prior arguments; the calls in `mcmcabn()`
and `CoupledHeatedmcmcabn()` pass them.

**Validation.** 4-node exact test, N = 20 000, TV distance (i.i.d. reference 0.058):
MC3 + REV (`prob.rev = 0.3`): 0.081 (uniform prior), 0.072 (Koivisto); REV only: 0.081;
tempered target with `heating = 0.5`: 0.085. Old REV: 0.331.

## 13. Markov blanket resampling move (MBR)

**Bug.** `MBR()` chooses a node `i`, then
(a) deletes the parents of *all descendants* of `i` (except `i`), not only of its children;
(b) restricts the new parent set of `i` to cache rows containing *all current parents*
(`rowSums(sc.tmp[, parent.set]) == sum(parent.set)`), i.e. parents can only be added;
(c) loops `for (j in order.child)` over `1:(number of children)` instead of the children's
indices, and the parent sets drawn there (`new.parent.j`) are never written into the
proposed DAG - so co-parents are deleted but not resampled; inside the loop
`new.parent.i <- sc.tmp` is a typo for `new.parent.j`, and if `nrow(sc.tmp) == 0` the code
still falls through to `sample()`;
(d) accepts with `min(1, exp((s.proposed - s.current) * n.edges / n.edges.tilde))` and
ignores the structural prior.

**Why it is a bug.** In Su & Borsuk (2016) the move removes the parents of `i` and the
co-parents of its children, resamples the parent set of `i` and then of each child (each
must contain `i`), and accepts with the Metropolis-Hastings ratio of this proposal. (a)+(c)
make the proposal a mostly *destructive* move: arcs into all descendants of `i` vanish and
are never re-proposed, and the reverse move does not exist, so detailed balance cannot hold.
(b) means MBR can never remove a parent of `i`. (d) as for REV (#12): the proposal
probabilities are missing and the edge ratio sits in the exponent. On the 4-node exact test
the old MBR gives TV 0.275 when mixed with MC3 (`prob.mbr = 0.3`) and 0.675 alone.
The crash paths in (c) are latent (the current parent set always survives the filter) but
would surface once the superset restriction is removed.

**Fix.** MBR rewritten following the paper: remove parents of `i` and co-parents of the
children of `i` (`G.0`); draw the parent set of `i` without descendants of `i` in `G.0`, then
for the children in random order a parent set containing `i` without descendants of the
child in the current graph; all draws proportional to `exp(heating * (local score + local
log prior))`. The reverse move starts from the same `G.0` (the children of `i` are unchanged by
the move), uses the same child order and re-draws the old parent sets, so its probability is
computed by the same routine. `log A = heating * (dlogscore + dlogprior) + log q_rev - log q_fwd`.
The prior arguments are passed from `mcmcabn()` and `CoupledHeatedmcmcabn()`.

**Validation.** 4-node exact test, TV distance (i.i.d. reference in brackets):
MC3 + MBR 0.077 (uniform) / 0.084 (Koivisto) at N = 20 000 (0.058); MBR only 0.087 at
N = 20 000 and 0.037 at N = 80 000 (0.029); all three moves with user prior (`prior.choice = 3`)
0.059 (0.034), with Koivisto prior 0.080, with `heating = 0.5` 0.077. On asia (2 parents) MBR
is accepted in 34 of 35 proposals, and both `mcmcabn()` and `CoupledHeatedmcmcabn()` reach the
exact optimum -11151.13.

## 14. Remove helpers made obsolete by the sampler rewrite

**Bug.** After #10-#13, `range01()` (ad-hoc linear weights), `exponent()` (sign-preserving
power used for `alpha^heating`), the recursive `descendents()` (which also returned the
string `"Not a DAG"` as a node set) and `is.integer0()` are no longer called anywhere.

**Why it is a bug.** Not a functional bug, but keeping incorrect building blocks around
invites re-use (e.g. `exponent()` encodes the wrong way to temper an acceptance probability).

**Fix.** Removed. Replaced by `dag.descendants()`, `local.log.weights()` and the log-scale
acceptance computations. Same output as before (identical seeded asia run).

## 15. `heating` check for `CoupledHeatedmcmcabn()` (regression from #1)

**Bug.** Change #1 made `.tests.mcmcabn()` reject `heating <= 0`. The same check is used by
`CoupledHeatedmcmcabn()`, where `heating` has a different meaning.

**Why it is a bug.** In `CoupledHeatedmcmcabn()` chain `c` has inverse temperature
`1/(1 + heating * (c - 1))`, so `heating = 0` is a valid choice (all chains untempered) - and
the first example of `?CoupledHeatedmcmcabn` uses `heating = 0.`, which would now make
`R CMD check` fail. Conversely, negative values (division by zero / negative inverse
temperatures for `heating <= -1/(n.chains - 1)`) were never rejected for the coupled sampler.
For `mcmcabn()`, `heating` is the inverse temperature itself and must be `> 0` (#1).

**Fix.** `.tests.mcmcabn()` gets an argument `coupled` (default `FALSE`);
`CoupledHeatedmcmcabn()` passes `coupled = TRUE` and requires `heating >= 0`, `mcmcabn()`
keeps `heating > 0`. Verified: the documented example runs (inverse temperatures 1 1 1),
`heating = -1` is rejected for the coupled sampler, `heating = 0` still rejected for
`mcmcabn()`.

## 16. Heating schedule in `mcmcabn()`

**Bug.** For `heating = H > 1` the inverse temperature is updated during burn-in as
`heating <- 1/(H - j + 1)` only while `heating < 1`; after burn-in `H` is reset to
`round(1/heating)` and the same rule is applied with the sample counter.

**Why it is a bug.** For non-integer `H` the sequence jumps over 1: with `H = 2.5`,
`1/(2.5 - 3 + 1) = 2`. As updates only happen while `heating < 1`, the value then stays at 2
for the rest of the run, i.e. the chain silently samples from posterior^2 (much too
concentrated). Observed: `heating = 2.5` with 5 burn-in steps gives 2 for all returned
samples, `heating = 3.4` with 10 burn-in steps gives 2.5. The reset with `round()` also
repeats or skips values. The documentation calls the scheme "exponential decrease"
(`?mcmcabn`), "exponentially increase" (vignette) and "linearly decreased" (error message),
and states that the steps are returned steps, whereas burn-in iterations are counted first.

**Fix.** One function `heating.at(t) = 1/max(1, H - t + 1)`, with `t` counting the burn-in
iterations and then the returned samples: the temperature `1/heating` decreases linearly from
`H` to 1 and the inverse temperature never exceeds 1. Integer `H` gives the same values as
before when there is no burn-in. Documentation (`?mcmcabn`, advanced vignette, error message)
now describes this scheme; the vignette comment "200 steps" for `heating = 500` is corrected.

## 17. Regenerate the shipped MCMC samples

**Bug.** `data/mcmc_asia.rda` contains `mcmc.2par.asia` and `mcmc.4par.asia`, produced by the
sampler before #8-#16.

**Why it is a bug.** These objects are what users see first in the examples (`?query`,
`?summary.mcmcabn`, `?plot.mcmcabn`, ...) and vignettes; they illustrate the biased sampler
(e.g. mean score -11164.7 with sd 7.4 for 2 parents, where the corrected sampler stays
within ~1.5 log units of the optimum).

**Fix.** Re-ran the code in `makedata/makedata.R` / `?mcmc_asia` (`mcmc.scheme = c(1000, 99, 1000)`,
`seed = 42`, `prior.choice = 2`, `prob.rev = prob.mbr = 0.03`) on the unchanged caches (verified
`identical()`). New summaries: 2 parents max -11151.13, mean -11151.91, sd 1.45 (old -11151.13 /
-11164.74 / 7.41); 4 parents max -11151.13, mean -11152.67, sd 1.80 (old -11151.13 / -11161.44 /
5.29). Run time on this machine: 280 s (2 parents) and 800 s (4 parents).

## 18. Release metadata and final checks

`DESCRIPTION` version 0.6 -> 0.7 (sampler results change), NEWS entry, `inst/CITATION`
(cited "R package version 0.5") updated. Final state: test suite with INLA 25/25 pass (the
existing tests only check that the best sampled score equals the exact optimum, so they
also pass on the old code); `R CMD build` + `R CMD check --no-manual` (vignettes, examples,
tests, `testthat.Rout.save` comparison) give `Status: OK`.

## 19. Scale of `bic`, `aic` and `mdl` scores

**Bug.** For `score = "bic"`, `"aic"` or `"mdl"` both samplers build the score table as
`sc <- cbind(tmp, -score.cache[[score]])` and use it as the log target.

**Why it is a bug.** `abn::buildScoreCache(method = "mle")` stores these criteria on the
deviance scale: `bic = -2 log L + k log n`, `aic = -2 log L + 2k`, `mdl = bic + k log 3`
(verified on a small mixed data set). The corresponding approximation of the posterior is
`exp(-bic/2)` (BIC; Akaike weights `exp(-aic/2)`). Using `exp(-bic)` samples from the *square*
of this distribution, as if `heating = 2`: the best DAG is the same, but posterior and arc
probabilities are far too concentrated. Test with the 5-node mixed problem of the validation
vignette, cache with `mlik = s` and `bic = -2 s` (same posterior): `score = "mlik"` gives TV
0.171 to the exact posterior (max arc error 0.042), `score = "bic"` gives TV 0.578 to the
posterior but 0.125 to the squared posterior (max arc error 0.274).

**Fix.** Log target `-score/2` for the three criteria. To keep the meaning of the output, the
returned `scores` (and `score.coupled`) are reported on the original scale, `-score`, as
before. After the fix the `bic` run is identical to the `mlik` run (TV 0.171, max arc error
0.042). Help pages of `mcmcabn()` and `CoupledHeatedmcmcabn()` document the convention.

## 20. Wrong data set name in examples and vignette

**Bug.** `?query` and the main vignette call `data("mcmc_run_asia")`.

**Why it is a bug.** The data file is `data/mcmc_asia.rda`, so `data()` finds nothing and warns
"data set 'mcmc_run_asia' not found". The examples only work because `LazyData: true` makes the
objects available anyway; with lazy loading off, or for a reader copying the code into another
context, the call is misleading. `mcmc_run_asia` exists only as a help alias.

**Fix.** Use `data("mcmc_asia")` (loads `mcmc.2par.asia`, `mcmc.4par.asia` and both caches).
The aliases `mcmc_run_asia` / `mcmc.run.asia` of the help page are kept so that existing
`?mcmc_run_asia` calls keep working.

## 21. Structural prior missing in the parallel-tempering swap

**Bug.** In `CoupledHeatedmcmcabn()` the swap between two chains is accepted with
`.swap.alpha(tmp.scores, heating.para, rand.chains)` =
`min(1, exp((beta1 - beta2) * (s2 - s1)))`, where `s` are the log scores `log p(D | G)` only.

**Why it is a bug.** Since #10-#13 every move of chain c targets
`(p(D | G) p(G))^beta_c`: MC3, REV and MBR temper score *and* log prior. The exchange of the
states of chains 1 and 2 must therefore be accepted with
`min(1, exp((beta1 - beta2) * (l2 - l1)))`, `l = log p(D | G) + log p(G)` (the derivation in #9
is correct, the implementation dropped `p(G)`). With `prior.choice = 1` the prior is constant and
the swap is exact; with the default `prior.choice = 2` (Koivisto & Sood) and with a user prior
(`prior.choice = 3`) the cold chain does not sample the posterior. Test on the 5-node problem of
the validation vignette with a strong user prior (`prior.lambda = 2`, prior favouring two arcs
against the data, TV 0.63 between this posterior and the uniform-prior one), 4 chains,
`heating = 1`, N = 10 000, seed 1: TV to the exact posterior 0.284, against 0.129 for
`mcmcabn()` with the same settings.

**Fix.** New helper `.chain.log.post()` (log score + `log.prior.dag()` of each chain's state);
`.swap.alpha()` is called with these log posteriors in burn-in and sampling. Same test after the
fix: TV 0.123. `prior.choice = 1` runs are unchanged. Test suite (with INLA): 25/25 pass.
The swap formula in the validation vignette source is corrected; the vignette is re-rendered
after the remaining fixes.

## 22. `max.parents`: consistency with the cache and per-node values

**Bug.** `.tests.mcmcabn()` stops only if `max(rowSums(node.defn)) > max.parents + 1`, i.e. the
cache may have up to one parent more than `max.parents`, and a `max.parents` larger than the
cache's is never caught. Moreover abn (>= 3) stores `max.parents` per node (`score.cache$max.parents`
is an integer vector, `buildScoreCache()` accepts a vector or a list), whereas `mcmcabn()` and
`CoupledHeatedmcmcabn()` only handle a single number.

**Why it is a bug.** MC3 adds arcs up to `max.parents`, while REV and MBR draw parent sets from
the cache; the sampler is only correct if both define the same set of DAGs. (a) `max.parents`
larger than in the cache: MC3 proposes parent sets that are not in the cache, `score.dag()`
returns `min(numeric(0)) = +Inf` (with a warning), the move is always accepted and the chain
never leaves: `abnCache.2par.asia` with `max.parents = 3` returns only `Inf` scores (1 082
warnings). (b) `max.parents` smaller (e.g. `abnCache.4par.asia` with `max.parents = 3`, which
passes the check): REV/MBR propose nodes with 4 parents, MC3 may remove one of them but can never
add it back, while its Hastings ratio assumes the reverse move exists: no detailed balance.
(c) A per-node `max.parents` cannot be used at all.

**Fix.** New helper `.max.parents.check()` (called from `.tests.mcmcabn()`, which now returns the
result): `max.parents` may be a single number, a vector with one value per node or a list (as in
`abn::buildScoreCache()`); names are matched to `names(data.dists)`; values `>= n.var` are reduced
to `n.var - 1` as in abn. The values must equal those of the cache (`score.cache$max.parents`, or
the largest parent set per node in `node.defn` if absent), otherwise an error states both.
The new default `max.parents = NULL` takes them from the cache. MC3 (`mc3.neighbors()`,
`mc3.move.types()`), the random start DAG and the `start.dag` check use the per-node limits.
For a scalar `max.parents` the random start draws exactly as before: re-running the
`makedata/makedata.R` call for `mcmc.2par.asia` gives identical DAGs and scores.
Tests: the input-check tests in `test.R` used `max.parents = 1` with a 2-parent cache (they
now failed on the mismatch instead of the tested error) and use 2; new tests for mismatches,
wrong length, and `NULL` / vector / named list giving identical runs. Test suite: 31/31 pass.
Exactness test with per-node limits `max.parents = c(A = 1, B = 2, C = 1, D = 2, E = 3)` on the
5-node problem of the validation vignette (cache restricted accordingly, 7 416 DAGs, Koivisto
prior): all moves TV 0.163 / 0.067 / 0.032 at N = 5 000 / 20 000 / 80 000 (shrinks like
1/sqrt(N); i.i.d. reference at 20 000: 0.025); MC3 only 0.071, MC3 + REV with the limits given
as a shuffled named list 0.066 (N = 20 000).

## 23. Cyclic `start.dag` accepted

**Bug.** `.tests.mcmcabn()` checks `is.null(topoSortMAT(start.dag))` and stops with "start.dag
should be a named DAG".

**Why it is a bug.** `gRbase::topoSortMAT()` (with the default `index = FALSE`) returns the node
names in topological order for a DAG and `character(0)` for a cyclic graph; it returns `NULL`
only for an *acyclic matrix without names*. So the check rejects unnamed DAGs (the documented
requirement "named", met by accident) but never a cyclic graph. A cyclic `start.dag` is then
used: removals do not check acyclicity, so the chain wanders through cyclic graphs until all
cycles are broken, and these graphs are returned. Example: `abnCache.2par.asia` with a start
containing `Asia -> Smoking -> Asia`, `mcmc.scheme = c(5, 0, 0)`: 4 of the 6 returned graphs are
cyclic. Also only the number of rows of `start.dag` was checked.

**Fix.** New helper `is.acyclic()` (uses `topoSortMAT(index = TRUE)`, which returns -1 for a
cyclic graph independently of dimnames; diagonal ignored, as `mcmcabn()` sets it to zero);
explicit checks for the names and both dimensions. New tests (acyclic start runs, cyclic start
is an error).

## 24. Start DAG outside the support of the score cache

**Bug.** (a) `start.dag = "random"` (the default) draws a random DAG in a random node order and
then adds the retained arcs (`dag.tmp + retain`) and removes the banned ones. (b) A user
`start.dag` is checked for size and `max.parents` only, not against the banned/retained arcs of
the cache. (c) `score.dag()` scores a parent set that is not in the cache as
`min(numeric(0)) = +Inf` (with a warning only).

**Why it is a bug.** The retained arcs ignore the random node order, so (a) creates directed
cycles and nodes with more than `max.parents` parents. Any parent set that is not in the cache
(too many parents, a banned arc, a missing retained arc) has score `+Inf`; since the log
acceptance ratio is then `-Inf` for every move away, the chain never leaves the start, and a
cyclic start is sampled and returned. Test with the asia data, cache (`method = "mle"`,
`score = "bic"`) with the retained chain Asia -> Smoking -> LungCancer -> Either -> XRay and a
banned arc, 30 seeds: 12 random starts cyclic, 3 with score `Inf`; a user start containing the
banned arc runs with all scores `Inf`.

**Fix.** The random start moves to the shared helper `random.start.dag()` (it was duplicated in
both samplers). With retained arcs the node order is a random topological order of the retained
arcs (`random.topo.order()`), so adding them keeps the graph acyclic; surplus parents are
dropped among the non-retained ones only. Without retained arcs and with a scalar
`max.parents` the random draws are as before (the `makedata/makedata.R` call reproduces
`mcmc.2par.asia` exactly). New `.check.start.support()` runs for every start DAG (random, `"hc"`
or user) and stops with the names of the nodes whose parent set is not in the cache. Same test
after the fix: 30/30 random starts acyclic, constraints satisfied, finite scores; the user start
with the banned arc gives an error naming `Asia`. New tests (10 seeds with retained/banned arcs,
user start violating a ban); they fail on the old code (7 failures). Test suite: 64/64 pass.

## 25. Hill-climbing start picks the worst DAG for bic, aic and mdl

**Bug.** With `start.dag = "hc"` both samplers run `abn::searchHeuristic()` (100 searches) and
take `dags[[which.max(unlist(scores))]]`.

**Why it is a bug.** `searchHeuristic()` maximizes `-score` internally for bic/aic/mdl but
returns the scores on the abn scale again (`-x`), where smaller is better. `which.max()` thus
selects the worst of the 100 local optima. Asia data, `method = "mle"`, 2 parents: the bic
results range from 22281.43 to 27389.08 and the chain started at bic 27389.08 (aic: 29392.04
instead of 22202.94; mdl: 27426.51 instead of 22312.63). Only the start is affected (a worse
start needs a longer burn-in), not the target distribution. For mlik (larger is better) the
choice was correct.

**Fix.** `which.min()` for bic/aic/mdl, `which.max()` for mlik. After the fix the start scores
are the best hill-climbing results for all three criteria (bic 22281.43, aic 22202.94, mdl
22312.63); mlik unchanged. New test (bic, 5-node example): start score equals the best
hill-climbing score (fails on the old code: -534 instead of -532). Test suite: 65/65 pass.

## 26. Input checks for the user prior

**Bug.** `.tests.mcmcabn()` only checks `nrow(prior.dag)` when `prior.dag` is a matrix:
(a) `prior.choice = 3` without `prior.dag` fails inside the first move with "invalid argument to
unary operator"; (b) a `prior.dag` with the wrong number of columns fails with "non-conformable
arrays"; (c) a `prior.dag` given as a `data.frame` is not a matrix, so `prior.choice` is not set
to 3 and the default Koivisto prior is used without notice; (d) entries outside [0, 1] and (e) a
negative `prior.lambda` are accepted.

**Why it is a bug.** (a), (b) are user errors reported with internal messages; (c) silently
samples from a different posterior than requested. (d) The help pages define the entries of
`prior.dag` as prior beliefs between zero and one (0.5 non-informative); outside this range
`-lambda * |G - prior.dag|` no longer has this meaning. (e) With `prior.lambda < 0` the prior
*rewards* deviations from `prior.dag`, the opposite of the documented strength of belief.

**Fix.** `prior.dag` (if given) must be a numeric square matrix of dimension `n.var` with entries
in [0, 1]; `prior.choice = 3` requires `prior.dag`; `prior.lambda` (if given) must be a single
non-negative number. All existing examples, vignettes and tests use valid priors. New tests for
each case. Test suite: 70/70 pass.

## 27. Reported acceptance probability and heating

**Bug.** (a) In `CoupledHeatedmcmcabn()` the returned `alpha` is the acceptance probability of
the last *swap* between two chains (the move's own `alpha` was computed but its assignment
commented out), whereas `method` and `rejection` describe the last move of the cold chain.
(b) In `mcmcabn()` `heating[1]` is set before the burn-in (value of step 1), but `dags[, , 1]`
and `scores[1]` are the state after the burn-in.

**Why it is a bug.** (a) `alpha`, `method` and `rejection` are documented (and, in `mcmcabn()`,
reported) as describing the same MCMC move; mixing in the swap probability makes them
inconsistent: in a run of 200 samples (asia, 2 parents, `heating = 5`) 30 samples are
"rejected" with `alpha = 1`. (b) With `heating > 1` and a burn-in the first reported temperature
is wrong: `heating = 25`, burn-in 10 reports 1/25 instead of 1/16.

**Fix.** (a) Record the cold chain's move `alpha` (`tmp.alpha`) and return it; help page states
that `alpha`, `method` and `rejection` refer to the last move of the cold chain. (b) Set
`heating[1]` after the burn-in to the value used in the last burn-in step. Only the bookkeeping
changes: sampled DAGs and scores are identical to before. New test (fails on the old code).
Test suite: 73/73 pass.

## 28. `query()` formulas with terms that are not `child|parent`

**Bug.** `formula.mcmcabn()` only processes terms containing `|`; all other terms are dropped
without notice. `query()` then computes the support of the remaining arcs; if none is left
it returns 0 (formula branch: product over an empty set of arcs, summed as 0) or 1 (branch
with `-` terms: empty condition).

**Why it is a bug.** A malformed query is answered with a probability that looks plausible.
On `mcmc.2par.asia`: `~LungCancer|Smoking + Asia` and `~LungCancer|Smoking - Asia` both give
0.649, the support of `LungCancer|Smoking` alone; `~LungCancer` and `~LungCancer + Smoking`
give 0; `~ -Asia` gives 1; the self-arc `~LungCancer|LungCancer` (removed with the diagonal)
gives 0.

**Fix.** `formula.mcmcabn()` stops if a term does not have the form `children|parents` and lists
the offending terms; `query()` stops if the formula specifies no arc. Valid queries give the
same results as before (checked on all formulas used in the help pages, vignettes and tests,
and e.g. `~LungCancer|.` and `~ .|Smoking - Asia|.`). The help page states the rule. New
tests. Test suite: 77/77 pass.

## 29. Names of `start.dag`, `prior.dag` and query matrices ignored

**Bug.** `start.dag` must be "a named square matrix" (help page; checked), but the names are
never used: the samplers overwrite them with `1:n.var` and read the matrix by position. The
same holds for the row/column names of `prior.dag` and of the adjacency matrix given to
`query()`.

**Why it is a bug.** A named matrix whose rows/columns are not in the order of `data.dists`
is silently misread. Example (asia): a start DAG with the single arc `Smoking -> LungCancer`,
rows and columns in reverse order, starts the chain from `XRay -> Bronchitis`; a permuted
`prior.dag` puts the prior beliefs on other arcs (wrong target distribution); a permuted query
matrix queries other arcs.

**Fix.** New helper `.match.names()`: a matrix with row and/or column names must have exactly
the variable names (any order) and is reordered to the order of `data.dists`; other names are
an error. Matrices without names are used by position, as before (still an error for
`start.dag`, which must be named). `.tests.mcmcabn()` returns the reordered `start.dag` and
`prior.dag` (the `max.parents` and acyclicity checks are done on the reordered `start.dag`);
`query()` reorders a named query matrix. All existing examples, vignettes and tests use matrices
named in the order of `data.dists` and are unaffected. Checks: permuted named `start.dag` and
`prior.dag` give identical runs (both samplers), as does an unnamed `prior.dag`; permuted query
matrix gives the same value as the formula. Help pages updated; new tests (the start/prior tests
fail on the old code). Test suite: 88/88 pass.

## 30. Order of `data.dists` not checked against the score cache

**Bug.** `.tests.mcmcabn()` only checks that `data.dists` is a named list with as many entries as
the cache has nodes.

**Why it is a bug.** The samplers identify nodes by their index in the cache
(`score.cache$children`, columns of `node.defn`); `data.dists` only supplies the names, which
label all output (`data.dist` element, `query()` matrices and formulas, error messages). With
`data.dists` in another order than the cache, the run is the same but every arc is reported
under wrong variable names: `mcmcabn(abnCache.2par.asia, data.dists = rev(dist.asia), ...)` runs and
`query()` labels the first node `Dyspnea` instead of `Asia`. Since #29 named user matrices are
also matched through `names(data.dists)`, so they would be misplaced as well.

**Fix.** If the cache stores the variable names (`names(score.cache$data.dists)` of abn caches,
or else the column names of `node.defn`), `names(data.dists)` must be identical (same names,
same order); the error lists the cache order. Caches without names are not checked. All
examples, vignettes and tests pass `data.dists` in the cache order. Help pages state the
requirement; new test. Test suite: 89/89 pass.

## 31. Input checks for `score`, `mcmc.scheme` and `start.dag`

**Bug.** (a) `score = "bic"` (or `"aic"`, `"mdl"`) with a cache that has no such scores (e.g. the
`mlik` caches of the package) fails with "invalid argument to unary operator" (`-NULL/2`).
(b) `mcmc.scheme = c(0, t, b)` passes the check but fails with "subscript out of bounds" (`for
(i in 1:0)` runs twice); non-integer values are accepted (`c(2.5, 0, 0)` returns 3 DAGs); `NA`
is not caught. (c) `start.dag = "Random"` (any string other than `"random"`/`"hc"`) or a
`data.frame` leaves an unnamed zero matrix and fails with "subscript out of bounds".

**Why it is a bug.** User errors are reported with internal messages that do not point to the
argument, or (b, non-integer) silently produce a different run length than requested.

**Fix.** (a) Both samplers stop if the cache does not contain the requested score ("The score
cache does not contain 'bic' scores (see 'method' in abn::buildScoreCache())"). (b)
`mcmc.scheme` must be three finite whole numbers >= 0 with at least one returned DAG.
(c) `start.dag` must be `NULL`, `"random"`, `"hc"` or a numeric/logical matrix. All examples,
vignettes and tests use valid values. New tests. Test suite: 95/95 pass.

## 32. Missing parent sets in `score.dag()` and the `n.chains` check

Both points are from the external AI-generated static review (findings A4 and A8 of
"mcmcabn: Offene Befunde nach den Bugfixes").

**Bug.** (a) `score.dag()` looks up each parent set with `min(score[match])`; without a match
`min(numeric(0))` is `+Inf` (warning only). #22 and #24 removed the ways the sampler itself
reached such states with a complete cache, but with an incomplete cache (e.g. parent sets
removed by hand, or not computed) a proposal containing a missing parent set still gets
log score `+Inf`, is always accepted and never left. (b) `CoupledHeatedmcmcabn()` only checks
`n.chains < 2`: `2.5`, `NA` or a vector are not caught.

**Why it is a bug.** (a) A DAG that cannot be scored is treated as infinitely good; the chain
is stuck and reports `Inf`. Example: `abnCache.2par.asia` without the parent set `{Asia}` of
`Smoking` (MC3 only, 200 x 6 steps): the run ends at score `Inf`. (b) Unclear errors or array
dimensions from non-integer values.

**Fix.** (a) `score.dag()` stops with an error naming the node and the parent set ("... is not
in the score cache: the cache is incomplete."). The summation is unchanged
(`sum(value, score)`), so all runs are bit-identical (the `makedata/makedata.R` call for
`mcmc.2par.asia` reproduces the shipped DAGs and scores). (b) `n.chains` must be a single finite
whole number >= 2. New tests.

## 33. Non-finite local scores in the score cache

From the external AI-generated static review (finding A6).

**Bug.** The samplers use the cache scores as they are. A non-finite local score (`NA`, `NaN`,
`-Inf`, `+Inf`, e.g. from a failed model fit) propagates: MC3 computes `NA` or `±Inf` DAG scores
(`is.na(log.alpha)` gives acceptance 0, `+Inf` is absorbing), REV and MBR draw parent sets with
`exp(w - max(w))`, which is `NaN` as soon as a weight is not finite, and `log.sum.exp()` returns
`NaN`.

**Why it is a bug.** Test on `abnCache.2par.asia` with the scores of all parent sets of
`Smoking` and of the empty parent set of `LungCancer` set to `NA`, `-Inf` or `+Inf`: with MC3 only
the run completes and silently reports scores `NA`, `-Inf` or `Inf`; with REV or MBR it stops
with "NA in probability vector".

**Fix.** Both samplers check after selecting the score that all its values in the cache are
finite and otherwise stop, giving the number of non-finite scores and the nodes concerned
("These parent sets have to be (re)computed."). Dropping such parent sets instead would silently
change the model space. The shipped caches contain only finite scores. New test (NA, NaN, -Inf,
Inf). Test suite: 104/104 pass.

## Second external review of version 1.0.0 (AI-generated)

Two external AI-generated reviews of the 1.0.0 sources, both by the maintainer: a static audit
with ChatGPT (G1-G15) and a review with exact posterior checks with Claude (C1-C16), numbered as
in their final tables. Findings that are not bugs or need a decision are not fixed here; the
triage is kept with the reviews (local).

## 34. Heating schedule after burn-in (G3, C2)

**Bug.** With `heating > 1` the help page says the power is `1/max(1, heating - t + 1)` at step
`t`, counting the burn-in steps first. In the sampling phase the step counter was
`burn-in + m` for the m-th returned DAG and the same power was used for all `thinning + 1` steps
before it.

**Why it is a bug.** With thinning the schedule runs in two different units: e.g.
`heating = 8`, burn-in 3, thinning 4 anneals over 3 + 5 x 5 = 28 steps instead of 8, and
5 tempered DAGs are returned (`heating` = 1/6, 1/5, 1/4, 1/3, 1/2, 1, 1). Tempered DAGs are
not posterior samples, yet `query()` and `summary()` use them, without notice.

**Fix.** The step counter runs over all steps: `burn-in + (m - 1) (thinning + 1) + j` for the
j-th step before the m-th returned DAG; the power is updated at every step. With thinning 0
nothing changes. A warning is given when returned DAGs are sampled before the power reaches one
("heating = ... exceeds the burn-in: k of the n returned DAGs ..."), as in the advanced vignette
(burn-in 0 on purpose, text adapted). Help page: steps counted over burn-in and all sampling
steps, `heating` component is the power of the step before each returned DAG. Example above now
gives `heating` 1/6, 1, ..., 1. New tests (thinning 1; warning and its absence). Test suite:
2102/2102 pass.

## 35. Diagnostics of `mcmcabnHeated()` after a swap (G8, C8)

**Bug.** After an accepted swap the DAGs, scores, local scores and move types (`tmp.method`) of
the two chains are exchanged, but not `tmp.alpha` and `tmp.rejection`. Nothing records that the
cold chain got its state from another chain.

**Why it is a bug.** `method`, `alpha` and `rejection` of a returned DAG could refer to moves of
different chains (inconsistent by construction; only harmless because after burn-in all chains
draw the same move type). More visibly, a returned DAG can differ from the previous one while
the reported move was rejected: in a run with 3 chains (`heating = 0.5`, 200 returned DAGs,
seed 1) 14 of 58 changes are reported as "rejected", and the user cannot tell why.

**Fix.** A swap exchanges only the states (DAG, score, local scores); `method`, `alpha` and
`rejection` always describe the last local move of the cold chain. New output component `swap`
(logical; `NA` for the first element): the cold chain took part in an accepted swap after this
move, i.e. the returned DAG comes from another chain. Help page updated. Samples identical to
the previous commit (DAGs, scores, alpha, method, rejection, coupled scores; 3 chains, REV and
MBR, thinning 3). New test: every change with a rejected move is marked as swap. Test suite:
2105/2105 pass.

## 36. Move type drawn per chain in `mcmcabnHeated()` (C14) -- confirmed (D1)

**Bug.** In the burn-in each chain draws its own move type (MC3, REV or MBR); after the burn-in
one move type is drawn per step and used by all chains.

**Why it is a bug.** Both variants leave the product of the tempered posteriors invariant, but
the sampler behaves differently in the two phases for no reason, the help page describes
neither, and the shared draw is what made the swapped move labels of #35 look consistent.

**Fix.** The move type is drawn for each chain in both phases (as the review suggests); help
page: "the move type is drawn independently for each chain". This changes the samples of
`mcmcabnHeated()` for a given seed (`mcmcabn()` unchanged). Assumption made while the maintainer
was away: if the shared draw is preferred, revert this commit and document the shared draw
instead. Test suite: 2105/2105 pass.

## 37. Placeholder diagnostics of the first element (C4; G9 in part)

**Bug.** The first element of `dags` and `scores` is the state at the end of the burn-in, but
its `method`, `alpha` and `rejection` were set to `"MC3"`, 0 and 0 (accepted). The help pages
of both samplers and of `query()` call it the start DAG.

**Why it is a bug.** `summary()` and the "global acceptance rate" count this placeholder as an
accepted MC3 move: a 3-sample MC3 run reports 4 moves, 3 of them accepted, although only 2 of
the 3 real moves were accepted; the same bias enters `mean(rejection == 0)` in the advanced
vignette. The documentation is wrong unless there is no burn-in.

**Fix.** `method`, `alpha` and `rejection` of the first element are `NA` (both samplers);
`summary()` does not count it (`table()` drops `NA`), the global acceptance rate uses
`na.rm = TRUE`, `plot()` leaves it out of the score densities per move type, the vignettes use
`na.rm = TRUE`. Help pages (`mcmcabn`, `mcmcabnHeated`, `query`): the first element is the state
at the end of the burn-in (the start DAG without burn-in). DAGs and scores unchanged. Whether
this state should be part of the sample at all (G9: `query()` uses `mcmc.scheme[1] + 1` DAGs) is
left to the maintainer. New tests. Test suite: 2109/2109 pass.

## 38. `start.dag = "hc"` with constraints (C1) -- confirmed (D2, D9)

**Bug.** The hill-climbing start called `abn::searchHeuristic(..., dag.retained = NULL,
dag.banned = NULL)`. abn 3.x has no such arguments (they disappear in `...`), the search does
not respect the banned and retained arcs, and it uses one `max.parents` for all nodes.

**Why it is a bug.** A documented option fails in common settings. Asia cache with the retained
arc `Smoking -> Asia`: "The parent set(s) of node(s) Asia in the start DAG are not in the score
cache"; the same with `max.parents = c(1, 2, ..., 2)`, after 50 warnings
"no non-missing arguments to min". A banned arc fails whenever the search happens to use it.

**Fix.** New internal `hillClimbDag()`: 100 greedy climbs, each from a random start DAG
(`randomStartDag()`), moving to the best MC3 neighbor (`mc3Moves()`, i.e. the neighborhood of
the sampler: banned/retained arcs, per-node `max.parents` of the possibly restricted cache) as
long as the log posterior (log score + log structural prior, the target of the sampler)
improves; the best local optimum is the start DAG. Its parent sets are in the cache by
construction. The local score matrix and the cache index are now built before the start DAG
(no change in the result: same values, same random numbers). Takes about 1.5 s on the asia
caches. `abn::searchHeuristic()` is no longer used. Help pages updated.
**Checks.** Samples for random and user start DAGs identical to the previous commit (4 settings,
both samplers). Tests: the `"hc"` start with bic is a local optimum and at least as good as the
best of `searchHeuristic()`; with retained/banned arcs and per-node `max.parents` it respects
them (both samplers); the asia test that a run from `"hc"` reaches the exact optimum
(`mostProbable()`) passes. Test suite: 2114/2114 pass.
**Confirmed (D2, D9).** The `"hc"` start DAG differs from that of earlier versions (prior included,
own search). Alternative: keep `searchHeuristic()` and fall back to `"random"` with a warning
when its DAG is outside the cache; revert this commit for that.

## 39. Query formulas with names containing `.` (C7)

**Bug.** `formulaMcmcabn()` replaced `.`, `+`, `|` and `:` inside variable names by `_`, in the
names and (by `gsub()`) in the formula text, so that `.` could then stand for all variables.

**Why it is a bug.** Different variables can get the same name: with variables `x_1`, `x.1`, `y`,
`query(object, ~ y|x.1)` returned the support of `y|x_1` (0.070 instead of 0.517 in a test run),
silently. The text substitution could also hit parts of other names.

**Fix.** The formula is split into terms (`+`), sides (`|`) and variables (`:`); each token
(spaces and backticks removed) must be a variable name or `.` (all variables) and is matched
exactly; names are never rewritten. Unknown variables are listed in the error (with a hint to
use a query matrix if names contain `+`, `|` or `:`). The local copy of abn's `strsplits()` is no
longer needed. All 16 formulas of the help pages, vignettes and tests give the same matrices
(and the same errors) as before, for three sets of variable names. New tests (clashing names,
`.`, `:`, excluded arcs, unknown variable). Test suite: 2121/2121 pass.

## 40. Input checks: scalars, `start.dag` entries, `query()` object (G11, G12, C9)

**Bug.** (a) `heating`, `prob.rev`, `prob.mbr`, `prior.lambda` were checked as numbers of
length one, but not for `NA`, `NaN` or `Inf`; `verbose`, `seed`, `prior.choice` and `score`
were not checked for type and length. (b) A matrix `start.dag` was modified before use:
`start.dag[start.dag != 0] <- 1; diag(start.dag) <- 0`. (c) `query()` did not check its object.

**Why it is a bug.** (a) `heating = Inf` runs and samples the structural prior only
(`heating` = 0 throughout), `prior.lambda = Inf` gives NaN acceptance ratios; `heating = NA`,
`prob.rev = NA`, `verbose = NA` fail with "missing value where TRUE/FALSE needed",
`prior.choice = c(1, 2)` and `score = c("mlik", "bic")` with "the condition has length > 1",
`seed = "a"` with a coercion warning. (b) A matrix with an entry 2 or a self-loop (not a DAG as
documented) is silently replaced by another graph; one with `NA` is reported as cyclic.
(c) `query(NULL)` fails with "dim(X) must have a positive length".

**Fix.** `.testsMcmcabn()`: `seed`, `prob.rev`, `prob.mbr`, `heating`, `prior.choice`,
`prior.lambda` must be single finite numbers (then the existing range checks), `verbose` a
single `TRUE`/`FALSE`; `start.dag` must contain only 0/1 (or `FALSE`/`TRUE`), no `NA`, and have
a zero diagonal, and is used as given. Both samplers: `score` must be a single string. `query()`:
`object` must have class `mcmcabn`. Help pages: zero diagonal. All examples, vignettes and
tests use valid values. New tests. Test suite: 2141/2141 pass.

## 41. One-node cache (G13, C16)

**Bug.** `randomStartDag()` loops over `1:(n.var - 1)`, which is `c(1, 0)` for one node, and
reorders the DAG with `dag[o, o]`, which drops a 1 x 1 matrix to a number; `mcmcabnHeated()` reads
the chains' DAGs with `tmp.dag[, , c]`, also a number for one node.

**Why it is a bug.** A legitimate (if trivial) boundary case fails: "only matrix diagonals can be
replaced" (random start), "invalid 'times' argument" (coupled sampler). abn cannot build a
one-node cache, but hand-built caches are accepted.

**Fix.** `seq_len(n.var - 1)`, `drop = FALSE`, and `matrix(tmp.dag[, , c], n.var, n.var)` (also
in `.chainLogPost()`). Samples unchanged (4 settings, both samplers, identical to the previous
commit). New test with a hand-built one-node cache (random and `"hc"` start, REV and MBR,
coupled sampler, `query()`). Test suite: 2145/2145 pass.

## 42. Consistency of the score cache (G5, G2.6, G2.7)

**Bug.** The samplers assume that the cache rows of each node are exactly the admissible parent
sets (at most `max.parents`, without the node itself and banned parents, with all retained
parents), each once: MC3 adds and removes arcs within these rules and looks the new parent set
up, while REV and MBR draw parent sets from the cache rows (`localCandidates()`) without
checking the rules. Only the start DAG (#24) and finite scores (#33) were checked; a missing
parent set was caught only when proposed (#32).

**Why it is a bug.** With a hand-made or edited cache: a missing parent set stops the run at a
random iteration ("... is not in the score cache"); a row with a banned arc or the node itself
as parent can be drawn by REV/MBR but never by MC3, so the moves sample different model spaces
(and the reversibility of MC3 breaks on such states); a duplicated parent set has two scores
and the lookup takes the first. `children` or `node.defn` with wrong values give subscript
errors.

**Fix.** `.checkCacheFormat()` (before the cache is used): `node.defn` is a 0/1 matrix with one
column per variable, `children` are node indices, one per row. `.checkCache()` (after the
restriction to `max.parents`): no row is inadmissible (self-parent, more than `max.parents`,
banned arc, retained arc missing), no parent set appears twice, and each node has as many rows
as admissible parent sets (so none is missing; the error gives the counts). Caches of
`abn::buildScoreCache()` (with and without constraints, restricted or not) and the hand-built
caches of the tests and of `makedata/validation-constraints.R` pass. Help pages: the
requirement. New tests (duplicate, self-parent, banned arc, entries, children); the missing
parent set is now reported at the start. Test suite: 2150/2150 pass.

## 43. Tests fail without the suggested package bnlearn (C5)

**Bug.** `tests/testthat/test.R` loads `asia`, `marks` and `gaussian.test` with
`data(..., package = "bnlearn")` at the top level; bnlearn is only in `Suggests`.

**Why it is a bug.** Packages in `Suggests` must be used conditionally: `R CMD check` with
`_R_CHECK_FORCE_SUGGESTS_=false` and without bnlearn fails (the review reproduced it), so all
tests are lost, not just those that need the data.

**Fix.** The data are loaded only if bnlearn is available; the tests that use them are in
blocks with `skip_if_not_installed("bnlearn")`: the asia/marks/gaussian.test part of the
"mcmcabn" block is now its own block, the name-clash tests of #39 are moved out of the "query"
block, the "mcmcabnHeated" block is skipped as a whole. No test changed. With bnlearn hidden:
`[ FAIL 0 | WARN 0 | SKIP 3 | PASS 2134 ]`; with bnlearn: 2150/2150 pass.

## 44. Colors of the move types in `plot()` (C13)

**Bug.** `plot.mcmcabn()` used `scale_color_manual(values = c("#F2C500", "#56B4E9"))` for the
REV/MBR points and three unnamed colors for the score densities per move type; ggplot assigns
unnamed values to the levels present, in alphabetical order.

**Why it is a bug.** The color of a move type depends on which types occur: REV points are
yellow (`#F2C500`, otherwise MBR) in a run without MBR moves and blue with them, so plots of
different runs cannot be compared and a reader can mistake REV for MBR.

**Fix.** Named colors `c(MBR = "#F2C500", MC3 = "#37454B", REV = "#56B4E9")` for points and
densities (the colors of runs with all three types are unchanged). The REV/MBR point layer, its
scale and the legend title are added only if such moves occur (otherwise ggplot warned about the
named scale without data). Checked: REV is `#56B4E9` with and without MBR moves; MC3-only runs,
`max.score = TRUE` and the shipped `mcmc.2par.asia` plot without warnings. Test suite: 2150/2150
pass.

## 45. Vignette text contradicts the code (C3, C10)

**Bug.** `vignettes/mcmcabn.Rmd`: (a) the user prior matrix $B$ has "rows ... the parents set and
the columns ... the children", and the query matrix "rows indicate the set of parents"; the
code and the help pages use `[child, parent]`; (b) the package is said to offer an "Ellis prior
(a modular flat prior)", which is not implemented, and the Koivisto prior is called
"uninformative"; (c) `prior.choice = 1` is described as "parent combinations of all
cardinalities are equally likely", which describes the Koivisto prior, not the uniform prior on
DAGs that is implemented; (d) the query matrix "should not be named", whereas named matrices
are matched by name (#29); (e) `query()` is said to answer whether "one node [is] in the Markov
blanket of another", which a single conjunction of arcs cannot express.
`vignettes/mcmcabn-advanced.Rmd`: "Flate heating" (twice).

**Why it is a bug.** (a) A user who follows the vignette enters the prior transposed and
silently gets a prior on the reversed arcs, i.e. the wrong target distribution; the same for
query matrices. (b)-(e) describe features or behavior the package does not have.

**Fix.** (a) Rows are children, columns parents; $B_{ij}$ refers to the arc $j \to i$; a short
example (`prior["LungCancer", "Smoking"] <- 1  # [child, parent]`); the same convention for the
query matrix. (b) The three priors of the package. (c) Uniform prior on DAGs, with the remark
that this is not the same as equally likely cardinalities. (d) Named matrices matched by name,
unnamed ones in the order of the cache. (e) Replaced by joint arcs. "Flat heating". In addition
the advanced vignette no longer claims that a warning is shown (warnings are hidden there; see
#34). Both vignettes render.


## 46. Query formulas with non-syntactic names in backticks (CB2)

**Bug.** `query()` split the formula text on `+`, `-`, `|` and `:` before removing backticks:
for a variable `a-b`, ``query(x, ~ c | `a-b`)`` failed with "unexpected INCOMPLETE_STRING";
names with `+`, `|` or `:` could not be queried at all, and the `-` branch removed all spaces,
also inside backticks.

**Why it is a bug.** Backticks are R's way to write such names in a formula (and `deparse()`
keeps them), and abn accepts these names, so the documented formula interface did not work for
valid variables (only the query matrix did).

**Fix.** The text is split only at operators outside backticks (`splitOutsideBackticks()`);
`query()` takes the signed terms from this split and passes the term texts to
`formulaTermsMatrix()` instead of re-parsing a formula; the backticks are removed from the
tokens afterwards. Results for syntactic names are unchanged. `man/query.Rd` documents the
backticks; the error for an unknown name hints at them. New tests: names `a-b`, `c+d|e:f`,
`g h`, with `+`, `-`, `:`, a leading `-` and the equivalent query matrix.

## 47. `summary()` of objects of earlier versions counts the placeholder move (CB7)

**Bug.** For objects without `moves` (earlier versions), `summary()` tabulates `method` and
`rejection` of all elements; the comment says the first element is `NA` and not counted, but
earlier versions stored a placeholder accepted MC3 move there (#37).

**Why it is a bug.** One accepted MC3 move too many: 163 instead of 162 on the sample shipped
before 1.0.0, contrary to the comment and to #37.

**Fix.** The legacy branch tabulates `method[-1]` and `rejection[-1]`. Checked: 162 accepted
MC3 moves on the old `mcmc.2par.asia`; new test with an object without `moves`.

## 48. Infinite `max.parents` (GB5)

**Bug.** `.maxParentsCheck()` accepted `Inf` (`Inf == round(Inf)`), capped it at `n.var - 1`
and then reported e.g. "max.parents (7, 7, ...) exceeds the score cache (2, 2, ...)", a value
the user never gave.

**Why it is a bug.** `max.parents` must be a non-negative integer (as in abn); the check meant
to say so did not catch `Inf`, and the error message that followed was misleading.

**Fix.** `is.finite()` instead of `!is.na()` in the check: `Inf`, `-Inf` and `NA` (also
in a per-node vector or list) give "max.parents should contain non-negative integers". New
tests.

## 49. Banned and retained arcs of the cache are not validated (GB1)

**Bug.** `dag.banned` and `dag.retained` were used as found in the cache: `.checkCache()`
compares them with `!= 0`, the moves with `== 1` (e.g. `revArcs()`, `mc3Moves()`), so an entry
0.5 or 2 counted as banned in one place and not in the other; a matrix of the wrong size gave
"subscript out of bounds"; a diagonal entry, an arc both banned and retained, retained arcs
forming a cycle or more retained parents than `max.parents` were not detected (no DAG
satisfies such constraints).

**Why it is a bug.** These matrices come from the user (via `abn::buildScoreCache()` or by
editing the cache). Inconsistent interpretations can make the moves propose DAGs the cache
check considers inadmissible, and contradictory constraints leave no valid DAG, which the
sampler only discovers later with an obscure error.

**Fix.** `.checkCacheFormat()` checks each matrix that is present: `n.var x n.var`, entries 0
or 1 without `NA`, zero diagonal, row and column names (if any) equal to the variable names in
the order of `data.dists` (the matrices are used by position); no arc both banned and
retained; retained arcs acyclic. `.checkCache()` checks that the retained arcs respect
`max.parents`. New tests for each case. Caches built by abn pass unchanged.

## 50. Overflow of the log target with extreme finite scores or `prior.lambda` (GB2)

**Bug.** With `prior.dag` and `prior.lambda = 1e308` (finite, accepted by the input check),
the user prior of a parent set is `-Inf` for all candidates: REV/MBR stop with "NA in
probability vector" (`exp(w - max(w))` with `-Inf - -Inf`), and MC3 computes `NaN` acceptance
probabilities, treated as 0, so the chain silently never moves (verified: 20 identical
scores). The same happens with local scores close to the largest double.

**Why it is a bug.** The proposal weights are already computed on the log scale with
log-sum-exp, but the log target itself overflows. The sampler either fails with an obscure
message or, worse, returns a constant chain without notice.

**Fix.** `.checkLogTarget()`, called by both samplers once the local log targets are known,
bounds the absolute log target of every DAG by the sum over nodes of the largest absolute local
log score plus a bound on the log prior (`prior.lambda * n.var^2` for the user prior) and
stops with an informative error unless four times that bound is finite (room for the
differences and log-sum-exps in the moves). Real scores and `prior.lambda` are many orders of
magnitude away from this limit; results are unchanged (no random numbers are used). New tests:
`prior.lambda = 1e308` (both samplers), scores times 1e305, and a run with
`prior.lambda = 1e300` and REV/MBR moves that still works.

## 51. Banned arcs with ones on the diagonal are rejected (third review, N1)

**Bug.** Since #49, `.checkCacheFormat()` requires a zero diagonal for `dag.banned` as well as
for `dag.retained`. A cache built with `abn::buildScoreCache(..., dag.banned = 1 - allow)`,
where `allow` is a matrix of allowed arcs with zero diagonal, has ones on the diagonal of
`dag.banned`: abn checks a banned-arc matrix without its diagonal and stores it unchanged
(verified with abn 3.1.13). `mcmcabn()` and `mcmcabnHeated()` stop with "dag.banned should
have a zero diagonal".

**Why it is a bug.** Banning the arc from a node to itself is redundant but not contradictory,
abn accepts it, and `1 - allow` is a natural way to write the constraints. A cache that abn
builds and that is consistent has to be usable; #49 claimed "caches built by abn pass
unchanged", which is not true for such a ban.

**Fix.** `.testsMcmcabn()` sets the diagonal of `dag.banned` to zero before the checks (the
checked cache is the one both samplers use); `.checkCacheFormat()` requires the zero diagonal
only for `dag.retained` (abn rejects retained arcs on the diagonal as well). Results for caches
with a zero diagonal are unchanged. Tests: a banned diagonal gives the same DAGs as a zero one,
a retained diagonal is still an error, and a cache built by abn with `dag.banned = 1 - allow`
runs with both samplers and gives the same DAGs as with the diagonal set to zero.
