# Bug fixes (branch `bugfix-sampler`)

Each entry: the bug, why it is a bug, and the fix.

| # | Area | Bug | Fix |
|---|------|-----|-----|
| 1 | `.tests.mcmcabn()` (`R/mcmcabn-utiles.R`) | Checks `prob.rev > 1 && prob.rev < 0` (same for `prob.mbr`) can never be TRUE; `heating = 0` is accepted. | Use `||`; require scalar numerics; add `prob.rev + prob.mbr <= 1`; require `heating > 0`. |
| 2 | `range01()` (`R/mcmcabn-utiles.R`) | Tied candidate scores give weights `0,0` or `NaN`, so `sample()` errors in REV/MBR. | Return uniform weights when all values are tied. |
| 3 | `formula.mcmcabn()` (`R/mcmcabn-utiles.R`) | Variables located with `grep()`: partial/regex match, so `~X\|Z` also sets `XRay <- Z`. | Exact lookup with `match()`. |
| 4 | `query()` matrix interface (`R/query.R`) | Matrix queries always fail (`object 'm.1' not found`); the argument-type check can never fire. | Compute support directly from the 1/-1 mask via new `.query.support()`; fix the check; validate matrix. |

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
