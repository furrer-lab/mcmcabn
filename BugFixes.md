# Bug fixes (branch `bugfix-sampler`)

Each entry: the bug, why it is a bug, and the fix.

| # | Area | Bug | Fix |
|---|------|-----|-----|
| 1 | `.tests.mcmcabn()` (`R/mcmcabn-utiles.R`) | Checks `prob.rev > 1 && prob.rev < 0` (same for `prob.mbr`) can never be TRUE; `heating = 0` is accepted. | Use `||`; require scalar numerics; add `prob.rev + prob.mbr <= 1`; require `heating > 0`. |
| 2 | `range01()` (`R/mcmcabn-utiles.R`) | Tied candidate scores give weights `0,0` or `NaN`, so `sample()` errors in REV/MBR. | Return uniform weights when all values are tied. |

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
