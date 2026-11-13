# Bug fixes (branch `bugfix-sampler`)

Each entry: the bug, why it is a bug, and the fix.

| # | Area | Bug | Fix |
|---|------|-----|-----|
| 1 | `.tests.mcmcabn()` (`R/mcmcabn-utiles.R`) | Checks `prob.rev > 1 && prob.rev < 0` (same for `prob.mbr`) can never be TRUE; `heating = 0` is accepted. | Use `||`; require scalar numerics; add `prob.rev + prob.mbr <= 1`; require `heating > 0`. |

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
