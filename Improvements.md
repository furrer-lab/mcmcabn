# Improvements (branch `bugfix-sampler`)

Changes that are not bug fixes (new output, warnings, usability). Each entry: the issue, why it
matters, and the change. Bug fixes are listed in `BugFixes.md`.

| # | Area | Issue | Change |
|---|------|-------|--------|
| 1 | Swap diagnostic (`R/mcmc-heated.R`) | Follow-up of BugFixes.md #27: the swap acceptance is no longer reported, so there is no diagnostic of the exchange between the tempered chains. | New output `swap.acceptance`: proportion of accepted swaps per pair of chains after burn-in. |
| 2 | Prior arguments overridden or ignored silently (`R/mcmc.R`, `R/mcmc-heated.R`) | A given `prior.dag` replaces an explicit `prior.choice = 1/2` by 3 without notice; `prior.lambda` without `prior.dag` is ignored without notice. | Warnings in both cases (not when `prior.choice` is left at its default). |

## 1. Swap acceptance of `CoupledHeatedmcmcabn()` (follow-up of BugFixes.md #27; commit message: BugFixes.md #29)

**Issue.** Since BugFixes.md #27 `alpha` refers to the cold chain's move; the swap acceptance probability,
previously (inconsistently) returned as `alpha`, is not reported at all. Swap acceptance is the
main diagnostic of parallel tempering: too few accepted swaps between chains of neighbouring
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
documented. Warning "prior.lambda is ignored without prior.dag." otherwise. The behaviour
(prior used) is unchanged. All calls in the help pages, vignettes and tests stay silent. Help
pages document the rule; new tests. Test suite: 84/84 pass.
