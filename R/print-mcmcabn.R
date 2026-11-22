print.mcmcabn <- function(x, ...) {
  cat("Posterior Bayesian network score estimated using MCMC:\n")
  .printSteps(x)

  invisible(x)
}  # EOF

## number of steps and of returned DAGs (shared by print.mcmcabn() and print.summary.mcmcabn())
.printSteps <- function(x) {
  heated <- !is.null(x$swap.acceptance)
  n <- function(v) format(v, scientific = FALSE)
  cat("Steps (total number of iterations", if (heated) ", per chain", "): ",
    n(x$burnin + x$iterations), " (", n(x$burnin), " burn-in, ", n(x$iterations),
    " after the burn-in)\n", sep = "")
  cat("Returned DAGs", if (heated) " (cold chain)", ": ", length(x$scores),
    " (the state after the burn-in", if (length(x$scores) > 1) {
      paste0(", then ", if (x$thinning == 0) "every step" else
        paste0("one every ", x$thinning + 1, " steps:\n  ", x$thinning,
          " discarded steps in between"))
    }, ")\n", sep = "")
}
