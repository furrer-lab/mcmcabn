print.summary.mcmcabn <- function(x, ...) {
  cat("MCMC summary:\n", sep = "")

  cat("Number of burn-in steps: ", (x$object$burnin), "\n", sep = "")
  cat("Number of MCMC steps: ", (x$object$iterations), "\n", sep = "")
  cat("Thinning: ", (x$object$thinning), "\n\n", sep = "")

  if (.lowerIsBetter(x$object)) {
    cat("Minimum score (", x$object[["score"]], ", smaller is better): ", min(x$object$scores),
      "\n", sep = "")
  } else {
    cat("Maximum score: ", max(x$object$scores), "\n", sep = "")
  }
  cat("Empirical mean: ", mean(x$object$scores), "\n", sep = "")
  cat("Empirical standard deviation: ", format(sd(x$object$scores), ...), "\n", sep = "")

  cat("Quantiles of the posterior network score:\n")

  print(x$quant, ...)

  cat("\n\nGlobal acceptance rate: ", format(sum(x$AR[, "Accepted"]) / sum(x$AR), ...),
    "\n", sep = "")
  if (!is.null(x$object$moves)) {
    cat("Moves after the burn-in (all steps",
      if (length(dim(x$object$moves)) == 4) ", cold chain", "):\n", sep = "")
  }

  print(x$AR, ...)

  cat("\n\nSample size adjusted for autocorrelation: ",
    format( unname(effectiveSize(x$object$scores)), ...), "\n", sep = "")


  cat("\nAutocorrelations by lag:\n")

  print(x$acf, ...)

  invisible(x)
}  # EOF
