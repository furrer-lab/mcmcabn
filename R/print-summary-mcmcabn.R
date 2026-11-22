print.summary.mcmcabn <- function(x, ...) {
  cat("MCMC summary:\n", sep = "")
  .printSteps(x$object)

  cat("\nScores of the ", length(x$object$scores), " returned DAGs:\n", sep = "")

  if (.lowerIsBetter(x$object)) {
    cat("Minimum score (", x$object[["score"]], ", smaller is better): ", min(x$object$scores),
      "\n", sep = "")
  } else {
    cat("Maximum score: ", max(x$object$scores), "\n", sep = "")
  }
  cat("Empirical mean: ", mean(x$object$scores), "\n", sep = "")
  cat("Empirical standard deviation: ", format(sd(x$object$scores), ...), "\n", sep = "")

  cat("Quantiles:\n")

  print(x$quant, ...)

  if (!is.null(x$object$moves)) {
    cat("\nMoves of all ", sum(x$AR), " steps after the burn-in (not only of the returned DAGs",
      if (length(dim(x$object$moves)) == 4) "; cold chain", "):\n", sep = "")
  } else {
    ## objects of earlier versions
    cat("\nLast move before each returned DAG:\n")
  }
  if (sum(x$AR) == 0) {
    cat("(no steps after the burn-in)\n")
  } else {
    cat("Global acceptance rate: ", format(sum(x$AR[, "Accepted"]) / sum(x$AR), ...),
      "\n", sep = "")
    print(x$AR, ...)
  }

  cat("\nFrom the scores of the returned DAGs:\n")
  cat("Effective sample size (adjusted for autocorrelation): ",
    if (length(x$object$scores) > 1) format(unname(effectiveSize(x$object$scores)), ...) else
      "NA (a single DAG)", "\n", sep = "")

  cat("Autocorrelations by lag (in returned DAGs):\n")

  print(x$acf, ...)

  invisible(x)
}  # EOF
