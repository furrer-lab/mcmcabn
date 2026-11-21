summary.mcmcabn <- function(object, quantiles = c(0.025, 0.25, 0.5, 0.75, 0.975), lag.max = 10,
                            ...) {
  out1 <- matrix(data = quantile(x = object$scores, probs = quantiles), nrow = 1,
    ncol = length(quantiles), dimnames = list("BN score", quantiles))

  if (!is.null(object$moves)) {
    ## all moves after the burn-in (of the cold chain for mcmcabnHeated()), types used only
    mv <- object$moves
    if (length(dim(mv)) == 4) mv <- mv[, , , 1]
    mv <- matrix(mv[, , "sampling"], nrow = dim(mv)[1], dimnames = dimnames(mv)[1:2])
    mv <- mv[mv[, "proposed"] > 0, , drop = FALSE]
    ## Rejected: Metropolis-Hastings rejections; Unavailable: no valid proposal
    out2 <- matrix(c(mv[, "accepted"], mv[, "proposed"] - mv[, "accepted"] - mv[, "unavailable"],
      mv[, "unavailable"]), nrow = nrow(mv),
      dimnames = list(rownames(mv), c("Accepted", "Rejected", "Unavailable")))
  } else {
    ## objects of earlier versions: the last move before each returned DAG
    ## rejection = 0 (accepted) / 1 (rejected); keep both columns even if one level is absent;
    ## the first element (state after the burn-in) belongs to no move and is not counted
    ## (earlier versions stored a placeholder accepted MC3 move there)
    tab <- table(factor(object$method[-1]), factor(object$rejection[-1], levels = c(0, 1)))
    out2 <- matrix(data = tab, ncol = 2,
      dimnames = list(rownames(tab), c("Accepted", "Rejected")))
  }

  ac <- acf(object$scores, lag.max = lag.max, plot = FALSE)
  out3 <- matrix(data = ac$acf, nrow = 1, ncol = length(ac$acf),
    dimnames = list("acf", ac$lag))

  ans <- list( object = object, quant = out1, AR = out2, acf = out3)
  class(ans) <- "summary.mcmcabn"
  return(ans)
}  # EOF
