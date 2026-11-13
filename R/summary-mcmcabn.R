############################################################################### summary.mcmcabn.R --- Author : Gilles Kratzer Last modified : 19.02.2019 :

summary.mcmcabn <- function(object, quantiles = c(0.025, 0.25, 0.5, 0.75, 0.975), lag.max = 10, ...) {

    out1 <- matrix(data = quantile(x = object$scores, probs = quantiles), nrow = 1,
                   ncol = length(quantiles), dimnames = list("BN score", quantiles))

    ## rejection = 0 (accepted) / 1 (rejected); keep both columns even if one level is absent
    tab <- table(factor(object$method), factor(object$rejection, levels = c(0, 1)))
    out2 <- matrix(data = tab, ncol = 2,
                   dimnames = list(rownames(tab), c("Accepted", "Rejected")))

    ac <- acf(object$scores, lag.max = lag.max, plot = FALSE)
    out3 <- matrix(data = ac$acf, nrow = 1, ncol = length(ac$acf),
                   dimnames = list("acf", ac$lag))

    ans <- list( object = object, quant = out1, AR = out2, acf = out3)
    class(ans) <- "summary.mcmcabn"
    return(ans)

}  #EOF
