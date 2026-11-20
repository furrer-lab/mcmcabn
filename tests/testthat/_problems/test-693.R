# Extracted from test.R:693

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "mcmcabn", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
Sys.setenv("R_TESTS" = "")
data(asia, package='bnlearn')
data(marks, package='bnlearn')
data(gaussian.test, package='bnlearn')
patchSimulateAbn <- function(data.dists, data.param, data.param.var=NULL) {
  eps <- 1e-12

  adj <- abs(data.param) > 1e-12
  diag(adj) <- 0

  nnames <- names(data.dists)
  lnames <- length(data.dists)
  out <- list()
  out$abnDag <- createAbnDag(adj, data.dists=data.dists)

  if (is.null(data.param.var)) {
    out$mse <- rep(1, lnames)
  } else {
     out$mse <- diag(data.param)
  }
  names(out$mse) <- nnames

  out$coef <- list()
  for (i in 1:lnames) {
    tmpn <- paste0(nnames[i],"|intercept")
    tmpv <- data.param[i,i]
    for (j in 1:lnames) {
      if ((i != j) && (abs(data.param[i,j]) > eps)) {
        tmpn <- c(tmpn, nnames[j])
        tmpv <- c(tmpv, data.param[i,j])
      }
    }
    dim(tmpv) <- c(1,length(tmpv))
    colnames(tmpv) <- tmpn
    out$coef[[i]] <- tmpv
  }
  names(out$coef) <- names(data.dists)

  out$group.var <- NULL

  class(out) <- "abnFit"
  out
}
context("General tests")

# test -------------------------------------------------------------------------
abnCache.2par.asia <- mcmcabn::abnCache.2par.asia
dists <- list(Asia = "binomial", Smoking = "binomial", Tuberculosis = "binomial", LungCancer = "binomial",
                Bronchitis = "binomial", Either = "binomial", XRay = "binomial", Dyspnea = "binomial")
h <- CoupledHeatedmcmcabn(abnCache.2par.asia, "mlik", dists, 2, c(100, 5, 20), seed = 3,
                            heating = 5, prob.rev = 0.1, prob.mbr = 0.1)
expect_true(all(h$alpha[-1][h$rejection[-1] == 0] > 0))
expect_true(all(h$alpha[-1][h$rejection[-1] == 1] < 1))
m <- mcmcabn(abnCache.2par.asia, "mlik", dists, 2, c(5, 0, 10), seed = 3, heating = 25)
expect_equal(m$heating[1:2], 1 / c(25 - 10 + 1, 25 - 11 + 1))
