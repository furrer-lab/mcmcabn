# Extracted from test.R:362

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
dist<-list(A="binomial",
             B="binomial",
             C="binomial",
             D="binomial",
             E="binomial")
data.param.0 <- matrix(data = c(0,0,1,0,0,1,1,0,0,1,0,0,0,0,0,0,0,0,0,1,0,0,1,0,1),nrow = 5L,ncol = 5L,byrow = T)
colnames(data.param.0) <- rownames(data.param.0) <- names(dist)
object <- patchSimulateAbn(data.dists = dist,data.param = data.param.0)
out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L, n.adapt = 20L, n.thin = 1L, n.iter = 100L, seed = 132L))
bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist,  max.parents = 2)
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = 1, mcmc.scheme = c(5,0,0), prior.choice = 1),
               "does not match the score cache")
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = 3, mcmc.scheme = c(5,0,0), prior.choice = 1),
               "does not match the score cache")
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = c(2,2,1,2,2), mcmc.scheme = c(5,0,0), prior.choice = 1),
               "does not match the score cache")
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = c(2,2), mcmc.scheme = c(5,0,0), prior.choice = 1),
               "one value per node")
out.null <- mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                      max.parents = NULL, mcmc.scheme = c(5,0,0), prior.choice = 1)
out.vec <- mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                     max.parents = rep(2, 5), mcmc.scheme = c(5,0,0), prior.choice = 1)
out.list <- mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                      max.parents = list(A = 2, B = 2, C = 2, D = 2, E = 2), mcmc.scheme = c(5,0,0), prior.choice = 1)
expect_identical(out.null$dags, out.vec$dags)
expect_identical(out.null$dags, out.list$dags)
st <- matrix(0, 5, 5, dimnames = list(names(dist), names(dist)))
st[2, 1] <- st[3, 2] <- 1
expect_silent(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                        max.parents = 2, mcmc.scheme = c(5,0,0), start.dag = st, prior.choice = 1))
st[1, 3] <- 1
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = 2, mcmc.scheme = c(5,0,0), start.dag = st, prior.choice = 1),
               "acyclic")
ret <- matrix(0, 5, 5, dimnames = list(names(dist), names(dist)))
ret["B", "A"] <- ret["C", "B"] <- ret["D", "C"] <- 1
ban <- 0 * ret
ban["A", "E"] <- 1
bsc.ret <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2,
                             method = "mle", dag.retained = ret, dag.banned = ban)
for (sd in 1:10) {
    out <- mcmcabn(score.cache = bsc.ret, score = "bic", data.dists = dist, max.parents = 2,
                   mcmc.scheme = c(2,0,0), seed = sd, start.dag = "random", prior.choice = 1)
    d <- out$dags[, , 1]
    expect_true(mcmcabn:::is.acyclic(d))
    expect_true(all(d[ret == 1] == 1) && all(d[ban == 1] == 0) && all(rowSums(d) <= 2))
    expect_true(all(is.finite(out$scores)))
  }
st <- ret
st["A", "E"] <- 1
expect_error(mcmcabn(score.cache = bsc.ret, score = "bic", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), start.dag = st, prior.choice = 1),
               "not in the score cache")
bsc.mle <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2, method = "mle")
hc <- searchHeuristic(score.cache = bsc.mle, score = "bic", num.searches = 100, max.steps = 500, seed = 1)
out <- mcmcabn(score.cache = bsc.mle, score = "bic", data.dists = dist, max.parents = 2,
                 mcmc.scheme = c(1,0,0), seed = 1, start.dag = "hc", prior.choice = 1)
expect_equal(out$scores[1], -min(unlist(hc$scores)))
pd <- matrix(0.5, 5, 5)
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.choice = 3), "requires prior.dag")
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = pd[, 1:4]), "squared numeric matrix")
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = as.data.frame(pd)), "squared numeric matrix")
expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = 2 * pd), "from zero to one")
