###############################################################################
## test.R ---
## Author          : Gilles Kratzer
## Document created: 25/02/2019
###############################################################################

## Purpose: Test the mcmcabn software

Sys.setenv("R_TESTS" = "")
## data sets of bnlearn (Suggests): the tests that use them are skipped without it
if (requireNamespace("bnlearn", quietly = TRUE)) {
  data(asia, package = "bnlearn")
  data(marks, package = "bnlearn")
  data(gaussian.test, package = "bnlearn")
}


patchSimulateAbn <- function(data.dists, data.param, data.param.var = NULL) {
  eps <- 1e-12

  adj <- abs(data.param) > 1e-12
  diag(adj) <- 0

  nnames <- names(data.dists)
  lnames <- length(data.dists)
  out <- list()
  out$abnDag <- createAbnDag(adj, data.dists = data.dists)

  if (is.null(data.param.var)) {
    out$mse <- rep(1, lnames)
  } else {
    out$mse <- diag(data.param)
  }
  names(out$mse) <- nnames

  out$coef <- list()
  for (i in 1:lnames) {
    tmpn <- paste0(nnames[i], "|intercept")
    tmpv <- data.param[i, i]
    for (j in 1:lnames) {
      if ((i != j) && (abs(data.param[i, j]) > eps)) {
        tmpn <- c(tmpn, nnames[j])
        tmpv <- c(tmpv, data.param[i, j])
      }
    }
    dim(tmpv) <- c(1, length(tmpv))
    colnames(tmpv) <- tmpn
    out$coef[[i]] <- tmpv
  }
  names(out$coef) <- names(data.dists)

  out$group.var <- NULL

  class(out) <- "abnFit"
  out
}

## ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## General tests
## ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

context("General tests")

test_that("mc3", {
  # add arrow
  dist <- list(A = "binomial",
    B = "binomial",
    C = "binomial",
    D = "binomial",
    E = "binomial")

  data.param <- matrix(data = c(
    0, 0, 0.9, 0, 0,
    0.9, 0, 0.9, 0, 0.9,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0.9,
    0, 0, 0.9, 0, 0.9
  ), nrow = 5L, ncol = 5L, byrow = T)

  diag(data.param) <- 0.5
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist, data.param = 0.4 * data.param)
  out.sim.0 <- simulateAbn(object = object, n.chains = 1L,
    n.adapt = 1000L, n.thin = 1L, n.iter = 1000L, seed = 132L)

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 3)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(50, 0, 0),
    seed = 42,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.choice = 1, heating = 0.5)

  dag <- mostProbable(score.cache = bsc.compute.0, prior.choice = 1)
  expect_equal(max(mc3.out$scores), fitAbn(object = dag)$mlik)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(50, 0, 0),
    seed = 465,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.choice = 2)

  dag <- mostProbable(score.cache = bsc.compute.0, prior.choice = 2)
  expect_equal(max(mc3.out$scores), fitAbn(object = dag)$mlik, tol = 0.0001)

  # test influence of user define prior
  data.param.eq <- matrix(data = 0, nrow = 5, ncol = 5)
  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(100, 0, 0),
    seed = 165654,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.dag = data.param.eq,
    prior.lambda = 10000,
    prior.choice = 3)

  expect_false(table(apply(mc3.out$dags, 3, sum))[1] < 50)

  data.param.eq <- matrix(data = 1, nrow = 5, ncol = 5)
  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(1000, 0, 0),
    seed = 42,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.dag = data.param.eq,
    prior.lambda = 5,
    prior.choice = 3)

  expect_false(table(apply(mc3.out$dags, 3, sum))[1] > 500)
})

test_that("REV", {
  dist <- list(A = "binomial",
    B = "binomial",
    C = "binomial",
    D = "binomial",
    E = "binomial")

  data.param <- matrix(data = c(
    0, 0.9, 0, 0.9, 0,
    0, 0, 0, 0, 0,
    0.9, 0.9, 0, 0, 0,
    0, 0, 0, 0.9, 0,
    0, 0, 0, 0.9, 0
  ), nrow = 5L, ncol = 5L, byrow = T)

  diag(data.param) <- 0.5
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist, data.param = 0.4 * data.param)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L,
    n.adapt = 1000L, n.thin = 1L, n.iter = 1000L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 3)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(100, 0, 0),
    seed = 23213,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.5,
    prob.mbr = 0,
    prior.choice = 1)

  dag <- mostProbable(score.cache = bsc.compute.0, prior.choice = 1)
  expect_equal(max(mc3.out$scores), fitAbn(object = dag)$mlik)

  expect_warning(a <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(100, 0, 0),
    seed = 32132,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 1,
    prob.mbr = 0,
    prior.choice = 1), "no MC3 moves")

  ## test theoretical

  dist <- list(A = "binomial",
    B = "binomial",
    C = "binomial")

  data.param <- matrix(data = c(0, 1, 0, 0, 0, 0, 0, 0, 0), nrow = 3L, ncol = 3L, byrow = TRUE)

  diag(data.param) <- 1
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist, data.param = 0.4 * data.param)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L,
    n.adapt = 1000L, n.thin = 1L, n.iter = 10L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2)

  #
  start.m <- matrix(data = c(0, 0, 0, 1, 0, 0, 0, 0, 0), nrow = 3L, ncol = 3L, byrow = TRUE)

  retain.m <- matrix(data = c(0, 0, 0, 0, 0, 0, 0, 0, 0), nrow = 3L, ncol = 3L, byrow = TRUE)

  ban.m <- matrix(data = c(0, 0, 0, 0, 0, 0, 0, 0, 0), nrow = 3L, ncol = 3L, byrow = TRUE)

  colnames(start.m) <- rownames(start.m) <- names(dist)

  tmp <- bsc.compute.0$node.defn[, 1:3]
  colnames(tmp) <- 1:3
  sc <- cbind(tmp, bsc.compute.0[["mlik"]])

  mcmcabn:::REV(n.var = 3L, dag.tmp = start.m, retain = retain.m, ban = ban.m, max.parents = 3,
    sc = sc, score.cache = bsc.compute.0, score = -10, verbose = TRUE, heating = 1)

  start.m <- matrix(data = c(0, 1, 0, 1, 0, 1, 0, 0, 0), nrow = 3L, ncol = 3L, byrow = TRUE)

  mcmcabn:::REV(n.var = 3L, dag.tmp = start.m, retain = retain.m, ban = ban.m, max.parents = 3,
    sc = sc, score.cache = bsc.compute.0, score = -10, verbose = TRUE, heating = 1)
})

test_that("MBR", {
  dist <- list(A = "binomial",
    B = "binomial",
    C = "binomial",
    D = "binomial",
    E = "binomial")

  data.param <- matrix(data = c(
    0, 0, 0.9, 0.9, 0,
    0, 0.9, 0, 0, 0.9,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 0.9,
    0, 0, 0, 0, 0
  ), nrow = 5L, ncol = 5L, byrow = T)

  diag(data.param) <- 0.5
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist, data.param = 0.4 * data.param)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L,
    n.adapt = 1000L, n.thin = 1L, n.iter = 1000L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 3)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(100, 0, 0),
    seed = 23213,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0.1,
    prior.choice = 2)

  dag <- mostProbable(score.cache = bsc.compute.0, prior.choice = 1)
  expect_equal(max(mc3.out$scores), fitAbn(object = dag)$mlik)

  expect_warning(mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 3,
    mcmc.scheme = c(100, 0, 0),
    seed = 32132,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 1,
    prior.choice = 1), "no MC3 moves")
})

test_that("mcmcabn", {
  dist <- list(A = "binomial",
    B = "binomial",
    C = "binomial",
    D = "binomial",
    E = "binomial")

  data.param.0 <- matrix(data = c(
    0, 0, 1, 0, 0,
    1, 1, 0, 0, 1,
    0, 0, 0, 0, 0,
    0, 0, 0, 0, 1,
    0, 0, 1, 0, 1
  ), nrow = 5L, ncol = 5L, byrow = T)
  colnames(data.param.0) <- rownames(data.param.0) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist, data.param = data.param.0)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L,
    n.adapt = 20L, n.thin = 1L, n.iter = 100L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2)

  ## score must be in the cache; mcmc.scheme whole numbers with >= 1 returned DAG; start.dag type
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "bic",
    max.parents = 2, mcmc.scheme = c(5, 0, 0), prior.choice = 1), "does not contain 'bic'")
  for (ms in list(c(0, 0, 0), c(2.5, 0, 0), c(2, 0, NA), c(2, 0))) {
    expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
      max.parents = 2, mcmc.scheme = ms, prior.choice = 1), "MCMC scheme")
  }
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = 2, mcmc.scheme = c(5, 0, 0), start.dag = "Random", prior.choice = 1),
  "start.dag should be")

  ## non-finite local scores in the cache are an error
  for (v in c(NA, NaN, -Inf, Inf)) {
    bsc.nf <- bsc.compute.0
    bsc.nf$mlik[3] <- v
    expect_error(mcmcabn(score.cache = bsc.nf, score = "mlik", max.parents = 2,
      mcmc.scheme = c(5, 0, 0), prior.choice = 1), "non-finite")
  }

  ## a parent set missing from the cache is an error (it used to get score +Inf)
  bsc.inc <- bsc.compute.0
  drop <- which(bsc.inc$children == 2 & rowSums(bsc.inc$node.defn) == 1 &
    bsc.inc$node.defn[, 1] == 1)
  bsc.inc$node.defn <- bsc.inc$node.defn[-drop, ]
  bsc.inc$children <- bsc.inc$children[-drop]
  bsc.inc$mlik <- bsc.inc$mlik[-drop]
  expect_error(mcmcabn(score.cache = bsc.inc, score = "mlik", max.parents = 2,
    mcmc.scheme = c(200, 5, 0), seed = 1, prior.choice = 1, prob.rev = 0, prob.mbr = 0),
  "score cache is incomplete: parent sets of node\\(s\\) B are missing")
  ## ... as are duplicated and inadmissible parent sets, and malformed components
  cache.err <- function(cc) {
    mcmcabn(score.cache = cc, mcmc.scheme = c(2, 0, 0), prior.choice = 1)
  }
  bsc.dup <- bsc.compute.0
  bsc.dup$node.defn <- rbind(bsc.dup$node.defn, bsc.dup$node.defn[3, ])
  bsc.dup$children <- c(bsc.dup$children, bsc.dup$children[3])
  bsc.dup$mlik <- c(bsc.dup$mlik, bsc.dup$mlik[3])
  expect_error(cache.err(bsc.dup), "appear more than once")
  bsc.self <- bsc.compute.0
  r <- which(bsc.self$children == 1 & rowSums(bsc.self$node.defn) == 0)
  bsc.self$node.defn[r, 1] <- 1
  expect_error(cache.err(bsc.self), "not admissible")
  bsc.ban <- bsc.compute.0
  bsc.ban$dag.banned <- matrix(0, 5, 5)
  bsc.ban$dag.banned[2, 1] <- 1
  expect_error(cache.err(bsc.ban), "node\\(s\\) B that are not admissible")
  bsc.nd <- bsc.compute.0
  bsc.nd$node.defn[1, 2] <- 2
  expect_error(cache.err(bsc.nd), "0/1 matrix")
  bsc.ch <- bsc.compute.0
  bsc.ch$children[1] <- 0
  expect_error(cache.err(bsc.ch), "children should give")
  ## banned and retained arcs: 0/1 matrices of the right size, zero diagonal, named in the
  ## order of the variables, not contradictory, retained arcs acyclic and within max.parents
  cons.err <- function(banned = NULL, retained = NULL) {
    cc <- bsc.compute.0
    cc$dag.banned <- banned
    cc$dag.retained <- retained
    cache.err(cc)
  }
  z <- matrix(0, 5, 5)
  expect_error(cons.err(banned = z + 2), "dag.banned should be a 5 x 5 matrix")
  expect_error(cons.err(banned = matrix(0, 3, 3)), "dag.banned should be a 5 x 5 matrix")
  expect_error(cons.err(retained = replace(z, 2, NA)), "dag.retained should be a 5 x 5")
  ## ones on the diagonal of the banned arcs are ignored (BugFixes #51), the retained arcs need
  ## a zero diagonal
  expect_identical(cons.err(banned = diag(5))$dags, cons.err(banned = z)$dags)
  expect_error(cons.err(retained = diag(5)), "dag.retained should have a zero diagonal")
  expect_error(cons.err(banned = `dimnames<-`(z, list(rev(names(dist)), rev(names(dist))))),
    "names of dag.banned")
  expect_error(cons.err(banned = replace(z, 2, 1), retained = replace(z, 2, 1)),
    "both banned and retained")
  expect_error(cons.err(retained = replace(z, c(2, 6), 1)), "contain a cycle")
  expect_error(cons.err(retained = replace(z, c(2, 12, 17), 1)), "more parents than") # 3 > 2

  ## data.dists is taken from the cache: it must be there and named
  bsc.nd <- bsc.compute.0
  bsc.nd$data.dists <- NULL
  expect_error(mcmcabn(score.cache = bsc.nd, score = "mlik", mcmc.scheme = c(5, 0, 0),
    prior.choice = 1), "data.dists")
  bsc.nd$data.dists <- unname(dist)
  expect_error(mcmcabn(score.cache = bsc.nd, score = "mlik", mcmc.scheme = c(5, 0, 0),
    prior.choice = 1), "data.dists")
  expect_identical(mcmcabn(score.cache = bsc.compute.0, score = "mlik", mcmc.scheme = c(2, 0, 0),
    prior.choice = 1)$data.dists, bsc.compute.0$data.dists)

  ## max.parents: NULL takes the cache value, a larger value is an error, a smaller value
  ## restricts the cache (same samples as a cache built with that max.parents)
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = 3, mcmc.scheme = c(5, 0, 0), prior.choice = 1),
  "exceeds the score cache")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = c(2, 2), mcmc.scheme = c(5, 0, 0), prior.choice = 1),
  "one value per node")
  bsc.1 <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 1)
  for (sampler in list(mcmcabn, function(...) mcmcabnHeated(..., n.chains = 2))) {
    expect_identical(
      sampler(score.cache = bsc.compute.0, score = "mlik", max.parents = 1,
        mcmc.scheme = c(50, 2, 10), seed = 7, prior.choice = 2)$dags,
      sampler(score.cache = bsc.1, score = "mlik",
        mcmc.scheme = c(50, 2, 10), seed = 7, prior.choice = 2)$dags)
  }
  out.r <- mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = c(2, 2, 1, 2, 2),
    mcmc.scheme = c(100, 0, 0), seed = 1, prior.choice = 1)
  expect_true(all(apply(out.r$dags, 3, function(d) sum(d[3, ]) <= 1 && all(rowSums(d) <= 2))))
  out.0 <- mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 0,
    mcmc.scheme = c(5, 0, 0), prior.choice = 1)
  expect_true(all(out.0$dags == 0))
  ## scalar, per-node vector, list or NULL give the same samples
  out.null <- mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = NULL, mcmc.scheme = c(5, 0, 0), prior.choice = 1)
  out.vec <- mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = rep(2, 5), mcmc.scheme = c(5, 0, 0), prior.choice = 1)
  out.list <- mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = list(A = 2, B = 2, C = 2, D = 2, E = 2), mcmc.scheme = c(5, 0, 0),
    prior.choice = 1)
  expect_identical(out.null$dags, out.vec$dags)
  expect_identical(out.null$dags, out.list$dags)

  ## start.dag must be acyclic
  st <- matrix(0, 5, 5, dimnames = list(names(dist), names(dist)))
  st[2, 1] <- st[3, 2] <- 1
  expect_silent(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = 2, mcmc.scheme = c(5, 0, 0), start.dag = st, prior.choice = 1))
  st[1, 3] <- 1
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = 2, mcmc.scheme = c(5, 0, 0), start.dag = st, prior.choice = 1),
  "acyclic")

  ## named start.dag / prior.dag are matched by names, not by position
  st[1, 3] <- 0
  pd <- matrix(0.5, 5, 5, dimnames = list(names(dist), names(dist)))
  pd["C", "B"] <- 0
  pd["E", "D"] <- 1
  perm <- c(5, 3, 1, 4, 2)
  run <- function(s, d) {
    mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
      mcmc.scheme = c(10, 1, 0), seed = 5, start.dag = s, prior.dag = d)
  }
  expect_identical(run(st, pd)$dags, run(st[perm, perm], pd[perm, perm])$dags)
  expect_identical(run(st, pd)$dags, run(st, unname(pd))$dags)
  bad <- st
  colnames(bad)[1] <- "a"
  expect_error(run(bad, pd), "names of the variables")

  ## start DAG within the support of a cache with retained / banned arcs
  ret <- matrix(0, 5, 5, dimnames = list(names(dist), names(dist)))
  ret["B", "A"] <- ret["C", "B"] <- ret["D", "C"] <- 1
  ban <- 0 * ret
  ban["A", "E"] <- 1
  bsc.ret <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2,
    method = "mle", dag.retained = ret, dag.banned = ban)
  for (sd in 1:10) {
    out <- mcmcabn(score.cache = bsc.ret, score = "bic", max.parents = 2,
      mcmc.scheme = c(2, 0, 0), seed = sd, start.dag = "random", prior.choice = 1)
    d <- out$dags[, , 1]
    expect_true(mcmcabn:::isAcyclic(d))
    expect_true(all(d[ret == 1] == 1) && all(d[ban == 1] == 0) && all(rowSums(d) <= 2))
    expect_true(all(is.finite(out$scores)))
  }
  st <- ret
  st["A", "E"] <- 1
  expect_error(mcmcabn(score.cache = bsc.ret, score = "bic", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), start.dag = st, prior.choice = 1),
  "not in the score cache")

  ## start.dag = "hc": a local optimum of the log posterior (for bic: smallest bic with the
  ## uniform prior) in the MC3 neighbourhood, as good as the best searchHeuristic() result
  bsc.mle <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2,
    method = "mle")
  hc <- searchHeuristic(score.cache = bsc.mle, score = "bic", num.searches = 100, max.steps = 500,
    seed = 1)
  out <- mcmcabn(score.cache = bsc.mle, score = "bic", max.parents = 2,
    mcmc.scheme = c(1, 0, 0), seed = 1, start.dag = "hc", prior.choice = 1)
  expect_lte(out$scores[1], min(unlist(hc$scores)) + 1e-8)
  is.local.opt <- function(d, cache, mp, retain, ban) {
    bic <- function(g) {
      sum(vapply(1:5, function(a) {
        r <- which(cache$children == a & apply(cache$node.defn, 1, function(p) all(p == g[a, ])))
        cache$bic[r]
      }, numeric(1)))
    }
    b0 <- bic(d)
    for (mv in c("addition", "removal", "reversal")) {
      for (g in mcmcabn:::mc3Neighbours(d, mv, retain, ban, mp)) {
        if (bic(g) < b0 - 1e-8) return(FALSE)
      }
    }
    TRUE
  }
  expect_true(is.local.opt(out$dags[, , 1], bsc.mle, 2, 0 * ret, 0 * ret))
  ## ... also with retained and banned arcs, and per-node max.parents (failed with
  ## searchHeuristic(), which ignores them)
  bsc.ret.mle <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2,
    method = "mle", dag.retained = ret, dag.banned = ban)
  out <- mcmcabn(score.cache = bsc.ret.mle, score = "bic", mcmc.scheme = c(1, 0, 0), seed = 1,
    start.dag = "hc", prior.choice = 1)
  d <- out$dags[, , 1]
  expect_true(all(d[ret == 1] == 1) && all(d[ban == 1] == 0))
  expect_true(is.local.opt(d, bsc.ret.mle, 2, ret, ban))
  mp <- c(A = 0, B = 1, C = 2, D = 1, E = 2)
  out <- mcmcabn(score.cache = bsc.mle, score = "bic", max.parents = mp, mcmc.scheme = c(1, 0, 0),
    seed = 1, start.dag = "hc", prior.choice = 1)
  expect_true(all(rowSums(out$dags[, , 1]) <= mp))
  out <- mcmcabnHeated(score.cache = bsc.ret.mle, score = "bic", mcmc.scheme = c(1, 0, 0),
    start.dag = "hc", n.chains = 2)
  expect_true(all(out$dags[, , 1][ret == 1] == 1))

  ## scores on the abn scale (as searchHeuristic(), fitAbn()): for bic the bic of each sampled
  ## DAG as stored in the cache (smaller is better), for both samplers; the score is recorded
  bic.of <- function(d) {
    sum(vapply(seq_len(nrow(d)), function(i) {
      k <- which(bsc.mle$children == i & apply(bsc.mle$node.defn, 1, function(r) all(r == d[i, ])))
      bsc.mle$bic[k]
    }, 0))
  }
  out <- mcmcabn(score.cache = bsc.mle, score = "bic", max.parents = 2,
    mcmc.scheme = c(20, 0, 0), seed = 2, prior.choice = 1)
  expect_identical(out$score, "bic")
  expect_equal(as.numeric(out$scores), apply(out$dags, 3, bic.of))
  h <- mcmcabnHeated(score.cache = bsc.mle, score = "bic", max.parents = 2,
    mcmc.scheme = c(10, 0, 0), seed = 2, n.chains = 2, prior.choice = 1)
  expect_identical(h$score, "bic")
  expect_equal(as.numeric(h$scores), apply(h$dags, 3, bic.of))
  expect_equal(as.numeric(h$scores), unname(h$score.coupled[, 1]))
  expect_identical(mcmcabn(score.cache = bsc.compute.0, score = "mlik",
    max.parents = 2, mcmc.scheme = c(2, 0, 0), prior.choice = 1)$score, "mlik")

  ## user prior: prior.dag required for prior.choice = 3 and checked
  pd <- matrix(0.5, 5, 5)
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.choice = 3), "requires prior.dag")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.dag = pd[, 1:4]), "squared numeric matrix")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.dag = as.data.frame(pd)), "squared numeric matrix")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.dag = 4 * pd), "from zero to one")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.dag = pd, prior.lambda = -1), "non-negative")
  ## a given prior.dag overrides an explicit prior.choice (warning); prior.lambda alone is ignored
  expect_warning(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.dag = pd, prior.choice = 1), "user prior")
  expect_silent(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.dag = pd))
  expect_warning(mcmcabn(score.cache = bsc.compute.0, score = "mlik", max.parents = 2,
    mcmc.scheme = c(2, 0, 0), prior.lambda = 2), "ignored without prior.dag")

  expect_error(mcmcabn(score.cache = bsc.compute.0,
    score = "blabla",
    max.parents = 2,
    mcmc.scheme = c(5, 0, 0),
    seed = 2343,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.choice = 1))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 0,
    mcmc.scheme = c(-1, 0, 0),
    seed = 2343,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.choice = 1))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(1, 0, 0),
    seed = 2343,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0,
    prob.mbr = 0,
    prior.choice = 15))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(1, 0, 0),
    seed = 2343,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = -0.1,
    prob.mbr = 0,
    prior.choice = 1))


  expect_error(mcmcabn(score.cache = bsc.compute.0,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(1, 0, 0),
    seed = 2343,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = -0.1,
    prob.mbr = 0,
    prior.choice = 1))
})

test_that("mcmcabn: asia, marks and gaussian.test (bnlearn data)", {
  skip_if_not_installed("bnlearn")

  ## asia

  dist.asia <- list(Asia = "binomial",
    Smoking = "binomial",
    Tuberculosis = "binomial",
    LungCancer = "binomial",
    Bronchitis = "binomial",
    Either = "binomial",
    XRay = "binomial",
    Dyspnea = "binomial")

  colnames(asia) <- c("Asia", "Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either",
    "XRay", "Dyspnea")


  bsc.compute.asia <- buildScoreCache(data.df = asia,
    data.dists = dist.asia,
    max.parents = 2)


  mcmc.out.asia <- mcmcabn(score.cache = bsc.compute.asia,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(500, 0, 0),
    seed = 45235,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.2,
    prob.mbr = 0.2,
    prior.choice = 1, heating = 0.7)


  # maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.asia)
  expect_equal(max(mcmc.out.asia$scores), fitAbn(object = dag)$mlik)

  mcmc.out.asia <- mcmcabn(score.cache = bsc.compute.asia,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(150, 0, 0),
    seed = 124019,
    verbose = FALSE,
    start.dag = "hc",
    prob.rev = 0.2,
    prob.mbr = 0.2,
    prior.choice = 1, heating = 0.7)

  expect_equal(max(mcmc.out.asia$scores), fitAbn(object = dag)$mlik)

  ## marks datasets

  dist.marks <- list(MECH = "gaussian",
    VECT = "gaussian",
    ALG = "gaussian",
    ANL = "gaussian",
    STAT = "gaussian")


  bsc.compute.marks <- buildScoreCache(data.df = marks,
    data.dists = dist.marks,
    max.parents = 2)


  mcmc.out.marks <- mcmcabn(score.cache = bsc.compute.marks,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(150, 0, 0),
    seed = 789,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.1,
    prob.mbr = 0.1,
    prior.choice = 2)


  # maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.marks)
  expect_equal(max(mcmc.out.marks$scores), fitAbn(object = dag)$mlik)

  ## tests

  dist.gaussian.test <- list(A = "gaussian",
    B = "gaussian",
    C = "gaussian",
    D = "gaussian",
    E = "gaussian",
    G = "gaussian",
    H = "gaussian")

  colnames(gaussian.test) <- c("A", "B", "C", "D", "E", "G", "H")

  bsc.compute.gaussian.test <- buildScoreCache(data.df = gaussian.test,
    data.dists = dist.gaussian.test,
    max.parents = 2)


  mcmc.out.gaussian.test <- mcmcabn(score.cache = bsc.compute.gaussian.test,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(1500, 0, 0),
    seed = 148695,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.2,
    prob.mbr = 0.2,
    prior.choice = 2)



  # maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.gaussian.test)
  expect_equal(max(mcmc.out.gaussian.test$scores), fitAbn(object = dag)$mlik, tol = 10)
})

test_that("posteriorEdges() and posteriorFeature(): formulas and matrices", {
  skip_if_not_installed("bnlearn")
  dist.gaussian.test <- list(A = "gaussian",
    B = "gaussian",
    C = "gaussian",
    D = "gaussian",
    E = "gaussian",
    G = "gaussian",
    H = "gaussian")

  colnames(gaussian.test) <- c("A", "B", "C", "D", "E", "G", "H")

  bsc.compute.gaussian.test <- buildScoreCache(data.df = gaussian.test,
    data.dists = dist.gaussian.test,
    max.parents = 2)


  mcmc.out.gaussian.test <- mcmcabn(score.cache = bsc.compute.gaussian.test,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(100, 0, 0),
    seed = 623178,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.1,
    prob.mbr = 0.1,
    prior.choice = 2)

  expect_true(is.matrix(posteriorEdges(mcmc.out.gaussian.test)))

  expect_equal(posteriorEdges(mcmc.out.gaussian.test)[1, 2],
    posteriorFeature(mcmc.out.gaussian.test, ~ A | B))
  expect_equal(posteriorEdges(mcmc.out.gaussian.test)[2, 3],
    posteriorFeature(mcmc.out.gaussian.test, ~ B | C))
  expect_equal(posteriorEdges(mcmc.out.gaussian.test)[6, 1],
    posteriorFeature(mcmc.out.gaussian.test, ~ G | A))

  ## named feature matrix is matched by names
  vv <- names(dist.gaussian.test)
  qm <- matrix(0, 7, 7, dimnames = list(vv, vv))
  qm["A", "B"] <- 1
  expect_equal(posteriorFeature(mcmc.out.gaussian.test, qm[7:1, 7:1]),
    posteriorFeature(mcmc.out.gaussian.test, ~ A | B))

  ## malformed formulas are errors, not silently ignored terms
  expect_error(posteriorFeature(mcmc.out.gaussian.test, ~A), "child|parent", fixed = TRUE)
  expect_error(posteriorFeature(mcmc.out.gaussian.test, ~ A | B + C),
    "child|parent", fixed = TRUE)
  expect_error(posteriorFeature(mcmc.out.gaussian.test, ~ A | B - C),
    "child|parent", fixed = TRUE)
  expect_error(posteriorFeature(mcmc.out.gaussian.test, ~ A | A),
    "does not specify any arc")
  expect_error(posteriorFeature(mcmc.out.gaussian.test, ~ A | Z), "variables not used")
})

test_that("posteriorFeature(): variable names", {
  ## names are matched exactly: x.1 and x_1 are different variables ('.' alone is all)
  nm <- c("x_1", "x.1", "y")
  dg <- array(0, c(3, 3, 4))
  dg[3, 2, 1:3] <- 1   # y <- x.1 in 3 of 4 DAGs
  dg[3, 1, 1] <- 1     # y <- x_1 in 1 of 4 DAGs
  dg[1, 2, 2] <- 1     # x_1 <- x.1 in 1 of 4 DAGs
  fake <- structure(list(dags = dg, scores = rep(0, 4),
    data.dists = setNames(as.list(rep("binomial", 3)), nm)), class = "mcmcabn")
  expect_equal(posteriorFeature(fake, ~ y | x.1), 0.75)
  expect_equal(posteriorFeature(fake, ~ y | x_1), 0.25)
  expect_equal(posteriorFeature(fake, ~ y | x.1 - y | x_1), 0.5)
  expect_equal(posteriorFeature(fake, ~ y | .), 0.25)
  expect_equal(posteriorFeature(fake, ~ x_1:y | x.1), 0.25)
  expect_equal(posteriorFeature(fake, ~ .| x.1), 0.25)

  ## non-syntactic names in backticks: +, -, |, : and spaces inside them are not operators
  names(fake$data.dists) <- c("a-b", "c+d|e:f", "g h")
  expect_equal(posteriorFeature(fake, ~ `g h` | `c+d|e:f`), 0.75)
  expect_equal(posteriorFeature(fake, ~ `g h` | `a-b`), 0.25)
  expect_equal(posteriorFeature(fake, ~ `g h` | `c+d|e:f` - `g h` | `a-b`), 0.5)
  expect_equal(posteriorFeature(fake, ~ `a-b`:`g h` | `c+d|e:f`), 0.25)
  expect_equal(posteriorFeature(fake, ~ -`g h` | `a-b`), 0.75)
  m <- matrix(0, 3, 3)
  m[3, 2] <- 1
  m[3, 1] <- -1
  expect_equal(posteriorFeature(fake, ~ `g h` | `c+d|e:f` - `g h` | `a-b`), posteriorFeature(fake, m))
  expect_error(posteriorFeature(fake, ~ `g h` | a), "need backticks")
})

test_that("mcmcabnHeated", {
  skip_if_not_installed("bnlearn")
  dist.asia <- list(Asia = "binomial",
    Smoking = "binomial",
    Tuberculosis = "binomial",
    LungCancer = "binomial",
    Bronchitis = "binomial",
    Either = "binomial",
    XRay = "binomial",
    Dyspnea = "binomial")

  colnames(asia) <- c("Asia", "Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either",
    "XRay", "Dyspnea")


  bsc.compute.asia <- buildScoreCache(data.df = asia,
    data.dists = dist.asia,
    max.parents = 2)


  mcmc.out.asia <- mcmcabnHeated(score.cache = bsc.compute.asia,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(2000, 0, 0),
    seed = 9,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.1,
    prob.mbr = 0.1,
    prior.choice = 1, heating = 5, n.chains = 4)

  # maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.asia)
  expect_equal(max(mcmc.out.asia$score.coupled), fitAbn(object = dag)$mlik, tol = 5)


  dist.marks <- list(MECH = "gaussian",
    VECT = "gaussian",
    ALG = "gaussian",
    ANL = "gaussian",
    STAT = "gaussian")


  bsc.compute.marks <- buildScoreCache(data.df = marks,
    data.dists = dist.marks,
    max.parents = 2)


  mcmc.out.marks <- mcmcabnHeated(score.cache = bsc.compute.marks,
    score = "mlik",
    max.parents = 2,
    mcmc.scheme = c(1000, 0, 0),
    seed = 415654,
    verbose = FALSE,
    start.dag = "random",
    prob.rev = 0.1,
    prob.mbr = 0.1, n.chains = 4, heating = 5,
    prior.choice = 1)

  # maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.marks)
  expect_equal(max(mcmc.out.marks$scores), fitAbn(object = dag)$mlik, tol = 0.5)
})

test_that("swap acceptance includes the structural prior", {
  ## two DAGs with equal scores but different priors, inverse temperatures 1 and 0.5:
  ## the swap is accepted with min(1, exp((beta1 - beta2) * (lpost2 - lpost1)))
  g1 <- matrix(0, 3, 3)
  g2 <- g1
  g2[2, 1] <- g2[3, 1] <- 1
  dags <- array(c(g1, g2), dim = c(3, 3, 2))
  scores <- c(-10, -10)
  beta <- c(1, 0.5)
  pd <- matrix(0.5, 3, 3)
  pd[2, 1] <- pd[3, 1] <- 0.9
  for (pc in 1:3) {
    lp <- sapply(1:2, function(k) mcmcabn:::logPriorDag(dags[, , k], pc, 2, pd))
    lpost <- mcmcabn:::.chainLogPost(dags, scores, pc, 2, pd)
    expect_equal(lpost, scores + lp)
    expect_equal(mcmcabn:::.swapAlpha(lpost, beta, c(1, 2)),
      min(1, exp((beta[1] - beta[2]) * (lp[2] - lp[1]))))
    expect_equal(mcmcabn:::.swapAlpha(lpost, beta, c(2, 1)),
      min(1, exp((beta[2] - beta[1]) * (lp[1] - lp[2]))))
  }
  ## user prior favouring g2: moving g2 into the cold chain is always accepted, the reverse is not
  lpost <- mcmcabn:::.chainLogPost(dags, scores, 3, 2, pd)
  expect_equal(mcmcabn:::.swapAlpha(lpost, beta, c(1, 2)), 1)
  expect_lt(mcmcabn:::.swapAlpha(lpost[2:1], beta, c(1, 2)), 1)
})

test_that("scalar max.parents in internal helpers", {
  d <- matrix(0, 4, 4)
  d[2, 1] <- d[3, 1] <- 1
  Z <- matrix(0, 4, 4)
  for (mv in c("addition", "removal", "reversal")) {
    expect_identical(mcmcabn:::mc3Neighbours(d, mv, Z, Z, 2),
      mcmcabn:::mc3Neighbours(d, mv, Z, Z, rep(2, 4)))
  }
  expect_identical(mcmcabn:::mc3MoveTypes(d, 4, 2), mcmcabn:::mc3MoveTypes(d, 4, rep(2, 4)))
  set.seed(1)
  r1 <- mcmcabn:::randomStartDag(4, 2, Z, Z)
  set.seed(1)
  r2 <- mcmcabn:::randomStartDag(4, rep(2, 4), Z, Z)
  expect_identical(r1, r2)
})

test_that("indexed score cache gives the same lookups", {
  C <- mcmcabn::abnCache.4par.asia
  sc <- cbind(C$node.defn, C$mlik)
  Ci <- C
  Ci$index.mcmcabn <- mcmcabn:::.cacheIndex(sc, C$children, 8)
  set.seed(1)
  for (r in 1:20) {
    d <- mcmcabn:::randomStartDag(8, 4, matrix(0, 8, 8), matrix(0, 8, 8))
    expect_identical(mcmcabn:::scoreDag(d, Ci, sc), mcmcabn:::scoreDag(d, C, sc))
    v <- sample(8, 1)
    inc <- setdiff(sample(8, 1), v)
    exc <- setdiff(sample(8, 2), c(v, inc))
    expect_identical(mcmcabn:::localCandidates(v, sc, Ci, 8, include = inc, exclude = exc),
      mcmcabn:::localCandidates(v, sc, C, 8, include = inc, exclude = exc))
  }
})

test_that("local scores kept by the moves equal a full rescoring", {
  C <- mcmcabn::abnCache.4par.asia
  sc <- cbind(C$node.defn, C$mlik)
  C$index.mcmcabn <- mcmcabn:::.cacheIndex(sc, C$children, 8)
  Z <- matrix(0, 8, 8)
  set.seed(2)
  dag <- mcmcabn:::randomStartDag(8, 4, Z, Z)
  local <- mcmcabn:::localScores(dag, C, sc)
  score <- mcmcabn:::scoreDag(dag, C, sc)
  for (s in 1:60) {
    mv <- c("MC3", "REV", "MBR")[s %% 3 + 1]
    out <- switch(mv,
      MC3 = mcmcabn:::MC3(8, dag, Z, Z, rep(4, 8), sc, C, score, 2, NULL, NULL, FALSE, 0.5,
        local = local),
      REV = mcmcabn:::REV(8, dag, Z, Z, rep(4, 8), sc, C, score, FALSE, 0.5, 2, local = local),
      MBR = mcmcabn:::MBR(8, dag, Z, Z, rep(4, 8), sc, C, score, FALSE, 0.5, 2, local = local))
    dag <- out$dag.tmp
    local <- out$local
    score <- out$score
    expect_identical(local, mcmcabn:::localScores(dag, C, sc))
    expect_identical(score, mcmcabn:::scoreDag(dag, C, sc))
  }
})

test_that("MC3 move counting equals the reference neighbourhoods", {
  ## all DAGs on 4 nodes; mc3Moves() + mc3Apply() must give exactly the neighbours of
  ## mc3Neighbours(), in the same order
  p <- 4
  off <- which(diag(p) == 0)
  dags <- Filter(mcmcabn:::isAcyclic, lapply(0:(2^length(off) - 1), function(code) {
    d <- matrix(0, p, p)
    d[off] <- (code %/% 2^(seq_along(off) - 1)) %% 2
    d
  }))
  expect_equal(length(dags), 543)
  Z <- matrix(0, p, p)
  R1 <- Z
  R1[2, 1] <- 1
  B1 <- Z
  B1[1, 3] <- 1
  B1[4, 2] <- 1
  B1[3, 4] <- 1
  for (d in dags) {
    for (mv in c("addition", "removal", "reversal")) {
      for (cn in list(list(Z, Z, 3), list(R1, B1, c(1, 3, 2, 1)))) {
        if (any(d[cn[[1]] == 1] != 1) || any(d[cn[[2]] == 1] == 1)) next
        V <- which(t(mcmcabn:::mc3Moves(d, mv, cn[[1]], cn[[2]], cn[[3]])), arr.ind = TRUE)
        new <- lapply(seq_len(nrow(V)), function(k) {
          mcmcabn:::mc3Apply(d, mv, a = V[k, 2], b = V[k, 1])
        })
        expect_identical(new, mcmcabn:::mc3Neighbours(d, mv, cn[[1]], cn[[2]], cn[[3]]))
      }
    }
  }
})

test_that("n.chains", {
  abnCache.2par.asia <- mcmcabn::abnCache.2par.asia
  for (n in list(2.5, NA, c(2, 3), 1)) {
    expect_error(mcmcabnHeated(abnCache.2par.asia, "mlik", 2, c(2, 0, 0), n.chains = n), "n.chains")
  }
})

test_that("reported alpha, rejection and heating", {
  abnCache.2par.asia <- mcmcabn::abnCache.2par.asia
  ## coupled sampler: alpha and rejection refer to the same (cold chain) move
  h <- mcmcabnHeated(abnCache.2par.asia, "mlik", 2, c(100, 5, 20), seed = 3,
    heating = 5, prob.rev = 0.1, prob.mbr = 0.1)
  expect_true(all(h$alpha[-1][h$rejection[-1] == 0] > 0))
  expect_true(all(h$alpha[-1][h$rejection[-1] == 1] < 1))
  ## a returned DAG that differs from the previous one although the cold chain's move was
  ## rejected must come from a swap
  h3 <- mcmcabnHeated(abnCache.2par.asia, mcmc.scheme = c(200, 0, 10), heating = 0.5,
    n.chains = 3, seed = 1)
  changed <- vapply(2:200, function(i) any(h3$dags[, , i] != h3$dags[, , i - 1]), logical(1))
  expect_true(is.na(h3$swap[1]) && is.logical(h3$swap))
  expect_true(any(h3$swap[-1]))
  expect_true(all(h3$swap[-1][changed & h3$rejection[-1] == 1]))
  ## swap acceptance per pair of chains
  expect_equal(dim(h$swap.acceptance), c(4, 4))
  expect_equal(h$swap.acceptance, t(h$swap.acceptance))
  expect_true(all(h$swap.acceptance >= 0 & h$swap.acceptance <= 1, na.rm = TRUE))
  h0 <- mcmcabnHeated(abnCache.2par.asia, "mlik", 2, c(20, 0, 0), seed = 3, heating = 0)
  expect_true(all(h0$swap.acceptance == 1, na.rm = TRUE))   # equal temperatures: always accepted
  ## the first element (state after the burn-in) has no move
  m <- mcmcabn(abnCache.2par.asia, mcmc.scheme = c(3, 0, 10), prob.rev = 0, prob.mbr = 0)
  expect_true(is.na(m$alpha[1]) && is.na(m$method[1]) && is.na(m$rejection[1]))
  expect_false(anyNA(m$rejection[-1]))
  expect_equal(length(m$scores), 3)   # mcmc.scheme[1] DAGs, the first after the burn-in
  expect_equal(sum(summary(m)$AR), 2)
  ## moves counted over all steps (thinning 4: 5 per returned DAG after the first), per phase
  ## and chain
  m <- mcmcabn(abnCache.2par.asia, mcmc.scheme = c(6, 4, 7), prob.rev = 0.2, prob.mbr = 0.2)
  expect_equal(colSums(m$moves[, "proposed", ]), c(burnin = 7, sampling = 25))
  expect_equal(m$iterations, 25)
  expect_true(all(m$moves[, "accepted", ] <= m$moves[, "proposed", ]))
  expect_equal(sum(summary(m)$AR), 25)
  expect_equal(unname(summary(m)$AR[, "Accepted"]),
    unname(m$moves[rownames(summary(m)$AR), "accepted", "sampling"]))
  m <- mcmcabn(abnCache.2par.asia, mcmc.scheme = c(6, 4, 7), prob.rev = 0, prob.mbr = 0)
  expect_equal(rownames(summary(m)$AR), "MC3")
  h2 <- mcmcabnHeated(abnCache.2par.asia, mcmc.scheme = c(6, 4, 7), n.chains = 3)
  expect_equal(dim(h2$moves), c(3, 3, 2, 3))
  expect_true(all(apply(h2$moves[, "proposed", , ], 2:3, sum) == c(7, 25)))
  expect_equal(sum(summary(h2)$AR), 25)
  expect_equal(c(length(h2$scores), nrow(h2$score.coupled), length(h2$swap)), c(6, 6, 6))
  ## a single returned DAG: the state after the burn-in, no step after it
  one <- mcmcabn(abnCache.2par.asia, mcmc.scheme = c(1, 3, 5))
  expect_equal(c(length(one$scores), one$iterations), c(1, 0))
  expect_equal(nrow(summary(one)$AR), 0)
  expect_output(print(summary(one)), "no steps after the burn-in")
  ## unavailable moves: REV from the empty DAG has no arc to reverse
  st <- matrix(0, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
  e <- mcmcabn(abnCache.2par.asia, mcmc.scheme = c(2, 0, 0), start.dag = st, prob.rev = 0.999,
    prob.mbr = 0, seed = 1)
  expect_equal(e$moves["REV", , "sampling"], c(proposed = 1, accepted = 0, unavailable = 1))
  expect_equal(summary(e)$AR["REV", ], c(Accepted = 0, Rejected = 0, Unavailable = 1))
  expect_true(all(m$moves[, "unavailable", ] <= m$moves[, "proposed", ] -
    m$moves[, "accepted", ]))
  expect_equal(colnames(summary(m)$AR), c("Accepted", "Rejected", "Unavailable"))
  ## objects of earlier versions (no 'moves', placeholder MC3 move at element 1)
  old <- m
  old$moves <- NULL
  old$method[1] <- "MC3"
  old$rejection[1] <- 0
  expect_equal(sum(summary(old)$AR), 5)
  expect_equal(unname(summary(old)$AR["MC3", "Rejected"]), sum(m$rejection[-1]))
  expect_true(is.na(h$alpha[1]) && is.na(h$method[1]) && is.na(h$rejection[1]))
  ## heating schedule: the first returned DAG is the state after the burn-in
  expect_warning(m <- mcmcabn(abnCache.2par.asia, "mlik", 2, c(5, 0, 10), seed = 3,
    heating = 25), "5 of the 5 returned DAGs")
  expect_equal(m$heating[1:2], 1 / c(25 - 10 + 1, 25 - 11 + 1))
  ## steps are counted in the sampling phase too (thinning + 1 per returned DAG):
  ## burn-in 3, returned DAGs after steps 3, 5, 7, 9, 11
  expect_warning(m <- mcmcabn(abnCache.2par.asia, mcmc.scheme = c(5, 1, 3), heating = 10),
    "4 of the 5 returned DAGs")
  expect_equal(m$heating, 1 / c(8, 6, 4, 2, 1))
  expect_silent(mcmcabn(abnCache.2par.asia, mcmc.scheme = c(5, 1, 3), heating = 3))
})

test_that("plot", {
  pdf(NULL)
  on.exit(dev.off())
  s <- mcmcabn(mcmcabn::abnCache.2par.asia, mcmc.scheme = c(50, 1, 20), prob.rev = 0.2,
    prob.mbr = 0.2)
  expect_s3_class(plot(s), "ggplot")
  expect_s3_class(plot(s, mark.moves = TRUE), "ggplot")
  expect_s3_class(plot(s, max.score = TRUE), "ggplot")
  expect_s3_class(plot(mcmcabn::mcmc.2par.asia, mark.moves = TRUE), "ggplot")
  expect_error(plot(s, mark.moves = NA), "mark.moves")
})

test_that("default mcmc.scheme gives a moderate number of steps", {
  for (f in list(mcmcabn, mcmcabnHeated)) {
    ms <- eval(formals(f)$mcmc.scheme)
    expect_lte(ms[3] + (ms[1] - 1) * (ms[2] + 1), 20000)
  }
})

test_that("scalar arguments, start.dag entries and the sample object are checked", {
  cache <- mcmcabn::abnCache.2par.asia
  run <- function(...) mcmcabn(cache, mcmc.scheme = c(2, 0, 0), ...)
  expect_error(run(heating = Inf), "heating")
  expect_error(run(heating = NA_real_), "heating")
  expect_error(mcmcabnHeated(cache, mcmc.scheme = c(2, 0, 0), heating = Inf), "heating")
  expect_error(run(prob.rev = NA_real_), "prob.rev")
  expect_error(run(prob.mbr = NaN), "prob.mbr")
  expect_error(run(verbose = NA), "verbose")
  expect_error(run(verbose = "yes"), "verbose")
  expect_error(run(seed = "a"), "seed")
  expect_error(run(seed = c(1, 2)), "seed")
  expect_error(run(prior.choice = c(1, 2)), "prior.choice")
  expect_error(run(prior.choice = NA), "prior.choice")
  expect_error(run(score = c("mlik", "bic")), "score should be")
  expect_error(run(score = NA), "score should be")
  pr <- matrix(0.5, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
  expect_error(run(prior.dag = pr, prior.lambda = Inf), "prior.lambda")
  ## log targets that overflow (finite but extreme prior.lambda or scores)
  expect_error(run(prior.dag = pr, prior.lambda = 1e308), "too large")
  expect_error(mcmcabnHeated(cache, mcmc.scheme = c(2, 0, 0), prior.dag = pr,
    prior.lambda = 1e308), "too large")
  big <- cache
  big$mlik <- big$mlik * 1e305
  expect_error(mcmcabn(big, mcmc.scheme = c(2, 0, 0)), "too large")
  expect_silent(run(prior.dag = pr, prior.lambda = 1e300, prob.rev = 0.3, prob.mbr = 0.3))
  expect_error(run(max.parents = Inf), "non-negative integers")
  expect_error(run(max.parents = c(Inf, rep(1, 7))), "non-negative integers")
  expect_error(run(max.parents = NA), "non-negative integers")
  ## a start DAG is not modified silently
  st <- matrix(0, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
  s2 <- st
  s2["LungCancer", "Smoking"] <- 2
  expect_error(run(start.dag = s2), "zeros and ones")
  s2["LungCancer", "Smoking"] <- NA
  expect_error(run(start.dag = s2), "zeros and ones")
  s2 <- st
  s2["Asia", "Asia"] <- 1
  expect_error(run(start.dag = s2), "zero diagonal")
  s2 <- st == 1
  s2["LungCancer", "Smoking"] <- TRUE
  expect_equal(run(start.dag = s2, prob.rev = 0, prob.mbr = 0)$dags[4, 2, 1], 1)
  ## posteriorFeature() and posteriorEdges() need an mcmcabn object
  expect_error(posteriorFeature(NULL, ~ A | B), "class 'mcmcabn'")
  expect_error(posteriorEdges(list(dags = 1)), "class 'mcmcabn'")
})

test_that("banned arcs built as 1 - allow matrix (ones on the diagonal)", {
  ## abn accepts such a matrix and keeps its diagonal in the cache (BugFixes #51)
  allow <- matrix(1, 5, 5, dimnames = list(names(sim5), names(sim5)))
  diag(allow) <- 0
  allow["A", ] <- 0                       # A has no parents
  allow["E", c("A", "B", "C")] <- 0       # E has at most parent D
  bsc <- buildScoreCache(data.df = sim5, data.dists = dist.sim5, method = "mle",
    max.parents = 2, dag.banned = 1 - allow)
  expect_equal(unname(diag(bsc$dag.banned)), rep(1, 5))
  bsc0 <- bsc
  diag(bsc0$dag.banned) <- 0
  for (sampler in list(mcmcabn, mcmcabnHeated)) {
    o <- sampler(score.cache = bsc, score = "bic", mcmc.scheme = c(100, 0, 10), prior.choice = 1)
    o0 <- sampler(score.cache = bsc0, score = "bic", mcmc.scheme = c(100, 0, 10), prior.choice = 1)
    expect_identical(o$dags, o0$dags)
    expect_true(all(o$dags[1, , ] == 0))
    expect_true(all(o$dags[5, 1:3, ] == 0))
    ## the output stores the constraints (diagonal of the banned arcs zero)
    ban <- 1 - allow
    diag(ban) <- 0
    expect_identical(o$dag.banned, matrix(as.integer(ban), 5, 5, dimnames = dimnames(allow)))
    expect_identical(o$dag.retained, matrix(0L, 5, 5, dimnames = dimnames(allow)))
    expect_identical(o$max.parents, c(A = 2L, B = 2L, C = 2L, D = 2L, E = 2L))
  }
})

test_that("max.parents and retained arcs are stored in the output", {
  ret <- matrix(0, 4, 4, dimnames = list(names(dist.sim5)[1:4], names(dist.sim5)[1:4]))
  ret["D", "B"] <- 1
  bsc <- abnCache.sim4
  bsc$dag.retained <- ret
  keep <- bsc$node.defn[, "B"] == 1 | bsc$children != 4   # parent sets of D contain B
  bsc$node.defn <- bsc$node.defn[keep, ]
  bsc$children <- bsc$children[keep]
  bsc$mlik <- bsc$mlik[keep]
  mp <- c(A = 0L, B = 1L, C = 2L, D = 3L)
  for (sampler in list(mcmcabn, mcmcabnHeated)) {
    o <- sampler(score.cache = bsc, max.parents = unname(mp), mcmc.scheme = c(20, 0, 0))
    expect_identical(o$max.parents, mp)
    expect_identical(o$dag.retained, `storage.mode<-`(ret, "integer"))
    expect_true(all(o$dags[4, 2, ] == 1))
    expect_true(all(apply(o$dags, 3, function(g) all(rowSums(g) <= mp))))
  }
})

test_that("cache of abn with mixed distributions and a grouping variable", {
  ## gaussian, binomial and multinomial nodes, random intercept per group (group.var):
  ## the grouping variable is no node, every sampled DAG respects the constraints and its
  ## reported score is the sum of its local scores in the cache
  d <- sim5[, c("A", "B", "D")]
  set.seed(7)
  x <- sim5$B + rnorm(75)    # no empty cells: abn fails on separated binomial fits with group.var
  d$F <- cut(x, quantile(x, 0:3 / 3), include.lowest = TRUE, labels = c("low", "mid", "high"))
  d$grp <- factor(rep(1:5, 15))
  dists <- list(A = "binomial", B = "gaussian", D = "binomial", F = "multinomial")
  ban <- matrix(0, 4, 4, dimnames = list(names(dists), names(dists)))
  ban["A", "F"] <- 1
  invisible(capture.output(suppressWarnings(suppressMessages(
    bsc <- buildScoreCache(data.df = d, data.dists = dists, method = "mle", max.parents = 2,
      group.var = "grp", dag.banned = ban)))))
  expect_identical(names(bsc$data.dists), names(dists))
  local.score <- function(dag) sum(sapply(1:4, function(v)
    bsc$bic[bsc$children == v & apply(bsc$node.defn, 1, function(r) all(r == dag[v, ]))]))
  for (sampler in list(mcmcabn, mcmcabnHeated)) {
    o <- sampler(score.cache = bsc, score = "bic", mcmc.scheme = c(200, 2, 50),
      prob.rev = 0.1, prob.mbr = 0.1)
    expect_identical(names(o$data.dists), names(dists))
    expect_true(all(o$dags[1, 4, ] == 0))
    expect_true(all(apply(o$dags, 3, function(g) mcmcabn:::isAcyclic(g) && max(rowSums(g)) <= 2)))
    expect_equal(as.vector(o$scores), apply(o$dags, 3, local.score))
    expect_equal(dimnames(posteriorEdges(o)), list(names(dists), names(dists)))
  }
})

## all DAGs with four nodes A, B, C, D (543), as matrices [child, parent]
dags4 <- local({
  v <- c("A", "B", "C", "D")
  off <- which(row(diag(4)) != col(diag(4)))
  bits <- as.matrix(expand.grid(rep(list(0:1), 12)))
  all <- lapply(seq_len(nrow(bits)), function(k) {
    d <- matrix(0L, 4, 4, dimnames = list(v, v))
    d[off] <- bits[k, ]
    d
  })
  all[sapply(all, mcmcabn:::isAcyclic)]
})

## Markov equivalence class: same skeleton and v-structures (Verma and Pearl, 1990)
cls4 <- sapply(dags4, function(d) {
  skel <- (d + t(d)) > 0
  v <- character(0)
  for (k in 1:4) {
    pa <- which(d[k, ] == 1)
    if (length(pa) > 1) for (pr in combn(pa, 2, simplify = FALSE))
      if (!skel[pr[1], pr[2]]) v <- c(v, paste(pr[1], k, pr[2]))
  }
  paste(paste(which(skel), collapse = "."), paste(v, collapse = ","))
})
## the DAGs of the class of dags4[[k]] that respect the constraints (ok: logical over dags4),
## and the MPDAG by its definition: an edge is directed iff all these DAGs agree on its direction
members4 <- function(k, ok) dags4[ok & cls4 == cls4[k]]
mpdag4 <- function(k, ok) {
  mem <- members4(k, ok)
  s <- Reduce(`+`, mem)
  n <- length(mem)
  skel <- (s + t(s)) > 0
  1L * ((s == n) | (skel & s > 0 & s < n) | (skel & t(s) > 0 & t(s) < n))
}

test_that("mpdag() and cpdag() agree with the definition (all DAGs with four nodes)", {
  expect_length(dags4, 543)
  cls <- cls4
  by.definition <- function(k, ok) mpdag4(k, ok)
  all.ok <- rep(TRUE, length(dags4))
  for (k in seq_along(dags4)) {
    expect_equal(unname(cpdag(dags4[[k]])), unname(by.definition(k, all.ok)))
  }
  expect_identical(lapply(dags4, cpdag), lapply(dags4, mpdag))
  ## random banned and retained arcs
  set.seed(3)
  off <- which(row(diag(4)) != col(diag(4)))
  for (r in 1:10) {
    ban <- matrix(0L, 4, 4)
    ban[sample(off, 2)] <- 1L
    ret <- matrix(0L, 4, 4)
    ret[sample(setdiff(off, c(which(ban == 1), which(t(ban) == 1))), 1)] <- 1L
    ok <- sapply(dags4, function(d) all(d[ban == 1] == 0) && all(d[ret == 1] == 1))
    for (k in which(ok)) {
      expect_equal(unname(mpdag(dags4[[k]], banned = ban, retained = ret)),
        unname(by.definition(k, ok)))
    }
  }
})

test_that("cpdag() agrees with bnlearn::cpdag()", {
  skip_if_not_installed("bnlearn")
  v <- c("A", "B", "C", "D")
  for (d in dags4) {
    g <- bnlearn::empty.graph(v)
    bnlearn::amat(g) <- t(d)  # bnlearn: amat[from, to]
    expect_equal(cpdag(d), t(bnlearn::amat(bnlearn::cpdag(g))))
  }
})

test_that("mpdag(): examples, names and input checks", {
  v <- c("A", "B", "C", "D")
  g <- function(arcs) {
    d <- matrix(0L, 4, 4, dimnames = list(v, v))
    for (a in strsplit(arcs, "->")) d[a[2], a[1]] <- 1L
    d
  }
  ## triangle without v-structure: all undirected
  tri <- g(c("A->B", "A->C", "B->C"))
  expect_equal(cpdag(tri), 1L * ((tri + t(tri)) > 0))
  ## v-structure A -> C <- B and C -> D: all directed (Meek R1 for C -> D)
  vs <- g(c("A->C", "B->C", "C->D"))
  expect_equal(cpdag(vs), vs)
  ## chain A -> B -> C: undirected; the retained arc A -> B orients B -> C as well (R1),
  ## banning C -> B orients B -> C only
  ch <- g(c("A->B", "B->C"))
  expect_equal(cpdag(ch), 1L * ((ch + t(ch)) > 0))
  expect_equal(mpdag(ch, retained = g("A->B")), ch)
  expect_equal(mpdag(ch, banned = g("C->B")), g(c("A->B", "B->A", "B->C")))
  ## named constraints are matched by name, the diagonal of the banned arcs is ignored
  ban <- g("C->B")[4:1, 4:1]
  diag(ban) <- 1L
  expect_equal(mpdag(ch, banned = ban), mpdag(ch, banned = g("C->B")))
  ## unnamed graphs work as well
  expect_equal(mpdag(unname(ch), retained = unname(g("A->B"))), unname(ch))
  ## errors
  expect_error(cpdag(g(c("A->B", "B->C", "C->A"))), "acyclic")
  expect_error(cpdag(matrix(0, 3, 4)), "square")
  expect_error(cpdag(replace(ch, 1, NA)), "zeros and ones")
  expect_error(cpdag(replace(ch, 1, 1)), "zero diagonal")
  expect_error(mpdag(ch, banned = g("A->B")), "contains banned arcs")
  expect_error(mpdag(ch, retained = g("A->C")), "does not contain all retained")
  expect_error(mpdag(ch, banned = g("A->B"), retained = g("A->B")), "both banned and retained")
  expect_error(mpdag(ch, banned = matrix(0, 3, 3)), "4 x 4")
  expect_error(mpdag(ch, banned = `dimnames<-`(g("C->B"), list(letters[1:4], letters[1:4]))),
    "names of the nodes")
})

test_that("moralGraph() agrees with abn::mb() and is the same within a class", {
  dists <- list(A = "binomial", B = "gaussian", C = "binomial", D = "binomial")
  for (d in dags4) {
    m <- moralGraph(d)
    expect_true(isSymmetric(m))
    for (v in rownames(d)) {
      expect_setequal(names(which(m[v, ] == 1)), as.character(suppressWarnings(abn::mb(d, v, dists))))
    }
  }
  cls <- sapply(dags4, function(d) paste(cpdag(d), collapse = ""))
  mor <- sapply(dags4, function(d) paste(moralGraph(d), collapse = ""))
  expect_true(all(tapply(mor, cls, function(x) length(unique(x)) == 1)))
  expect_error(moralGraph(matrix(c(0, 1, 1, 0), 2, 2)), "acyclic")
})

test_that("the DAGs of an MPDAG are enumerated completely", {
  all.ok <- rep(TRUE, length(dags4))
  key <- function(l) sort(sapply(l, function(d) paste(d, collapse = "")))
  for (k in seq_along(dags4)) {
    expect_identical(key(mcmcabn:::.mpdagMembers(cpdag(dags4[[k]]))), key(members4(k, all.ok)))
  }
  set.seed(4)
  off <- which(row(diag(4)) != col(diag(4)))
  for (r in 1:5) {
    ban <- matrix(0L, 4, 4)
    ban[sample(off, 2)] <- 1L
    ok <- sapply(dags4, function(d) all(d[ban == 1] == 0))
    for (k in which(ok)) {
      expect_identical(key(mcmcabn:::.mpdagMembers(mpdag(dags4[[k]], banned = ban))),
        key(members4(k, ok)))
    }
  }
})

## a score of a DAG (any fixed function; different for most Markov equivalent DAGs)
score4 <- function(d) -sum(d * seq_len(16))
## an object of class mcmcabn whose sample are the given DAGs (four nodes)
sample4 <- function(dags, banned = matrix(0L, 4, 4), retained = matrix(0L, 4, 4),
                    max.parents = rep(3L, 4)) {
  v <- c("A", "B", "C", "D")
  structure(list(dags = array(unlist(lapply(dags, unname)), c(4, 4, length(dags))),
    scores = sapply(dags, score4),
    data.dists = list(A = "binomial", B = "gaussian", C = "binomial", D = "binomial"),
    dag.banned = banned, dag.retained = retained, max.parents = setNames(max.parents, v)),
    class = "mcmcabn")
}

test_that("posteriorEdges() equals the averages of the edge features", {
  dists <- list(A = "binomial", B = "gaussian", C = "binomial", D = "binomial")
  ## blanket by abn::mb(), independent of moralGraph()
  mb <- function(d) {
    m <- d * 0L
    for (v in rownames(d)) m[v, as.character(suppressWarnings(abn::mb(d, v, dists)))] <- 1L
    m
  }
  directed <- function(m) m * (1L - t(m))
  bare <- function(e) matrix(c(e), nrow(e))   # values only (no names, no attribute type)
  check <- function(ok, banned, retained) {
    x <- sample4(dags4[ok], banned, retained)
    mean.of <- function(f) unname(Reduce(`+`, lapply(which(ok), f)) / sum(ok))
    expect_equal(bare(posteriorEdges(x)), mean.of(function(k) dags4[[k]]))
    expect_equal(bare(posteriorEdges(x, "adjacency")),
      mean.of(function(k) 1 * ((dags4[[k]] + t(dags4[[k]])) > 0)))
    expect_equal(bare(posteriorEdges(x, "blanket")), mean.of(function(k) mb(dags4[[k]])))
    expect_equal(bare(posteriorEdges(x, "directed")),
      mean.of(function(k) directed(mpdag4(k, ok))))
  }
  check(rep(TRUE, length(dags4)), matrix(0L, 4, 4), matrix(0L, 4, 4))
  ban <- matrix(0L, 4, 4, dimnames = list(c("A", "B", "C", "D"), c("A", "B", "C", "D")))
  ban["A", "B"] <- ban["C", "D"] <- 1L
  ret <- ban * 0L
  ret["D", "B"] <- 1L
  check(sapply(dags4, function(d) all(d[ban == 1] == 0) && all(d[ret == 1] == 1)), ban, ret)
  x <- sample4(dags4)
  e <- posteriorEdges(x, "adjacency")
  expect_null(attr(e, "type"))
  expect_identical(dimnames(e), list(c("A", "B", "C", "D"), c("A", "B", "C", "D")))
  expect_true(isSymmetric(unclass(posteriorEdges(x, "blanket")), check.attributes = FALSE))
  ## type = "arc" is the mean of the sampled DAGs (query(x) of version 1.0.0)
  expect_equal(c(posteriorEdges(x)), c(apply(x$dags, 1:2, mean)))
})

test_that("posteriorEdges() reproduces the exact posterior (four nodes)", {
  cache <- abnCache.sim4
  key <- paste(cache$children, apply(cache$node.defn, 1, paste, collapse = ""))
  lpost <- sapply(dags4, function(d) {
    sum(cache$mlik[match(paste(1:4, apply(d, 1, paste, collapse = "")), key)]) -
      sum(lchoose(3, rowSums(d)))                     # default prior.choice = 2
  })
  post <- exp(lpost - max(lpost))
  post <- post / sum(post)
  all.ok <- rep(TRUE, length(dags4))
  exact <- list(
    arc = Reduce(`+`, Map(`*`, dags4, post)),
    directed = Reduce(`+`, Map(function(k, w) w * mpdag4(k, all.ok) * (1L - t(mpdag4(k, all.ok))),
      seq_along(dags4), post)),
    adjacency = Reduce(`+`, Map(function(d, w) w * ((d + t(d)) > 0), dags4, post)),
    blanket = Reduce(`+`, Map(function(d, w) w * moralGraph(d), dags4, post)))
  out <- mcmcabn(cache, mcmc.scheme = c(20001, 0, 1000), seed = 1)
  for (type in names(exact)) {
    expect_lt(max(abs(posteriorEdges(out, type) - exact[[type]])), 0.05)
  }
})

test_that("posteriorEdges(): max.parents flag and errors", {
  mp <- c(1L, 1L, 2L, 2L)
  ok <- sapply(dags4, function(d) all(rowSums(d) <= mp))
  x <- sample4(dags4[ok], max.parents = mp)
  ## proportion of sampled DAGs whose class contains DAGs with too many parents
  split <- sapply(which(ok), function(k)
    any(sapply(members4(k, rep(TRUE, length(dags4))), function(g) any(rowSums(g) > mp))))
  expect_warning(e <- posteriorEdges(x, "directed", max.parents = "flag"), "may be directed")
  expect_equal(attr(e, "max.parents.split"), mean(split))
  expect_true(mean(split) > 0)
  ## a common max.parents never splits a class
  x2 <- sample4(dags4[sapply(dags4, function(d) all(rowSums(d) <= 2))], max.parents = rep(2L, 4))
  expect_silent(e2 <- posteriorEdges(x2, "directed", max.parents = "flag"))
  expect_identical(attr(e2, "max.parents.split"), 0)
  ## "flag" only concerns type = "directed"; "strict" is not implemented
  expect_null(attr(posteriorEdges(x, "arc", max.parents = "flag"), "max.parents.split"))
  expect_error(posteriorEdges(x, "directed", max.parents = "strict"), "not implemented")
  expect_error(posteriorEdges(list(dags = x$dags)), "class 'mcmcabn'")
  expect_error(posteriorEdges(x, "loops"), "should be one of")
  old <- x
  old$dag.banned <- NULL
  expect_error(posteriorEdges(old, "directed"), "before version 1.1.0")
  expect_equal(posteriorEdges(old, "adjacency"), posteriorEdges(x, "adjacency"))
})

test_that("posteriorFeature() with formulas and matrices equals the function features", {
  x <- mcmc.2par.asia   # an object of version 1.0.0: fine without constraints
  v <- names(x$data.dists)
  ## the feature as a function: arcs 'present' (child, parent pairs) and 'absent'
  arcs <- function(present, absent = NULL) function(d)
    all(d[present] == 1) && (is.null(absent) || all(d[absent] == 0))
  pc <- function(...) matrix(c(...), ncol = 2, byrow = TRUE)
  cases <- list(
    list(~ Dyspnea | Bronchitis, arcs(pc("Dyspnea", "Bronchitis"))),
    list(~ Dyspnea | Either:Bronchitis, arcs(pc("Dyspnea", "Either", "Dyspnea", "Bronchitis"))),
    list(~ Dyspnea | Either:Bronchitis - XRay | Bronchitis,
      arcs(pc("Dyspnea", "Either", "Dyspnea", "Bronchitis"), pc("XRay", "Bronchitis"))),
    list(~ -XRay | Either, function(d) d["XRay", "Either"] == 0),
    list(~ Smoking:Asia | ., function(d) all(d[c("Smoking", "Asia"), ][
      cbind(c(rep("Smoking", 7), rep("Asia", 7)), c(setdiff(v, "Smoking"), setdiff(v, "Asia")))]
      == 1)),
    list(~ . | Smoking, function(d) all(d[setdiff(v, "Smoking"), "Smoking"] == 1)),
    list(~ Dyspnea | . - Tuberculosis | Asia, function(d)
      all(d["Dyspnea", setdiff(v, "Dyspnea")] == 1) && d["Tuberculosis", "Asia"] == 0),
    list(~ Either | LungCancer + XRay | Either,
      arcs(pc("Either", "LungCancer", "XRay", "Either"))))
  for (cs in cases) {
    expect_equal(posteriorFeature(x, cs[[1]]), posteriorFeature(x, cs[[2]]))
    expect_equal(posteriorFeature(x, cs[[1]]),
      mean(apply(x$dags, 3, function(d) { dimnames(d) <- list(v, v); cs[[2]](d) })))
  }
  m <- matrix(0, 8, 8, dimnames = list(v, v))
  m["Dyspnea", c("Either", "Bronchitis")] <- 1
  m["XRay", "Bronchitis"] <- -1
  expect_equal(posteriorFeature(x, m), posteriorFeature(x, cases[[3]][[2]]))
  expect_equal(posteriorFeature(x, m[8:1, 8:1]), posteriorFeature(x, m))
  expect_equal(posteriorFeature(x, ~ Dyspnea | Either:Bronchitis - XRay | Bronchitis),
    posteriorFeature(x, m))
})

test_that("posteriorFeature() with functions equals the exact averages (four nodes)", {
  ## a sample of all DAGs with four nodes, each once
  x <- sample4(dags4)
  ## "A influences D": a directed path from A to D (A is an ancestor of D)
  ancestor <- function(d, from, to)
    match(to, rownames(d)) %in% mcmcabn:::dagDescendants(d, match(from, rownames(d)))
  path.AD <- function(d) ancestor(d, "A", "D")
  expect_equal(posteriorFeature(x, path.AD), mean(sapply(dags4, path.AD)))
  ## B and C are in each other's Markov blanket but not adjacent (only spouses)
  spouses <- function(d) moralGraph(d)["B", "C"] == 1 && d["B", "C"] + d["C", "B"] == 0
  expect_equal(posteriorFeature(x, spouses),
    mean(sapply(dags4, function(d) any(d[, "B"] == 1 & d[, "C"] == 1) &&   # a common child
      d["B", "C"] + d["C", "B"] == 0)))
  ## the arc A -> B is directed in the CPDAG
  compelled <- function(d) cpdag(d)["B", "A"] == 1 && cpdag(d)["A", "B"] == 0
  all.ok <- rep(TRUE, length(dags4))
  expect_equal(posteriorFeature(x, compelled),
    mean(sapply(seq_along(dags4), function(k) mpdag4(k, all.ok)["B", "A"] == 1 &&
      mpdag4(k, all.ok)["A", "B"] == 0)))
  ## a formula and the corresponding function agree
  expect_equal(posteriorFeature(x, ~ D | B:C), posteriorFeature(x, function(d) d["D", "B"] == 1 &&
    d["D", "C"] == 1))
  ## weights: each distinct DAG counted as often as sampled
  x2 <- sample4(dags4[c(1, 2, 2, 2)])
  expect_equal(posteriorFeature(x2, function(d) identical(unname(d), unname(dags4[[2]]))), 0.75)
  ## errors
  expect_error(posteriorFeature(x, function(d) NA), "TRUE or FALSE")
  expect_error(posteriorFeature(x, function(d) c(TRUE, FALSE)), "TRUE or FALSE")
  expect_error(posteriorFeature(x, function(d) 1), "TRUE or FALSE")
  expect_error(posteriorFeature(x, "D|B"), "formula, a matrix or a function")
  expect_error(posteriorFeature(x, D ~ B), "one-sided")
  expect_error(posteriorFeature(x, ~ A | A), "does not specify any arc")
  expect_error(posteriorFeature(x, matrix(2, 4, 4)), "entries should be")
  expect_error(posteriorFeature(x, matrix(0, 3, 3)), "square matrix")
  expect_error(posteriorFeature(list(dags = x$dags), ~ D | B), "class 'mcmcabn'")
})

test_that("posteriorGraphs() tabulates the DAGs and their classes", {
  ## a sample with repetitions: DAG k occurs (k %% 3) + 1 times
  idx <- rep(seq_along(dags4), (seq_along(dags4) %% 3) + 1)
  x <- sample4(dags4[idx])
  n <- length(idx)
  g <- posteriorGraphs(x)
  expect_identical(attr(g, "type"), "dag")
  expect_equal(nrow(g), length(dags4))
  expect_equal(sum(g$frequency), 1)
  expect_true(all(diff(g$count) <= 0))
  gr <- attr(g, "graphs")
  expect_identical(dimnames(gr)[1:2], list(c("A", "B", "C", "D"), c("A", "B", "C", "D")))
  k <- sapply(seq_len(nrow(g)), function(r)
    which(sapply(dags4, function(d) identical(unname(d), unname(gr[, , r])))))
  expect_equal(g$count, as.vector((k %% 3) + 1))
  expect_equal(g$score, sapply(dags4[k], score4))
  expect_equal(g$arcs, sapply(dags4[k], sum))
  expect_equal(g$first, match(k, idx))

  ## classes: the same partition as the definition (skeleton and v-structures)
  check.classes <- function(x, ok) {
    cl <- posteriorGraphs(x, "mpdag")
    expect_identical(attr(cl, "type"), "mpdag")
    idx.ok <- which(ok)
    sampled <- match(apply(x$dags, 3, paste, collapse = ""),
      sapply(dags4, function(d) paste(unname(d), collapse = "")))
    expect_equal(sort(cl$count), sort(as.vector(table(cls4[sampled]))))
    expect_equal(sum(cl$frequency), 1)
    for (r in seq_len(nrow(cl))) {
      k <- sampled[cl$first[r]]
      in.class <- sampled[cls4[sampled] == cls4[k]]
      expect_equal(cl$count[r], length(in.class))
      expect_equal(cl$n.dags[r], length(unique(in.class)))
      expect_equal(cl$score.min[r], min(sapply(dags4[in.class], score4)))
      expect_equal(cl$score.max[r], max(sapply(dags4[in.class], score4)))
      expect_equal(unname(attr(cl, "graphs")[, , r]), unname(mpdag4(k, ok)))
      m <- mpdag4(k, ok)
      expect_equal(cl$edges[r], sum((m + t(m)) > 0) / 2)
      expect_equal(cl$undirected[r], sum(m == 1 & t(m) == 1) / 2)
    }
  }
  check.classes(x, rep(TRUE, length(dags4)))
  ban <- matrix(0L, 4, 4)
  ban[2, 1] <- ban[4, 3] <- 1L      # A -> B and C -> D banned
  ok <- sapply(dags4, function(d) all(d[ban == 1] == 0))
  check.classes(sample4(dags4[ok], banned = ban), ok)
  ## objects of version 1.0.0 (without the constraints): DAGs only
  old <- mcmc.2par.asia
  old[c("dag.banned", "dag.retained", "max.parents")] <- NULL
  expect_equal(sum(posteriorGraphs(old)$count), dim(old$dags)[3])
  expect_error(posteriorGraphs(old, "mpdag"), "before version 1.1.0")
  expect_error(posteriorGraphs(x, "mpdag", max.parents = "strict"), "not implemented")
})

test_that("posteriorGraphs(): cumulative frequency, log Bayes factor and window", {
  idx <- rep(seq_along(dags4), (seq_along(dags4) %% 3) + 1)
  x <- sample4(dags4[idx])
  sc <- sapply(dags4, score4)
  for (type in c("dag", "mpdag")) {
    g <- posteriorGraphs(x, type)
    expect_equal(g$cumulative, cumsum(g$frequency))
    expect_equal(g$cumulative[nrow(g)], 1)
    ## log Bayes factor against the best sampled DAG (for a class: its best DAG)
    best <- if (type == "dag") g$score else g$score.max
    expect_equal(g$log.bf, max(sc) - best)
    expect_equal(min(g$log.bf), 0)
    for (w in c(0, 0.5, 2, Inf)) {
      gw <- posteriorGraphs(x, type, window = w)
      keep <- g$log.bf <= w
      expect_equal(gw$frequency, g$frequency[keep])
      expect_equal(gw$first, g$first[keep])
      expect_equal(gw$cumulative, cumsum(g$frequency[keep]))
      expect_identical(rownames(gw), as.character(seq_len(sum(keep))))
      expect_equal(attr(gw, "graphs"), attr(g, "graphs")[, , keep, drop = FALSE])
    }
  }
  expect_equal(nrow(posteriorGraphs(x, window = 0)), 1)
  ## bic, aic, mdl: smaller is better, log target -score/2
  xb <- x
  xb$score <- "bic"
  xb$scores <- -2 * x$scores
  gb <- posteriorGraphs(xb)
  expect_equal(gb$log.bf, posteriorGraphs(x)$log.bf)
  expect_equal(posteriorGraphs(xb, "mpdag")$log.bf, posteriorGraphs(x, "mpdag")$log.bf)
  for (w in list(-1, NA, c(1, 2), "1")) {
    expect_error(posteriorGraphs(x, window = w), "non-negative number")
  }
})

test_that("posteriorGraphs(): exact class posterior and max.parents flag (four nodes)", {
  cache <- abnCache.sim4
  key <- paste(cache$children, apply(cache$node.defn, 1, paste, collapse = ""))
  lpost <- sapply(dags4, function(d) {
    sum(cache$mlik[match(paste(1:4, apply(d, 1, paste, collapse = "")), key)]) -
      sum(lchoose(3, rowSums(d)))
  })
  post <- exp(lpost - max(lpost))
  exact <- tapply(post / sum(post), cls4, sum)
  out <- mcmcabn(cache, mcmc.scheme = c(20001, 0, 1000), seed = 1)
  cl <- posteriorGraphs(out, "mpdag")
  sampled <- match(apply(out$dags[, , cl$first], 3, paste, collapse = ""),
    sapply(dags4, function(d) paste(unname(d), collapse = "")))
  expect_lt(max(abs(cl$frequency - exact[cls4[sampled]])), 0.03)
  ## flag: classes that contain DAGs with more parents than a per-node max.parents allows
  mp <- c(1L, 1L, 2L, 2L)
  ok <- sapply(dags4, function(d) all(rowSums(d) <= mp))
  x <- sample4(dags4[ok], max.parents = mp)
  expect_warning(cl <- posteriorGraphs(x, "mpdag", max.parents = "flag"), "classes contain")
  k <- which(ok)[cl$first]
  expect_identical(cl$max.parents.split, unname(sapply(k, function(j)
    any(sapply(members4(j, rep(TRUE, length(dags4))), function(d) any(rowSums(d) > mp))))))
  expect_true(any(cl$max.parents.split))
  x2 <- sample4(dags4[sapply(dags4, function(d) all(rowSums(d) <= 2))], max.parents = rep(2L, 4))
  expect_silent(cl2 <- posteriorGraphs(x2, "mpdag", max.parents = "flag"))
  expect_false(any(cl2$max.parents.split))
  expect_null(posteriorGraphs(x2, "dag", max.parents = "flag")$max.parents.split)
})

test_that("the shipped asia samples contain the constraints", {
  for (x in list(mcmc.2par.asia, mcmc.4par.asia)) {
    v <- names(x$data.dists)
    expect_identical(x$dag.banned, matrix(0L, 8, 8, dimnames = list(v, v)))
    expect_identical(x$dag.retained, matrix(0L, 8, 8, dimnames = list(v, v)))
    expect_equal(sum(posteriorGraphs(x, "mpdag")$count), dim(x$dags)[3])
  }
  expect_identical(mcmc.2par.asia$max.parents, setNames(rep(2L, 8), names(dist.asia)))
  expect_identical(mcmc.4par.asia$max.parents, setNames(rep(4L, 8), names(dist.asia)))
})

test_that("a single node", {
  ## abn cannot build such a cache, but a hand-built one must work
  c1 <- list(children = 1L, node.defn = matrix(0, 1, 1, dimnames = list(NULL, "A")), mlik = -10,
    data.dists = list(A = "binomial"), max.parents = 0)
  for (st in list("random", "hc")) {
    o <- mcmcabn(c1, mcmc.scheme = c(5, 1, 2), start.dag = st, prob.rev = 0.3, prob.mbr = 0.3)
    expect_equal(o$scores, rep(-10, 5))
  }
  o <- mcmcabnHeated(c1, mcmc.scheme = c(5, 1, 2), prob.rev = 0.3, prob.mbr = 0.3)
  expect_equal(dim(o$dags), c(1, 1, 5))
  expect_equal(c(posteriorEdges(o)), 0)
})

test_that("exact transition kernels leave the (tempered) posterior invariant", {
  ## 3 nodes, all 25 DAGs, complete cache with random local scores; the kernels of MC3, REV
  ## and MBR are built from all random choices of the moves (as in the validation vignette)
  ## and must satisfy detailed balance w.r.t. (score x prior)^heating; the acceptance
  ## probabilities reported by REV() and MBR() must be those of the kernel
  ns <- asNamespace("mcmcabn")
  p <- 3
  nd <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  ch <- rep(1:p, each = 8)
  nd <- nd[rep(1:8, p), ]
  ok <- nd[cbind(seq_along(ch), ch)] == 0
  set.seed(11)
  cache <- list(children = ch[ok], node.defn = unname(nd[ok, ]),
    mlik = round(rnorm(sum(ok), sd = 2), 3))
  sc <- cbind(cache$node.defn, cache$mlik)
  Z <- matrix(0, p, p)
  ## all DAGs on 3 nodes
  all.g <- lapply(0:63, function(k) {
    d <- matrix(0, p, p)
    d[row(d) != col(d)] <- (k %/% 2^(0:5)) %% 2
    d
  })
  dags <- all.g[vapply(all.g, ns$isAcyclic, logical(1))]
  expect_equal(length(dags), 25)
  key <- function(d) paste(d, collapse = "")
  keys <- vapply(dags, key, "")
  idx <- function(d) match(key(d), keys)
  M <- length(dags)
  lscore <- vapply(dags, function(d) ns$scoreDag(d, cache, sc), numeric(1))
  pd <- matrix(c(0.5, 0.9, 0.2, 0.1, 0.5, 0.7, 0.5, 0.3, 0.5), p, p)
  settings <- list(list(pc = 2, lam = NULL, pd = NULL, h = 1),
    list(pc = 3, lam = 2, pd = pd, h = 1),
    list(pc = 2, lam = NULL, pd = NULL, h = 0.5))
  for (st in settings) {
    lprior <- vapply(dags, ns$logPriorDag, numeric(1), st$pc, st$lam, st$pd)
    lp <- st$h * (lscore + lprior)
    post <- exp(lp - max(lp))
    post <- post / sum(post)
    draws <- function(v, dag, include = NULL) {
      cand <- ns$localCandidates(v, sc, cache, p, include = include,
        exclude = ns$dagDescendants(dag, v))
      w <- ns$localLogWeights(cand, v, st$h, st$pc, st$lam, st$pd)
      list(parents = cand$parents, logq = w - ns$logSumExp(w))
    }
    acc.of <- new.env()   # acceptance probabilities of the transitions a -> b
    add <- function(K, a, b, lq.f, lq.r) {
      acc <- exp(min(0, lp[b] - lp[a] + lq.r - lq.f))
      ab <- paste(a, b)
      acc.of[[ab]] <- c(acc.of[[ab]], acc)
      K[a, b] <- K[a, b] + exp(lq.f) * acc
      K[a, a] <- K[a, a] + exp(lq.f) * (1 - acc)
      K
    }
    ## MC3
    rev.type <- c(removal = "addition", addition = "removal", reversal = "reversal")
    K.mc3 <- matrix(0, M, M)
    for (a in 1:M) {
      types <- ns$mc3MoveTypes(dags[[a]], p, 2)
      for (t in types) {
        nbs <- ns$mc3Neighbours(dags[[a]], t, Z, Z, 2)
        if (!length(nbs)) {
          K.mc3[a, a] <- K.mc3[a, a] + 1 / length(types)
          next
        }
        for (g in nbs) {
          K.mc3 <- add(K.mc3, a, idx(g), -log(length(types)) - log(length(nbs)),
            -log(length(ns$mc3MoveTypes(g, p, 2))) -
              log(length(ns$mc3Neighbours(g, rev.type[[t]], Z, Z, 2))))
        }
      }
    }
    ## REV
    K.rev <- matrix(0, M, M)
    for (a in 1:M) {
      G <- dags[[a]]
      E <- ns$revArcs(G, Z, Z)
      if (!nrow(E)) {
        K.rev[a, a] <- 1
        next
      }
      for (e in 1:nrow(E)) {
        j <- E[e, 1]
        i <- E[e, 2]
        M.dot <- G
        M.dot[c(i, j), ] <- 0
        d.i <- draws(i, M.dot, include = j)
        for (m in seq_len(nrow(d.i$parents))) {
          M.cross <- M.dot
          M.cross[i, ] <- d.i$parents[m, ]
          d.j <- draws(j, M.cross)
          for (k in seq_len(nrow(d.j$parents))) {
            G.new <- M.cross
            G.new[j, ] <- d.j$parents[k, ]
            r.j <- draws(j, M.dot, include = i)
            back <- M.dot
            back[j, ] <- G[j, ]
            r.i <- draws(i, back)
            K.rev <- add(K.rev, a, idx(G.new), -log(nrow(E)) + d.i$logq[m] + d.j$logq[k],
              -log(nrow(ns$revArcs(G.new, Z, Z))) +
                r.j$logq[ns$rowMatch(r.j$parents, G[j, ])] +
                r.i$logq[ns$rowMatch(r.i$parents, G[i, ])])
          }
        }
      }
    }
    ## MBR
    perms <- function(v) {
      if (length(v) <= 1) return(list(v))
      do.call(c, lapply(seq_along(v), function(k) lapply(perms(v[-k]), function(r) c(v[k], r))))
    }
    complete <- function(i, dag, sigma, logq) {
      if (!length(sigma)) return(list(list(dag = dag, logq = logq)))
      d <- draws(sigma[1], dag, include = i)
      do.call(c, lapply(seq_len(nrow(d$parents)), function(m) {
        dag2 <- dag
        dag2[sigma[1], ] <- d$parents[m, ]
        complete(i, dag2, sigma[-1], logq + d$logq[m])
      }))
    }
    logq.of <- function(i, G0, sigma, target) {
      dag <- G0
      lq <- 0
      for (v in c(i, sigma)) {
        d <- draws(v, dag, include = if (v == i) NULL else i)
        lq <- lq + d$logq[ns$rowMatch(d$parents, target[v, ])]
        dag[v, ] <- target[v, ]
      }
      lq
    }
    K.mbr <- matrix(0, M, M)
    for (a in 1:M) {
      G <- dags[[a]]
      for (i in 1:p) {
        chl <- which(G[, i] == 1)
        G0 <- G
        G0[i, ] <- 0
        G0[chl, -i] <- 0
        orders <- perms(chl)
        for (sigma in orders) {
          d <- draws(i, G0)
          for (m in seq_len(nrow(d$parents))) {
            G1 <- G0
            G1[i, ] <- d$parents[m, ]
            for (prop in complete(i, G1, sigma, d$logq[m])) {
              K.mbr <- add(K.mbr, a, idx(prop$dag), -log(p) - log(length(orders)) + prop$logq,
                -log(p) - log(length(orders)) + logq.of(i, G0, sigma, G))
            }
          }
        }
      }
    }
    for (K in list(K.mc3, K.rev, K.mbr)) {
      expect_equal(rowSums(K), rep(1, M), tolerance = 1e-12)
      flow <- post * K
      expect_lt(max(abs(flow - t(flow))), 1e-14)
    }
    ## the moves of the package: accepted proposals have the acceptance of the kernel
    n.checked <- 0
    for (move in c("REV", "MBR")) {
      for (a in 1:M) {
        for (s in 1:15) {
          set.seed(s)
          out <- ns[[move]](p, dags[[a]], Z, Z, 2, sc, cache, "mlik", FALSE, st$h, st$pc,
            st$lam, st$pd)
          b <- idx(out$dag.tmp)
          if (out$rejection == 0 && b != a) {
            expect_true(any(abs(acc.of[[paste(a, b)]] - out$alpha) < 1e-10))
            n.checked <- n.checked + 1
          }
        }
      }
    }
    expect_gt(n.checked, 100)
  }
})

# delete file temporary file
if (file.exists("model.bug")) {
  file.remove("model.bug")
}
