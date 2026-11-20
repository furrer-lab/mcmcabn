###############################################################################
## test.R ---
## Author          : Gilles Kratzer
## Document created: 25/02/2019
###############################################################################

##Purpose: Test the mcmcabn software

Sys.setenv("R_TESTS" = "")
#library(testthat)
#library(abn)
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

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##General tests
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

context("General tests")

test_that("mc3",{

  #add arrow
  dist <- list(A="binomial",
               B="binomial",
               C="binomial",
               D="binomial",
               E="binomial")

  data.param <- matrix(data = c(0,0,0.9,0,0,0.9,0,0.9,0,0.9,0,0,0,0,0,0,0,0,0,0.9,0,0,0.9,0,0.9),nrow = 5L,ncol = 5L,byrow = T)

  diag(data.param)<-0.5
  colnames(data.param) <- rownames(data.param) <- names(dist)

#  out.sim.0 <- simulateAbn(data.dists = dist,n.chains = 1,n.adapt = 1000,n.thin = 1,n.iter = 1000,data.param = 0.4*data.param, simulate = TRUE,seed = 132,verbose = FALSE)

  object <- patchSimulateAbn(data.dists = dist, data.param = 0.4*data.param)
  out.sim.0 <- simulateAbn(object = object, n.chains = 1L, n.adapt = 1000L, n.thin = 1L, n.iter = 1000L, seed = 132L)

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist,  max.parents = 3)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
                  score = "mlik",
                  data.dists = dist,
                  max.parents = 3,
                  mcmc.scheme = c(50,0,0),
                  seed = 42,
                  verbose = FALSE,
                  start.dag = "random",
                  prob.rev = 0,
                  prob.mbr = 0,
                  prior.choice = 1,heating = 0.5)

  dag <- mostProbable(score.cache = bsc.compute.0,prior.choice = 1)
  expect_equal(max(mc3.out$scores),fitAbn(object = dag)$mlik)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
                     score = "mlik",
                     data.dists = dist,
                     max.parents = 3,
                     mcmc.scheme = c(50,0,0),
                     seed = 465,
                     verbose = FALSE,
                     start.dag = "random",
                     prob.rev = 0,
                     prob.mbr = 0,
                     prior.choice = 2)

  dag <- mostProbable(score.cache = bsc.compute.0,prior.choice = 2)
  expect_equal(max(mc3.out$scores),fitAbn(object = dag)$mlik, tol=0.0001)

  #test influence of user define prior
  data.param.eq <- matrix(data = 0,nrow = 5,ncol = 5)
  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
                     score = "mlik",
                     data.dists = dist,
                     max.parents = 3,
                     mcmc.scheme = c(100,0,0),
                     seed = 165654,
                     verbose = FALSE,
                     start.dag = "random",
                     prob.rev = 0,
                     prob.mbr = 0,
                     prior.dag = data.param.eq,
                     prior.lambda = 10000,
                     prior.choice = 3)

  expect_false(table(apply(mc3.out$dags,3, sum))[1]<50)

  data.param.eq <- matrix(data = 1,nrow = 5,ncol = 5)
  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
                     score = "mlik",
                     data.dists = dist,
                     max.parents = 3,
                     mcmc.scheme = c(1000,0,0),
                     seed = 42,
                     verbose = FALSE,
                     start.dag = "random",
                     prob.rev = 0,
                     prob.mbr = 0,
                     prior.dag = data.param.eq,
                     prior.lambda = 5,
                     prior.choice = 3)

  expect_false(table(apply(mc3.out$dags,3, sum))[1]>500)

})

test_that("REV",{

  dist <- list(A="binomial",
               B="binomial",
               C="binomial",
               D="binomial",
               E="binomial")

  data.param <- matrix(data = c(0,0.9,0,0.9,0,0,0,0,0,0,0.9,0.9,0,0,0,0,0,0,0.9,0,0,0,0,0.9,0),nrow = 5L,ncol = 5L,byrow = T)

  diag(data.param)<-0.5
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist,data.param = 0.4*data.param)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L, n.adapt = 1000L, n.thin = 1L, n.iter = 1000L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist,  max.parents = 3)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
                     score = "mlik",
                     data.dists = dist,
                     max.parents = 3,
                     mcmc.scheme = c(100,0,0),
                     seed = 23213,
                     verbose = FALSE,
                     start.dag = "random",
                     prob.rev = 0.5,
                     prob.mbr = 0,
                     prior.choice = 1)

  dag <- mostProbable(score.cache = bsc.compute.0,prior.choice = 1)
  expect_equal(max(mc3.out$scores),fitAbn(object = dag)$mlik)

  expect_silent(a<-mcmcabn(score.cache = bsc.compute.0,
                        score = "mlik",
                        data.dists = dist,
                        max.parents = 3,
                        mcmc.scheme = c(100,0,0),
                        seed = 32132,
                        verbose = FALSE,
                        start.dag = "random",
                        prob.rev = 1,
                        prob.mbr = 0,
                        prior.choice = 1))

  ##test theoretical

  dist <- list(A="binomial",
               B="binomial",
               C="binomial")

  data.param <- matrix(data = c(0,1,0,0,0,0,0,0,0),nrow = 3L,ncol = 3L,byrow = TRUE)

  diag(data.param) <- 1
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist,data.param = 0.4*data.param)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L, n.adapt = 1000L, n.thin = 1L, n.iter = 10L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist,  max.parents = 2)

  #
  start.m <- matrix(data = c(0,0,0,1,0,0,0,0,0),nrow = 3L,ncol = 3L,byrow = TRUE)

  retain.m <- matrix(data = c(0,0,0,0,0,0,0,0,0),nrow = 3L,ncol = 3L,byrow = TRUE)

  ban.m <- matrix(data = c(0,0,0,0,0,0,0,0,0),nrow = 3L,ncol = 3L,byrow = TRUE)

  colnames(start.m) <- rownames(start.m) <- names(dist)

  tmp <- bsc.compute.0$node.defn[, 1:3]
  colnames(tmp) <- 1:3
  sc <- cbind(tmp, bsc.compute.0[["mlik"]])

  mcmcabn:::REV(n.var = 3L,dag.tmp = start.m,retain = retain.m,ban = ban.m,max.parents = 3,sc = sc,score.cache = bsc.compute.0,score = -10,verbose = TRUE,heating = 1)

  start.m <- matrix(data = c(0,1,0,1,0,1,0,0,0),nrow = 3L,ncol = 3L,byrow = TRUE)

  mcmcabn:::REV(n.var = 3L,dag.tmp = start.m,retain = retain.m,ban = ban.m,max.parents = 3,sc = sc,score.cache = bsc.compute.0,score = -10,verbose = TRUE,heating = 1)
  })

test_that("MBR",{

  dist <- list(A="binomial",
               B="binomial",
               C="binomial",
               D="binomial",
               E="binomial")

  data.param <- matrix(data = c(0,0,0.9,0.9,0,0,0.9,0,0,0.9,0,0,0,0,0,0,0,0,0,0.9,0,0,0,0,0),nrow = 5L,ncol = 5L,byrow = T)

  diag(data.param)<-0.5
  colnames(data.param) <- rownames(data.param) <- names(dist)

  object <- patchSimulateAbn(data.dists = dist,data.param = 0.4*data.param)
  out.sim.0 <- invisible(simulateAbn(object, n.chains = 1L, n.adapt = 1000L, n.thin = 1L, n.iter = 1000L, seed = 132L))

  bsc.compute.0 <- buildScoreCache(data.df = out.sim.0, data.dists = dist,  max.parents = 3)

  mc3.out <- mcmcabn(score.cache = bsc.compute.0,
                     score = "mlik",
                     data.dists = dist,
                     max.parents = 3,
                     mcmc.scheme = c(100,0,0),
                     seed = 23213,
                     verbose = FALSE,
                     start.dag = "random",
                     prob.rev = 0,
                     prob.mbr = 0.1,
                     prior.choice = 2)

  dag <- mostProbable(score.cache = bsc.compute.0,prior.choice = 1)
  expect_equal(max(mc3.out$scores),fitAbn(object = dag)$mlik)

  expect_silent(mcmcabn(score.cache = bsc.compute.0,
                        score = "mlik",
                        data.dists = dist,
                        max.parents = 3,
                        mcmc.scheme = c(100,0,0),
                        seed = 32132,
                        verbose = FALSE,
                        start.dag = "random",
                        prob.rev = 0,
                        prob.mbr = 1,
                        prior.choice = 1))

})

test_that("mcmcabn",{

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

  ## score must be in the cache; mcmc.scheme whole numbers with >= 1 returned DAG; start.dag type
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "bic", data.dists = dist,
                       max.parents = 2, mcmc.scheme = c(5,0,0), prior.choice = 1), "does not contain 'bic'")
  for (ms in list(c(0,0,0), c(2.5,0,0), c(2,0,NA), c(2,0)))
    expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                         max.parents = 2, mcmc.scheme = ms, prior.choice = 1), "MCMC scheme")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = 2, mcmc.scheme = c(5,0,0), start.dag = "Random", prior.choice = 1),
               "start.dag should be")

  ## non-finite local scores in the cache are an error
  for (v in c(NA, NaN, -Inf, Inf)) {
    bsc.nf <- bsc.compute.0; bsc.nf$mlik[3] <- v
    expect_error(mcmcabn(score.cache = bsc.nf, score = "mlik", data.dists = dist, max.parents = 2,
                         mcmc.scheme = c(5,0,0), prior.choice = 1), "non-finite")
  }

  ## a parent set missing from the cache is an error (it used to get score +Inf)
  bsc.inc <- bsc.compute.0
  drop <- which(bsc.inc$children == 2 & rowSums(bsc.inc$node.defn) == 1 & bsc.inc$node.defn[, 1] == 1)
  bsc.inc$node.defn <- bsc.inc$node.defn[-drop, ]; bsc.inc$children <- bsc.inc$children[-drop]
  bsc.inc$mlik <- bsc.inc$mlik[-drop]
  expect_error(mcmcabn(score.cache = bsc.inc, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(200,5,0), seed = 1, prior.choice = 1, prob.rev = 0, prob.mbr = 0),
               "the cache is incomplete")

  ## data.dists must name the variables of the cache in the cache's order
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = rev(dist),
                       max.parents = 2, mcmc.scheme = c(5,0,0), prior.choice = 1), "same order")

  ## max.parents must agree with the cache (scalar, per-node vector, list or NULL)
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

  ## start.dag must be acyclic
  st <- matrix(0, 5, 5, dimnames = list(names(dist), names(dist)))
  st[2, 1] <- st[3, 2] <- 1
  expect_silent(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                        max.parents = 2, mcmc.scheme = c(5,0,0), start.dag = st, prior.choice = 1))
  st[1, 3] <- 1
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist,
                       max.parents = 2, mcmc.scheme = c(5,0,0), start.dag = st, prior.choice = 1),
               "acyclic")

  ## named start.dag / prior.dag are matched by names, not by position
  st[1, 3] <- 0
  pd <- matrix(0.5, 5, 5, dimnames = list(names(dist), names(dist))); pd["C", "B"] <- 0; pd["E", "D"] <- 1
  perm <- c(5, 3, 1, 4, 2)
  run <- function(s, d) mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                                mcmc.scheme = c(10,1,0), seed = 5, start.dag = s, prior.dag = d)
  expect_identical(run(st, pd)$dags, run(st[perm, perm], pd[perm, perm])$dags)
  expect_identical(run(st, pd)$dags, run(st, unname(pd))$dags)
  bad <- st; colnames(bad)[1] <- "a"
  expect_error(run(bad, pd), "names of the variables")

  ## start DAG within the support of a cache with retained / banned arcs
  ret <- matrix(0, 5, 5, dimnames = list(names(dist), names(dist)))
  ret["B", "A"] <- ret["C", "B"] <- ret["D", "C"] <- 1
  ban <- 0 * ret; ban["A", "E"] <- 1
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
  st <- ret; st["A", "E"] <- 1
  expect_error(mcmcabn(score.cache = bsc.ret, score = "bic", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), start.dag = st, prior.choice = 1),
               "not in the score cache")

  ## start.dag = "hc" with bic: the best hill-climbing result (smallest bic) is used
  bsc.mle <- buildScoreCache(data.df = out.sim.0, data.dists = dist, max.parents = 2, method = "mle")
  hc <- searchHeuristic(score.cache = bsc.mle, score = "bic", num.searches = 100, max.steps = 500, seed = 1)
  out <- mcmcabn(score.cache = bsc.mle, score = "bic", data.dists = dist, max.parents = 2,
                 mcmc.scheme = c(1,0,0), seed = 1, start.dag = "hc", prior.choice = 1)
  expect_equal(out$scores[1], -min(unlist(hc$scores)))

  ## user prior: prior.dag required for prior.choice = 3 and checked
  pd <- matrix(0.5, 5, 5)
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.choice = 3), "requires prior.dag")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = pd[, 1:4]), "squared numeric matrix")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = as.data.frame(pd)), "squared numeric matrix")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = 4 * pd), "from zero to one")
  expect_error(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                       mcmc.scheme = c(2,0,0), prior.dag = pd, prior.lambda = -1), "non-negative")
  ## a given prior.dag overrides an explicit prior.choice (warning); prior.lambda alone is ignored
  expect_warning(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                         mcmc.scheme = c(2,0,0), prior.dag = pd, prior.choice = 1), "user prior")
  expect_silent(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                        mcmc.scheme = c(2,0,0), prior.dag = pd))
  expect_warning(mcmcabn(score.cache = bsc.compute.0, score = "mlik", data.dists = dist, max.parents = 2,
                         mcmc.scheme = c(2,0,0), prior.lambda = 2), "ignored without prior.dag")

  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "blabla",
                       data.dists = dist,
                       max.parents = 2,
                       mcmc.scheme = c(5,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = 0,
                       prob.mbr = 0,
                       prior.choice = 1))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "mlik",
                       data.dists = unname(dist),
                       max.parents = 2,
                       mcmc.scheme = c(5,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = 0,
                       prob.mbr = 0,
                       prior.choice = 1))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "mlik",
                       data.dists = unname(dist),
                       max.parents = 0,
                       mcmc.scheme = c(5,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = 0,
                       prob.mbr = 0,
                       prior.choice = 1))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "mlik",
                       data.dists = dist,
                       max.parents = 0,
                       mcmc.scheme = c(-1,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = 0,
                       prob.mbr = 0,
                       prior.choice = 1))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "mlik",
                       data.dists = dist,
                       max.parents = 2,
                       mcmc.scheme = c(1,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = 0,
                       prob.mbr = 0,
                       prior.choice = 15))

  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "mlik",
                       data.dists = dist,
                       max.parents = 2,
                       mcmc.scheme = c(1,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = -0.1,
                       prob.mbr = 0,
                       prior.choice = 1))


  expect_error(mcmcabn(score.cache = bsc.compute.0,
                       score = "mlik",
                       data.dists = dist,
                       max.parents = 2,
                       mcmc.scheme = c(1,0,0),
                       seed = 2343,
                       verbose = FALSE,
                       start.dag = "random",
                       prob.rev = -0.1,
                       prob.mbr = 0,
                       prior.choice = 1))

##asia
  #data(asia)

  dist.asia <- list(Asia = "binomial",
                    Smoking = "binomial",
                    Tuberculosis = "binomial",
                    LungCancer = "binomial",
                    Bronchitis = "binomial",
                    Either = "binomial",
                    XRay = "binomial",
                    Dyspnea = "binomial")

  colnames(asia) <- c("Asia","Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either", "XRay", "Dyspnea")


  bsc.compute.asia <- buildScoreCache(data.df = asia,
                                      data.dists = dist.asia,
                                      max.parents = 2)


  mcmc.out.asia <- mcmcabn(score.cache = bsc.compute.asia,
                           score = "mlik",
                           data.dists = dist.asia,
                           max.parents = 2,
                           mcmc.scheme = c(500,0,0),
                           seed = 45235,
                           verbose = FALSE,
                           start.dag = "random",
                           prob.rev = 0.2,
                           prob.mbr = 0.2,
                           prior.choice = 1,heating = 0.7)


  #maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.asia)
  expect_equal(max(mcmc.out.asia$scores),fitAbn(object = dag)$mlik)

  mcmc.out.asia <- mcmcabn(score.cache = bsc.compute.asia,
                           score = "mlik",
                           data.dists = dist.asia,
                           max.parents = 2,
                           mcmc.scheme = c(150,0,0),
                           seed = 124019,
                           verbose = FALSE,
                           start.dag = "hc",
                           prob.rev = 0.2,
                           prob.mbr = 0.2,
                           prior.choice = 1,heating = 0.7)

  expect_equal(max(mcmc.out.asia$scores),fitAbn(object = dag)$mlik)

  ## marks datasets

  #data(marks)

  dist.marks <- list(MECH = "gaussian",
                    VECT = "gaussian",
                    ALG = "gaussian",
                    ANL = "gaussian",
                    STAT = "gaussian")

  #colnames(asia) <- c("Asia","Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either", "XRay", "Dyspnea")


  bsc.compute.marks <- buildScoreCache(data.df = marks,
                                      data.dists = dist.marks,
                                      max.parents = 2)


  mcmc.out.marks <- mcmcabn(score.cache = bsc.compute.marks,
                           score = "mlik",
                           data.dists = dist.marks,
                           max.parents = 2,
                           mcmc.scheme = c(150,0,0),
                           seed = 789,
                           verbose = FALSE,
                           start.dag = "random",
                           prob.rev = 0.1,
                           prob.mbr = 0.1,
                           prior.choice = 2)


  #maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.marks)
  expect_equal(max(mcmc.out.marks$scores),fitAbn(object = dag)$mlik)

  ##tests
  #data(gaussian.test)

  dist.gaussian.test <- list(A = "gaussian",
                     B = "gaussian",
                     C = "gaussian",
                     D = "gaussian",
                     E = "gaussian",
                     G = "gaussian",
                     H ="gaussian")

  colnames(gaussian.test) <- c("A","B","C","D","E","G","H")

  bsc.compute.gaussian.test <- buildScoreCache(data.df = gaussian.test,
                                       data.dists = dist.gaussian.test,
                                       max.parents = 2)


  mcmc.out.gaussian.test <- mcmcabn(score.cache = bsc.compute.gaussian.test,
                            score = "mlik",
                            data.dists = dist.gaussian.test,
                            max.parents = 2,
                            mcmc.scheme = c(1500,0,0),
                            seed = 148695,
                            verbose = FALSE,
                            start.dag = "random",
                            prob.rev = 0.2,
                            prob.mbr = 0.2,
                            prior.choice = 2)



  #maximum scoring network using exact search (not MCMC based)
  dag <- mostProbable(score.cache = bsc.compute.gaussian.test)
  expect_equal(max(mcmc.out.gaussian.test$scores),fitAbn(object = dag)$mlik, tol=10)

  })

test_that("query",{

  #data(gaussian.test)

  dist.gaussian.test <- list(A = "gaussian",
                             B = "gaussian",
                             C = "gaussian",
                             D = "gaussian",
                             E = "gaussian",
                             G = "gaussian",
                             H ="gaussian")

  colnames(gaussian.test) <- c("A","B","C","D","E","G","H")

  bsc.compute.gaussian.test <- buildScoreCache(data.df = gaussian.test,
                                               data.dists = dist.gaussian.test,
                                               max.parents = 2)


  mcmc.out.gaussian.test <- mcmcabn(score.cache = bsc.compute.gaussian.test,
                                    score = "mlik",
                                    data.dists = dist.gaussian.test,
                                    max.parents = 2,
                                    mcmc.scheme = c(100,0,0),
                                    seed = 623178,
                                    verbose = FALSE,
                                    start.dag = "random",
                                    prob.rev = 0.1,
                                    prob.mbr = 0.1,
                                    prior.choice = 2)

expect_true(is.matrix(query(mcmcabn = mcmc.out.gaussian.test)))

expect_equal(query(mcmcabn = mcmc.out.gaussian.test)[1,2],query(mcmcabn = mcmc.out.gaussian.test,formula = ~A|B))
expect_equal(query(mcmcabn = mcmc.out.gaussian.test)[2,3],query(mcmcabn = mcmc.out.gaussian.test,formula = ~B|C))
expect_equal(query(mcmcabn = mcmc.out.gaussian.test)[6,1],query(mcmcabn = mcmc.out.gaussian.test,formula = ~G|A))

## named query matrix is matched by names
vv <- names(dist.gaussian.test); qm <- matrix(0, 7, 7, dimnames = list(vv, vv)); qm["A", "B"] <- 1
expect_equal(query(mcmcabn = mcmc.out.gaussian.test, formula = qm[7:1, 7:1]),
             query(mcmcabn = mcmc.out.gaussian.test, formula = ~A|B))

## malformed formulas are errors, not silently ignored terms
expect_error(query(mcmcabn = mcmc.out.gaussian.test, formula = ~A), "child|parent", fixed = TRUE)
expect_error(query(mcmcabn = mcmc.out.gaussian.test, formula = ~A|B + C), "child|parent", fixed = TRUE)
expect_error(query(mcmcabn = mcmc.out.gaussian.test, formula = ~A|B - C), "child|parent", fixed = TRUE)
expect_error(query(mcmcabn = mcmc.out.gaussian.test, formula = ~A|A), "does not specify any arc")
})

test_that("mcmcabnHeated",{
#data(asia)

dist.asia <- list(Asia = "binomial",
                  Smoking = "binomial",
                  Tuberculosis = "binomial",
                  LungCancer = "binomial",
                  Bronchitis = "binomial",
                  Either = "binomial",
                  XRay = "binomial",
                  Dyspnea = "binomial")

colnames(asia) <- c("Asia","Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either", "XRay", "Dyspnea")


bsc.compute.asia <- buildScoreCache(data.df = asia,
                                    data.dists = dist.asia,
                                    max.parents = 2)


mcmc.out.asia <- CoupledHeatedmcmcabn(score.cache = bsc.compute.asia,
                         score = "mlik",
                         data.dists = dist.asia,
                         max.parents = 2,
                         mcmc.scheme = c(2000,0,0),
                         seed = 9,
                         verbose = FALSE,
                         start.dag = "random",
                         prob.rev = 0.1,
                         prob.mbr = 0.1,
                         prior.choice = 1,heating = 5,n.chains = 4)

#maximum scoring network using exact search (not MCMC based)
dag <- mostProbable(score.cache = bsc.compute.asia)
expect_equal(max(mcmc.out.asia$score.coupled),fitAbn(object = dag)$mlik, tol=5)


dist.marks <- list(MECH = "gaussian",
                   VECT = "gaussian",
                   ALG = "gaussian",
                   ANL = "gaussian",
                   STAT = "gaussian")

#colnames(asia) <- c("Asia","Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either", "XRay", "Dyspnea")


bsc.compute.marks <- buildScoreCache(data.df = marks,
                                     data.dists = dist.marks,
                                     max.parents = 2)


mcmc.out.marks <- CoupledHeatedmcmcabn(score.cache = bsc.compute.marks,
                          score = "mlik",
                          data.dists = dist.marks,
                          max.parents = 2,
                          mcmc.scheme = c(1000,0,0),
                          seed = 415654,
                          verbose = FALSE,
                          start.dag = "random",
                          prob.rev = 0.1,
                          prob.mbr = 0.1,n.chains = 4,heating = 5,
                          prior.choice = 1)

#maximum scoring network using exact search (not MCMC based)
dag <- mostProbable(score.cache = bsc.compute.marks)
expect_equal(max(mcmc.out.marks$scores),fitAbn(object = dag)$mlik, tol = 0.5)

})

test_that("swap acceptance includes the structural prior", {
  ## two DAGs with equal scores but different priors, inverse temperatures 1 and 0.5:
  ## the swap is accepted with min(1, exp((beta1 - beta2) * (lpost2 - lpost1)))
  g1 <- matrix(0, 3, 3)
  g2 <- g1; g2[2, 1] <- g2[3, 1] <- 1
  dags <- array(c(g1, g2), dim = c(3, 3, 2))
  scores <- c(-10, -10)
  beta <- c(1, 0.5)
  pd <- matrix(0.5, 3, 3); pd[2, 1] <- pd[3, 1] <- 0.9
  for (pc in 1:3) {
    lp <- sapply(1:2, function(k) mcmcabn:::log.prior.dag(dags[, , k], pc, 2, pd))
    lpost <- mcmcabn:::.chain.log.post(dags, scores, pc, 2, pd)
    expect_equal(lpost, scores + lp)
    expect_equal(mcmcabn:::.swap.alpha(lpost, beta, c(1, 2)), min(1, exp((beta[1] - beta[2]) * (lp[2] - lp[1]))))
    expect_equal(mcmcabn:::.swap.alpha(lpost, beta, c(2, 1)), min(1, exp((beta[2] - beta[1]) * (lp[1] - lp[2]))))
  }
  ## user prior favouring g2: moving g2 into the cold chain is always accepted, the reverse is not
  lpost <- mcmcabn:::.chain.log.post(dags, scores, 3, 2, pd)
  expect_equal(mcmcabn:::.swap.alpha(lpost, beta, c(1, 2)), 1)
  expect_lt(mcmcabn:::.swap.alpha(lpost[2:1], beta, c(1, 2)), 1)
})

test_that("scalar max.parents in internal helpers", {
  d <- matrix(0, 4, 4); d[2, 1] <- d[3, 1] <- 1
  Z <- matrix(0, 4, 4)
  for (mv in c("addition", "removal", "reversal"))
    expect_identical(mcmcabn:::mc3.neighbours(d, mv, Z, Z, 2), mcmcabn:::mc3.neighbours(d, mv, Z, Z, rep(2, 4)))
  expect_identical(mcmcabn:::mc3.move.types(d, 4, 2), mcmcabn:::mc3.move.types(d, 4, rep(2, 4)))
  set.seed(1); r1 <- mcmcabn:::random.start.dag(4, 2, Z, Z)
  set.seed(1); r2 <- mcmcabn:::random.start.dag(4, rep(2, 4), Z, Z)
  expect_identical(r1, r2)
})

test_that("indexed score cache gives the same lookups", {
  C <- mcmcabn::abnCache.4par.asia
  sc <- cbind(C$node.defn, C$mlik)
  Ci <- C; Ci$index.mcmcabn <- mcmcabn:::.cache.index(sc, C$children, 8)
  set.seed(1)
  for (r in 1:20) {
    d <- mcmcabn:::random.start.dag(8, 4, matrix(0, 8, 8), matrix(0, 8, 8))
    expect_identical(mcmcabn:::score.dag(d, Ci, sc), mcmcabn:::score.dag(d, C, sc))
    v <- sample(8, 1); inc <- setdiff(sample(8, 1), v); exc <- setdiff(sample(8, 2), c(v, inc))
    expect_identical(mcmcabn:::local.candidates(v, sc, Ci, 8, include = inc, exclude = exc),
                     mcmcabn:::local.candidates(v, sc, C, 8, include = inc, exclude = exc))
  }
})

test_that("local scores kept by the moves equal a full rescoring", {
  C <- mcmcabn::abnCache.4par.asia
  sc <- cbind(C$node.defn, C$mlik)
  C$index.mcmcabn <- mcmcabn:::.cache.index(sc, C$children, 8)
  Z <- matrix(0, 8, 8)
  set.seed(2)
  dag <- mcmcabn:::random.start.dag(8, 4, Z, Z)
  local <- mcmcabn:::local.scores(dag, C, sc)
  score <- mcmcabn:::score.dag(dag, C, sc)
  for (s in 1:60) {
    mv <- c("MC3", "REV", "MBR")[s %% 3 + 1]
    out <- switch(mv,
      MC3 = mcmcabn:::MC3(8, dag, Z, Z, rep(4, 8), sc, C, score, 2, NULL, NULL, FALSE, 0.5, local = local),
      REV = mcmcabn:::REV(8, dag, Z, Z, rep(4, 8), sc, C, score, FALSE, 0.5, 2, local = local),
      MBR = mcmcabn:::MBR(8, dag, Z, Z, rep(4, 8), sc, C, score, FALSE, 0.5, 2, local = local))
    dag <- out$dag.tmp; local <- out$local; score <- out$score
    expect_identical(local, mcmcabn:::local.scores(dag, C, sc))
    expect_identical(score, mcmcabn:::score.dag(dag, C, sc))
  }
})

test_that("MC3 move counting equals the reference neighbourhoods", {
  ## all DAGs on 4 nodes; mc3.moves() + mc3.apply() must give exactly the neighbours of
  ## mc3.neighbours(), in the same order
  p <- 4; off <- which(diag(p) == 0)
  dags <- Filter(mcmcabn:::is.acyclic, lapply(0:(2^length(off) - 1), function(code) {
    d <- matrix(0, p, p); d[off] <- (code %/% 2^(seq_along(off) - 1)) %% 2; d }))
  expect_equal(length(dags), 543)
  Z <- matrix(0, p, p)
  R1 <- Z; R1[2, 1] <- 1
  B1 <- Z; B1[1, 3] <- 1; B1[4, 2] <- 1; B1[3, 4] <- 1
  for (d in dags) for (mv in c("addition", "removal", "reversal"))
    for (cn in list(list(Z, Z, 3), list(R1, B1, c(1, 3, 2, 1)))) {
      if (any(d[cn[[1]] == 1] != 1) || any(d[cn[[2]] == 1] == 1)) next
      V <- which(t(mcmcabn:::mc3.moves(d, mv, cn[[1]], cn[[2]], cn[[3]])), arr.ind = TRUE)
      new <- lapply(seq_len(nrow(V)), function(k) mcmcabn:::mc3.apply(d, mv, a = V[k, 2], b = V[k, 1]))
      expect_identical(new, mcmcabn:::mc3.neighbours(d, mv, cn[[1]], cn[[2]], cn[[3]]))
    }
})

test_that("n.chains", {
  abnCache.2par.asia <- mcmcabn::abnCache.2par.asia
  dists <- list(Asia = "binomial", Smoking = "binomial", Tuberculosis = "binomial", LungCancer = "binomial",
                Bronchitis = "binomial", Either = "binomial", XRay = "binomial", Dyspnea = "binomial")
  for (n in list(2.5, NA, c(2, 3), 1))
    expect_error(CoupledHeatedmcmcabn(abnCache.2par.asia, "mlik", dists, 2, c(2, 0, 0), n.chains = n), "n.chains")
})

test_that("reported alpha, rejection and heating", {
  abnCache.2par.asia <- mcmcabn::abnCache.2par.asia
  dists <- list(Asia = "binomial", Smoking = "binomial", Tuberculosis = "binomial", LungCancer = "binomial",
                Bronchitis = "binomial", Either = "binomial", XRay = "binomial", Dyspnea = "binomial")
  ## coupled sampler: alpha and rejection refer to the same (cold chain) move
  h <- CoupledHeatedmcmcabn(abnCache.2par.asia, "mlik", dists, 2, c(100, 5, 20), seed = 3,
                            heating = 5, prob.rev = 0.1, prob.mbr = 0.1)
  expect_true(all(h$alpha[-1][h$rejection[-1] == 0] > 0))
  expect_true(all(h$alpha[-1][h$rejection[-1] == 1] < 1))
  ## swap acceptance per pair of chains
  expect_equal(dim(h$swap.acceptance), c(4, 4))
  expect_equal(h$swap.acceptance, t(h$swap.acceptance))
  expect_true(all(h$swap.acceptance >= 0 & h$swap.acceptance <= 1, na.rm = TRUE))
  h0 <- CoupledHeatedmcmcabn(abnCache.2par.asia, "mlik", dists, 2, c(20, 0, 0), seed = 3, heating = 0)
  expect_true(all(h0$swap.acceptance == 1, na.rm = TRUE))   # equal temperatures: always accepted
  ## heating schedule: the first returned DAG is the state after the burn-in
  m <- mcmcabn(abnCache.2par.asia, "mlik", dists, 2, c(5, 0, 10), seed = 3, heating = 25)
  expect_equal(m$heating[1:2], 1 / c(25 - 10 + 1, 25 - 11 + 1))
})

#delete file temporary file
if (file.exists("model.bug")) {
  file.remove("model.bug")}
