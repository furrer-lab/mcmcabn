## Script to make the data of the package (run from the package root directory).
library(abn)
library(mcmcabn)

## asia: data of Lauritzen and Spiegelhalter (1988), as provided by bnlearn (5000 observations)
data(asia, package = "bnlearn")
colnames(asia) <- c("Asia", "Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either",
  "XRay", "Dyspnea")
dist.asia <- list(Asia = "binomial", Smoking = "binomial", Tuberculosis = "binomial",
  LungCancer = "binomial", Bronchitis = "binomial", Either = "binomial", XRay = "binomial",
  Dyspnea = "binomial")
save("asia", "dist.asia", file = "data/asia.rda", compress = "xz")

## Score caches and samples: from a random subsample of 1000 observations. With all 5000 the
## posterior is concentrated on a few DAGs that differ only in the direction of some arcs; with
## 1000 several arcs have posterior probabilities between 0.1 and 0.9.
set.seed(1)
asia.sub <- asia[sample(nrow(asia), 1000), ]
stopifnot(all(sapply(asia.sub, function(x) min(table(x))) > 0))

abnCache.2par.asia <- buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 2)
abnCache.4par.asia <- buildScoreCache(data.df = asia.sub, data.dists = dist.asia,
  max.parents = 4)

mcmc.2par.asia <- mcmcabn(score.cache = abnCache.2par.asia, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random", prob.rev = 0.03,
  prob.mbr = 0.03, prior.choice = 2)
mcmc.4par.asia <- mcmcabn(score.cache = abnCache.4par.asia, score = "mlik",
  mcmc.scheme = c(1000, 99, 1000), seed = 42, start.dag = "random", prob.rev = 0.03,
  prob.mbr = 0.03, prior.choice = 2)

save("abnCache.2par.asia", "abnCache.4par.asia", "mcmc.2par.asia", "mcmc.4par.asia",
  file = "data/mcmc_asia.rda", compress = "xz")

## sim5: synthetic data of the validation vignette, 75 observations from the DAG
## A -> B, A -> C, B -> D, C -> D, D -> E (A, C, D binary, B, E Gaussian)
set.seed(11)
n <- 75
A <- rbinom(n, 1, 0.5)
B <- rnorm(n, -0.7 + 1.4 * A)
C <- rbinom(n, 1, ifelse(A == 1, 0.25, 0.75))
D <- rbinom(n, 1, plogis(-0.5 + 1.2 * B - 1.5 * C))
E <- rnorm(n, 1.2 * D)
sim5 <- data.frame(A = factor(A), B, C = factor(C), D = factor(D), E)
dist.sim5 <- list(A = "binomial", B = "gaussian", C = "binomial", D = "binomial",
  E = "gaussian")
dag.sim5 <- matrix(0, 5, 5, dimnames = list(names(sim5), names(sim5)))
dag.sim5["B", "A"] <- dag.sim5["C", "A"] <- dag.sim5["D", "B"] <- dag.sim5["D", "C"] <-
  dag.sim5["E", "D"] <- 1
## abnCache.sim4: score cache (mlik, all parent sets) of the first four nodes A, B, C, D of
## sim5, used by the vignette with four nodes (built here: buildScoreCache() needs INLA)
abnCache.sim4 <- buildScoreCache(data.df = sim5[, 1:4], data.dists = dist.sim5[1:4],
  max.parents = 3)
save("sim5", "dist.sim5", "dag.sim5", "abnCache.sim4", file = "data/sim5.rda", compress = "xz")
