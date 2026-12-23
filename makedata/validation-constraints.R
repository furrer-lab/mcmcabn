## Validation of the sampler with banned and retained arcs (external review, C5)
##
## Exact checks on the synthetic problem of the validation vignette, but with a score cache
## restricted by banned/retained arcs:
##  1. exact transition kernels of MC3, REV, MBR and mixtures on a 4-node subproblem:
##     stationarity, detailed balance, no inadmissible DAG proposed;
##  2. MCMC frequencies against the exact posterior on the 5-node problem (TV distance).
## Results are documented in dev/Improvements.md (item 3).
##
## Run from the package root with the current version of mcmcabn installed:
##   Rscript makedata/validation-constraints.R
## (about 5 s for part 1 and 15 min for part 2).

library(mcmcabn)
library(abn)
ns <- asNamespace("mcmcabn")

## data, score cache and enumeration helpers of the validation vignette
## (chunks 'data' to 'enumerate' of vignettes/src/mcmcabn-validation.Rmd)
vig <- tempfile(fileext = ".R")
invisible(knitr::purl("vignettes/src/mcmcabn-validation.Rmd", output = vig, quiet = TRUE))
code <- readLines(vig)
from <- grep("^## ----data-", code)
to <- grep("^## ----topdags", code) - 1
draw.dag <- function(...) invisible(NULL)   # figures of the vignette are not needed here
eval(parse(text = code[from:to]))   # defines dat, dists, p, cache, codes, logscore, ...

##-------------------------------------------------------------------------
## 1. Exact transition kernels, 4-node subproblem
##-------------------------------------------------------------------------

R4 <- matrix(0, 4, 4); R4[2, 1] <- 1                   # retained A -> B
B4 <- matrix(0, 4, 4); B4[1, 3] <- 1; B4[4, 2] <- 1   # banned C -> A, B -> D
nd <- cache$node.defn; chl <- cache$children
admissible <- function(r, R, B) all(nd[r, which(R[chl[r], ] == 1)] == 1) && all(nd[r, which(B[chl[r], ] == 1)] == 0)
keep <- chl <= 4 & nd[, 5] == 0 & sapply(seq_len(nrow(nd)), function(r) chl[r] > 4 || admissible(r, R4, B4))
cache4 <- list(children = chl[keep], node.defn = nd[keep, 1:4], mlik = cache$mlik[keep])
p4 <- 4
codes4 <- enumerate.dags(p4)
lp4 <- dag.logscores(codes4, cache4, p4)
codes4 <- codes4[!is.na(lp4)]; lp4 <- lp4[!is.na(lp4)]  # admissible DAGs only
dags4 <- lapply(codes4, code.to.dag, p = p4)
post4 <- normalize(lp4)
M4 <- length(codes4)
idx4 <- function(d) {
  k <- match(dag.to.code(d), codes4)
  if (is.na(k)) stop("inadmissible DAG proposed")
  k
}
sc4 <- cbind(cache4$node.defn, cache4$mlik)
draws <- function(v, dag, include = NULL) {
  cand <- ns$localCandidates(v, sc4, cache4, p4, include = include,
                              exclude = ns$dagDescendants(dag, v))
  if (nrow(cand$parents) == 0) return(list(parents = cand$parents, logq = numeric(0)))  # no admissible set
  w <- ns$localLogWeights(cand, v, 1, 1)
  list(parents = cand$parents, logq = w - ns$logSumExp(w))
}
add.transition <- function(K, a, b, log.q.fwd, log.q.rev) {
  acc <- exp(min(0, lp4[b] - lp4[a] + log.q.rev - log.q.fwd))
  K[a, b] <- K[a, b] + exp(log.q.fwd) * acc
  K[a, a] <- K[a, a] + exp(log.q.fwd) * (1 - acc)
  K
}

## MC3
reverse.type <- c(removal = "addition", addition = "removal", reversal = "reversal")
K.mc3 <- matrix(0, M4, M4)
for (a in 1:M4) {
  types <- ns$mc3MoveTypes(dags4[[a]], p4, 3)
  for (t in types) {
    nbs <- ns$mc3Neighbors(dags4[[a]], t, R4, B4, 3)
    if (!length(nbs)) { K.mc3[a, a] <- K.mc3[a, a] + 1 / length(types); next }
    for (g in nbs)
      K.mc3 <- add.transition(K.mc3, a, idx4(g),
        log.q.fwd = -log(length(types)) - log(length(nbs)),
        log.q.rev = -log(length(ns$mc3MoveTypes(g, p4, 3))) -
                    log(length(ns$mc3Neighbors(g, reverse.type[[t]], R4, B4, 3))))
  }
}

## REV
K.rev <- matrix(0, M4, M4)
for (a in 1:M4) {
  G <- dags4[[a]]
  E <- ns$revArcs(G, R4, B4)
  if (!nrow(E)) { K.rev[a, a] <- 1; next }
  for (e in 1:nrow(E)) {
    j <- E[e, 1]; i <- E[e, 2]
    M.dot <- G; M.dot[c(i, j), ] <- 0
    d.i <- draws(i, M.dot, include = j)
    for (m in seq_len(nrow(d.i$parents))) {
      M.cross <- M.dot; M.cross[i, ] <- d.i$parents[m, ]
      d.j <- draws(j, M.cross)
      for (k in seq_len(nrow(d.j$parents))) {
        G.new <- M.cross; G.new[j, ] <- d.j$parents[k, ]
        r.j <- draws(j, M.dot, include = i)
        back <- M.dot; back[j, ] <- G[j, ]
        r.i <- draws(i, back)
        K.rev <- add.transition(K.rev, a, idx4(G.new),
          log.q.fwd = -log(nrow(E)) + d.i$logq[m] + d.j$logq[k],
          log.q.rev = -log(nrow(ns$revArcs(G.new, R4, B4))) +
                      r.j$logq[ns$rowMatch(r.j$parents, G[j, ])] +
                      r.i$logq[ns$rowMatch(r.i$parents, G[i, ])])
      }
    }
  }
}

## MBR
complete <- function(i, dag, sigma, logq) {
  if (!length(sigma)) return(list(list(dag = dag, logq = logq)))
  d <- draws(sigma[1], dag, include = i)
  do.call(c, lapply(seq_len(nrow(d$parents)), function(m) {
    dag2 <- dag; dag2[sigma[1], ] <- d$parents[m, ]
    complete(i, dag2, sigma[-1], logq + d$logq[m]) }))
}
logq.of <- function(i, G0, sigma, target) {
  dag <- G0; lq <- 0
  for (v in c(i, sigma)) {
    d <- draws(v, dag, include = if (v == i) NULL else i)
    lq <- lq + d$logq[ns$rowMatch(d$parents, target[v, ])]
    dag[v, ] <- target[v, ]
  }
  lq
}
K.mbr <- matrix(0, M4, M4)
for (a in 1:M4) {
  G <- dags4[[a]]
  for (i in 1:p4) {
    ch <- which(G[, i] == 1)
    G0 <- G; G0[i, ] <- 0; G0[ch, -i] <- 0
    orders <- permutations(ch)
    for (sigma in orders) {
      d <- draws(i, G0)
      for (m in seq_len(nrow(d$parents))) {
        G1 <- G0; G1[i, ] <- d$parents[m, ]
        for (prop in complete(i, G1, sigma, d$logq[m]))
          K.mbr <- add.transition(K.mbr, a, idx4(prop$dag),
            log.q.fwd = -log(p4) - log(length(orders)) + prop$logq,
            log.q.rev = -log(p4) - log(length(orders)) + logq.of(i, G0, sigma, G))
      }
    }
  }
}

## With constraints REV and MBR may find no admissible parent set; the sampler then stays.
## This 'no move' mass is not generated above and goes on the diagonal.
no.move <- function(K) { diag(K) <- diag(K) + 1 - rowSums(K); K }
K.rev <- no.move(K.rev); K.mbr <- no.move(K.mbr)

reachable <- function(K, from) {
  r <- from
  repeat { r.new <- unique(c(r, which(colSums(K[r, , drop = FALSE] > 0) > 0)))
           if (length(r.new) == length(r)) return(r); r <- r.new }
}
check <- function(K) {
  flow <- post4 * K
  ev <- sort(Mod(eigen(K, only.values = TRUE)$values), decreasing = TRUE)
  c(stationarity = max(abs(post4 %*% K - post4)),
    detailed.balance = max(abs(flow - t(flow))),
    reachable = length(reachable(K, which.max(post4))),
    relaxation.time = 1 / (1 - ev[2]))
}
kernels <- list("MC3" = K.mc3, "REV" = K.rev, "MBR" = K.mbr,
                "0.8 MC3 + 0.1 REV + 0.1 MBR" = 0.8 * K.mc3 + 0.1 * K.rev + 0.1 * K.mbr,
                "0.5 MC3 + 0.5 MBR" = 0.5 * K.mc3 + 0.5 * K.mbr)
cat("1. Exact kernels, retained A -> B, banned C -> A, B -> D:", M4, "admissible DAGs\n")
print(signif(t(sapply(kernels, check)), 3))
## stop if the samplers' kernels are not exact
stopifnot(sapply(kernels, function(K) all(check(K)[1:2] < 1e-12)))

##-------------------------------------------------------------------------
## 2. MCMC against the exact posterior, 5-node problem
##-------------------------------------------------------------------------

vars <- names(dat)
ret <- matrix(0, p, p, dimnames = list(vars, vars)); ret["B", "A"] <- 1
ban <- 0 * ret; ban["A", "C"] <- ban["D", "E"] <- ban["B", "D"] <- 1
keep <- sapply(seq_len(nrow(nd)), function(r) admissible(r, ret, ban))
cc <- list(children = chl[keep], node.defn = nd[keep, ], mlik = cache$mlik[keep],
           data.dists = cache$data.dists, dag.retained = ret, dag.banned = ban)
ls2 <- dag.logscores(codes, cc, p); ok <- !is.na(ls2); codes2 <- codes[ok]
log.prior <- function(pc, lam = NULL, pd = NULL)
  sapply(codes2, function(cd) ns$logPriorDag(code.to.dag(cd, p), pc, lam, pd))
pd <- matrix(0.5, p, p, dimnames = list(vars, vars)); pd["D", "C"] <- 0; pd["E", "B"] <- 1
post <- list(KS = normalize(ls2[ok] + log.prior(2)), user = normalize(ls2[ok] + log.prior(3, 1, pd)))
cat("\n2. Exact posterior, retained A -> B, banned C -> A, E -> D, B -> D:", length(codes2),
    "admissible DAGs, effective number (Koivisto prior)", round(1 / sum(post$KS^2), 1), "\n")

tv <- function(o, target, ms) {
  s <- match(apply(o$dags[, , -1], 3, dag.to.code), codes2)
  d <- o$dags[, , -1]
  stopifnot(!anyNA(s), all(d[rep(ret == 1, dim(d)[3])] == 1), all(d[rep(ban == 1, dim(d)[3])] == 0))
  sapply(ms, function(m) 0.5 * sum(abs(tabulate(s[1:m], length(codes2)) / m - target)))
}
tv.iid <- function(N, target) {
  set.seed(1)
  mean(replicate(10, { x <- sample(length(target), N, TRUE, target)
                       0.5 * sum(abs(tabulate(x, length(target)) / N - target)) }))
}
N <- 20000; ms <- c(5000, 20000)
res <- rbind("i.i.d. reference" = sapply(ms, tv.iid, target = post$KS))
run <- function(pr, pm, target = post$KS, ...)
  tv(mcmcabn(cc, "mlik", NULL, c(N, 0, 500), seed = 1, prob.rev = pr, prob.mbr = pm, ...), target, ms)
res <- rbind(res,
  "MC3 only" = run(0, 0, prior.choice = 2),
  "MC3 + REV (0.3)" = run(0.3, 0, prior.choice = 2),
  "MC3 + MBR (0.3)" = run(0, 0.3, prior.choice = 2),
  "all moves (0.1/0.1)" = run(0.1, 0.1, prior.choice = 2),
  "all moves, user prior" = run(0.1, 0.1, target = post$user, prior.dag = pd, prior.lambda = 1, prior.choice = 3),
  "coupled, 3 chains" = tv(mcmcabnHeated(cc, "mlik", NULL, c(N, 0, 500), seed = 1,
                                                prob.rev = 0.1, prob.mbr = 0.1, prior.choice = 2,
                                                heating = 0.5, n.chains = 3), post$KS, ms))
colnames(res) <- paste("TV at N =", ms)
print(round(res, 3))
