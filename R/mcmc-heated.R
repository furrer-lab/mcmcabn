## -------------------------------------------------------------------------
## Coupled heated MCMC procedure
## -------------------------------------------------------------------------

mcmcabnHeated <- function(
  score.cache = NULL,
  score = "mlik",
  max.parents = NULL,
  mcmc.scheme = c(1000, 15, 4000),
  seed = 42,
  verbose = FALSE,
  start.dag = NULL,
  prior.dag = NULL,
  prior.lambda = NULL,
  prob.rev = 0.05,
  prob.mbr = 0.05,
  heating = 1,
  n.chains = 4,
  prior.choice = 2) {
  ## input checks

  checked <- .testsMcmcabn(score.cache, max.parents, mcmc.scheme, seed, verbose, start.dag,
    prior.dag, prior.lambda, prob.rev, prob.mbr, prior.choice, heating, coupled = TRUE)
  max.parents <- checked$max.parents
  data.dists <- checked$data.dists
  score.cache <- checked$score.cache
  start.dag <- checked$start.dag
  prior.dag <- checked$prior.dag
  if (!is.numeric(n.chains) || length(n.chains) != 1 || !is.finite(n.chains) ||
    n.chains != round(n.chains) || n.chains < 2) {
    stop("n.chains should be a whole number; coupled heated MCMC runs should have two chains ",
      "at minimum.")
  }

  ## end of tests

  ## format
  if (!is.character(score) || length(score) != 1) {
    stop("score should be one of: bic, aic, mdl or mlik.")
  }
  score <- c("bic", "aic", "mdl", "mlik")[pmatch(tolower(score), c("bic", "aic", "mdl", "mlik"))]
  if (score %!in% c("bic", "aic", "mdl", "mlik")) {
    stop("A method should be provided and be one of: bic, aic, mdl or mlik.")
  }
  if (length(score.cache[[score]]) != nrow(score.cache$node.defn)) {
    stop("The score cache does not contain '", score, "' scores ",
      "(see 'method' in abn::buildScoreCache()).")
  }
  ## all local scores must be finite: NA/NaN/Inf give NA/Inf DAG scores (MC3) and NA
  ## proposal weights (REV, MBR)
  bad <- !is.finite(score.cache[[score]])
  if (any(bad)) {
    stop("The score cache contains ", sum(bad), " non-finite '", score,
      "' score(s) (NA, NaN or Inf), for node(s) ",
      paste(unique(names(data.dists)[score.cache$children[bad]]), collapse = ", "),
      ". These parent sets have to be (re)computed.")
  }
  score.name <- score
  if (is.matrix(prior.dag)) {
    if (!missing(prior.choice) && prior.choice != 3) {
      warning("prior.dag is given: the user prior (prior.choice = 3) is used instead of ",
        "prior.choice = ", prior.choice, ".")
    }
    prior.choice <- 3
  }
  if (is.null(prior.dag) && !is.null(prior.lambda)) {
    warning("prior.lambda is ignored without prior.dag.")
  }
  if (is.matrix(prior.dag) && is.null(prior.lambda)) {
    prior.lambda <- 1
  }

  n.var <- length(data.dists)

  prob.mc3 <- 1 - (prob.rev + prob.mbr)

  ## output
  out.dags <- array(data = NA, dim = c(n.var, n.var, mcmc.scheme[1]))
  out.scores <- array(data = NA, dim = c(mcmc.scheme[1]))

  out.scores.coupled <- array(data = NA, dim = c(mcmc.scheme[1], n.chains))

  out.alpha <- array(data = NA, dim = c(mcmc.scheme[1]))
  out.method <- array(data = NA, dim = c(mcmc.scheme[1]))
  out.rejection <- array(data = NA, dim = c(mcmc.scheme[1]))
  out.swap <- rep(NA, mcmc.scheme[1])
  heating.para <- array(data = NA, dim = c(n.chains))
  ## proposed and accepted swaps per pair of chains (after burn-in)
  swap.proposed <- swap.accepted <- matrix(0, n.chains, n.chains)
  ## proposed, accepted and unavailable moves per type, phase and chain (all steps)
  moves <- array(0, dim = c(3, 3, 2, n.chains), dimnames = list(c("MC3", "REV", "MBR"),
    c("proposed", "accepted", "unavailable"), c("burnin", "sampling"), 1:n.chains))

  ## seeding
  set.seed(seed = seed)

  ## structural restriction

  retain <- score.cache$dag.retained
  ban <- score.cache$dag.banned

  if(is.null(retain)){
    retain <- matrix(data = 0, nrow = n.var, ncol = n.var)
  }

  if(is.null(ban)){
    ban <- matrix(data = 0, nrow = n.var, ncol = n.var)
  }


  ## local scores: node.defn (parent indicators) and the log target of each parent set;
  ## abn stores bic, aic and mdl on the deviance scale (-2 log L + penalty): the log target
  ## is -score/2. Scores are reported on the scale of the cache.
  sc <- cbind(score.cache$node.defn,
    if (score %in% c("bic", "aic", "mdl")) -score.cache[[score]] / 2 else score.cache[[score]])
  ## the log target of every DAG and the differences of log targets must be finite
  .checkLogTarget(sc[, n.var + 1], score.cache$children, n.var, prior.choice, prior.lambda)
  ## index of the cache for the moves (Improvements 5.a)
  score.cache$index.mcmcabn <- .cacheIndex(sc, score.cache$children, n.var)

  ## Initializing matrix
  dag.tmp <- matrix(data = 0, nrow = n.var, ncol = n.var)

  ## start random matrix
  if (is.null(start.dag)) {
    start.dag <- "random"
  }
  if (is.character(start.dag) && start.dag == "random") {
    dag.tmp <- randomStartDag(n.var, max.parents, retain, ban)
  }

  if (is.character(start.dag) && start.dag == "hc") {
    dag.tmp <- hillClimbDag(n.var, retain, ban, max.parents, score.cache, sc, prior.choice,
      prior.lambda, prior.dag)
  }

  if (is.matrix(start.dag)) {
    dag.tmp <- 1 * start.dag
    colnames(dag.tmp) <- rownames(dag.tmp) <- 1:n.var
  }


  ## scoring init: every parent set of the start DAG must be in the cache
  .checkStartSupport(dag.tmp, score.cache, sc, names(data.dists))
  score.init <- scoreDag(dag.tmp, score.cache, sc)

  ## local scores of the current DAG (Improvements 5.b)
  local <- localScores(dag.tmp, score.cache, sc)

  ## out
  out.dags[, , 1] <- dag.tmp

  out.scores[1] <- score <- score.init

  out.scores.coupled[1, ] <- rep(score.init, n.chains)

  ## the first element is the state at the end of the burn-in: no move belongs to it
  out.alpha[1] <- alpha <- NA

  out.method[1] <- NA

  out.rejection[1] <- NA

  for (j in 1:n.chains) {
    heating.para[j] <- 1 / (1 + heating * (j - 1))
  }


  ## start mcmc search
  if (verbose) {
    cat("Start MCMC burn in \n")
  }

  j <- 1

  tmp.dag <- array(data = NA, dim = c(n.var, n.var, n.chains))
  tmp.scores <- array(data = NA, dim = c(n.chains))
  tmp.alpha <- array(data = NA, dim = c(n.chains))
  tmp.rejection <- array(data = NA, dim = c(n.chains))
  tmp.method <- array(data = NA, dim = c(n.chains))

  # init
  tmp.dag[, , ] <- dag.tmp
  tmp.scores[] <- score.init
  tmp.local <- matrix(local, n.var, n.chains)

  while (j <= mcmc.scheme[3]) {
    ## method choice:

    for (c in 1:n.chains) {
      heating <- heating.para[c]
      dag.tmp <- matrix(tmp.dag[, , c], n.var, n.var)
      local <- tmp.local[, c]
      score <- tmp.scores[c]

      method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1,
        prob = c(prob.mc3, prob.rev, prob.mbr))

      switch(method.choice, MC3 = {
        out <- MC3(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
          prior.choice, prior.lambda, prior.dag, verbose, heating, local = local)
        tmp.dag[, , c] <- out$dag.tmp
        tmp.local[, c] <- out$local
        tmp.scores[c] <- out$score
      }, REV = {
        if (verbose) {
          print("REV move")
        }
        out <- REV(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
          verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
        tmp.dag[, , c] <- out$dag.tmp
        tmp.local[, c] <- out$local
        tmp.scores[c] <- out$score
      }, MBR = {
        if (verbose) {
          print("MBR move")
        }
        out <- MBR(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
          verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
        tmp.dag[, , c] <- out$dag.tmp
        tmp.local[, c] <- out$local
        tmp.scores[c] <- out$score
      })
      moves[method.choice, , "burnin", c] <- moves[method.choice, , "burnin", c] +
        c(1, 1 - out$rejection, !out$available)
    }# eof: multiple heated chains

    ## swap between two randomly chosen chains
    rand.chains <- sample(x = 1:n.chains, 2)

    alpha <- .swapAlpha(.chainLogPost(tmp.dag, tmp.scores, prior.choice, prior.lambda, prior.dag),
      heating.para, rand.chains)

    if (runif(1) < alpha) {
      rc <- rand.chains
      tmp.dag[, , rc] <- tmp.dag[, , rev(rc)]
      tmp.scores[rc] <- tmp.scores[rev(rc)]
      tmp.local[, rc] <- tmp.local[, rev(rc)]
    }
    j <- j + 1
  }  # EOF Burn in

  out.scores[1] <- tmp.scores[1]

  out.scores.coupled[1, ] <- tmp.scores

  out.dags[, , 1] <- tmp.dag[, , 1]

  ### EOF: Burn-in phase!

  if (verbose) {
    cat("Start MCMC search \n")
  }
  for (mcmc.search in seq_len(mcmc.scheme[1] - 1)) {
    if (verbose) {
      cat("processing search ...", mcmc.search, "\n")
    }

    ## start blind search
    j <- 0


    while (j <= mcmc.scheme[2]) {
      for (c in 1:n.chains) {
        heating <- heating.para[c]
        dag.tmp <- matrix(tmp.dag[, , c], n.var, n.var)
        local <- tmp.local[, c]
        score <- tmp.scores[c]

        ## move type drawn for each chain, as in the burn-in
        method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1,
          prob = c(prob.mc3, prob.rev, prob.mbr))
        tmp.method[c] <- method.choice

        switch(method.choice, MC3 = {
          out <- MC3(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
            prior.choice, prior.lambda, prior.dag, verbose, heating, local = local)
          tmp.dag[, , c] <- out$dag.tmp
          tmp.local[, c] <- out$local
          tmp.scores[c] <- out$score
          tmp.alpha[c] <- out$alpha
          tmp.rejection[c] <- out$rejection
        }, REV = {
          if (verbose) {
            print("REV move")
          }
          out <- REV(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
            verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
          tmp.dag[, , c] <- out$dag.tmp
          tmp.local[, c] <- out$local
          tmp.scores[c] <- out$score
          tmp.alpha[c] <- out$alpha
          tmp.rejection[c] <- out$rejection
        }, MBR = {
          if (verbose) {
            print("MBR move")
          }
          out <- MBR(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
            verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
          tmp.dag[, , c] <- out$dag.tmp
          tmp.local[, c] <- out$local
          tmp.scores[c] <- out$score
          tmp.alpha[c] <- out$alpha
          tmp.rejection[c] <- out$rejection
        })
        moves[method.choice, , "sampling", c] <- moves[method.choice, , "sampling", c] +
          c(1, 1 - out$rejection, !out$available)
      }# eof: multiple heated chains

      ## swap between two randomly chosen chains
      rand.chains <- sample(x = 1:n.chains, 2)

      alpha <- .swapAlpha(.chainLogPost(tmp.dag, tmp.scores, prior.choice, prior.lambda, prior.dag),
        heating.para, rand.chains)


      swap.proposed[rand.chains[1], rand.chains[2]] <-
        swap.proposed[rand.chains[1], rand.chains[2]] + 1
      ## only the states are exchanged: method, alpha and rejection describe the local move
      ## made at each temperature; 'swap.cold' records whether the cold chain got its state
      ## from another chain
      swap.cold <- FALSE
      if (runif(1) < (alpha)) {
        swap.accepted[rand.chains[1], rand.chains[2]] <-
          swap.accepted[rand.chains[1], rand.chains[2]] + 1
        storage.tmp1 <- tmp.dag[, , rand.chains[1]]
        storage.tmp2 <- tmp.scores[rand.chains[1]]
        storage.tmp4 <- tmp.local[, rand.chains[1]]

        tmp.dag[, , rand.chains[1]] <- tmp.dag[, , rand.chains[2]]
        tmp.scores[rand.chains[1]] <- tmp.scores[rand.chains[2]]
        tmp.local[, rand.chains[1]] <- tmp.local[, rand.chains[2]]

        tmp.dag[, , rand.chains[2]] <- storage.tmp1
        tmp.scores[rand.chains[2]] <- storage.tmp2
        tmp.local[, rand.chains[2]] <- storage.tmp4
        swap.cold <- 1 %in% rand.chains
      }

      j <- j + 1
    }  # EOF mcmc search


    out.dags[, , mcmc.search + 1] <- tmp.dag[, , 1]

    out.scores[mcmc.search + 1] <- tmp.scores[1]

    ## type, acceptance probability and rejection of the last local move of the cold chain
    ## (as in mcmcabn()), and whether a swap then gave the cold chain another state
    out.alpha[mcmc.search + 1] <- tmp.alpha[1]

    out.method[mcmc.search + 1] <- tmp.method[1]

    out.rejection[mcmc.search + 1] <- tmp.rejection[1]

    out.swap[mcmc.search + 1] <- swap.cold

    out.scores.coupled[mcmc.search + 1, ] <- tmp.scores
  }  # EOF mcmc search

  out.scores.coupled <- data.frame(out.scores.coupled)
  ## share of accepted swaps per (unordered) pair of chains; NA if never proposed
  swap.proposed <- swap.proposed + t(swap.proposed)
  swap.accepted <- swap.accepted + t(swap.accepted)
  swap.acceptance <- ifelse(swap.proposed > 0, swap.accepted / swap.proposed, NA)
  dimnames(swap.acceptance) <- list(1:n.chains, 1:n.chains)
  names(out.scores.coupled) <- 1:n.chains
  ## report scores on the scale of the cache, as abn::searchHeuristic() and abn::fitAbn():
  ## mlik as is, bic/aic/mdl as the score itself (-2 times the log target, smaller is better)
  score.scale <- if (score.name %in% c("bic", "aic", "mdl")) -2 else 1
  out.scores <- score.scale * out.scores
  out.scores.coupled <- score.scale * out.scores.coupled
  out <- list(dags = out.dags, scores = out.scores, alpha = out.alpha, method = out.method,
    rejection = out.rejection, iterations = (mcmc.scheme[1] - 1) * (mcmc.scheme[2] + 1),
    thinning = mcmc.scheme[2], burnin = mcmc.scheme[3], data.dists = data.dists, score = score.name,
    heating = heating.para, score.coupled = out.scores.coupled, swap = out.swap,
    swap.acceptance = swap.acceptance, moves = moves)
  out <- c(out, .constraintsOutput(ban, retain, max.parents, data.dists))

  class(out) <- "mcmcabn"

  return(out)
}  # eof

## -------------------------------------------------------------------------
## Swap acceptance probability between two tempered chains.
## Chain c targets (p(D|G) p(G))^beta_c, so exchanging the states (log posteriors
## l1, l2 = log score + log structural prior) of chains 1 and 2 is accepted with
## min(1, exp((beta1 - beta2) * (l2 - l1))).
## Computed on the log scale to avoid overflow of exp(score difference).
## -------------------------------------------------------------------------

.swapAlpha <- function(lpost, beta, chains) {
  log.alpha <- (beta[chains[1]] - beta[chains[2]]) * (lpost[chains[2]] - lpost[chains[1]])
  if (is.na(log.alpha)) {
    return(0)
  }
  return(exp(min(0, log.alpha)))
}

## unnormalized log posterior (log score + log structural prior) of the state of each chain
.chainLogPost <- function(dags, scores, prior.choice, prior.lambda = NULL, prior.dag = NULL) {
  scores + vapply(seq_along(scores), function(k) {
    logPriorDag(matrix(dags[, , k], dim(dags)[1]), prior.choice, prior.lambda, prior.dag)
  }, numeric(1))
}
