## -------------------------------------------------------------------------
## MCMC procedure
## -------------------------------------------------------------------------

mcmcabn <- function(
  score.cache = NULL,
  score = "mlik",
  max.parents = NULL,
  mcmc.scheme = c(100, 1000, 1000),
  seed = 42,
  verbose = FALSE,
  start.dag = NULL,
  prior.dag = NULL,
  prior.lambda = NULL,
  prob.rev = 0.05,
  prob.mbr = 0.05,
  heating = 1,
  prior.choice = 2) {
  ## input checks

  checked <- .testsMcmcabn(score.cache, max.parents, mcmc.scheme, seed, verbose, start.dag,
    prior.dag, prior.lambda, prob.rev, prob.mbr, prior.choice, heating)
  max.parents <- checked$max.parents
  data.dists <- checked$data.dists
  score.cache <- checked$score.cache
  start.dag <- checked$start.dag
  prior.dag <- checked$prior.dag

  ## end of tests

  ## format
  if (is.character(score)) {
    score <- tolower(score)
  }
  score <- c("bic", "aic", "mdl", "mlik")[pmatch(score, c("bic", "aic", "mdl", "mlik"))]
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

  heating.orig <- NULL

  ## output
  out.dags <- array(data = NA, dim = c(n.var, n.var, mcmc.scheme[1] + 1))
  out.scores <- rep(NA, length = mcmc.scheme[1] + 1)
  out.alpha <- rep(NA, length = mcmc.scheme[1] + 1)
  out.method <- rep(NA, length = mcmc.scheme[1] + 1)
  out.rejection <- rep(NA, length = mcmc.scheme[1] + 1)
  out.heating <- rep(NA, length = mcmc.scheme[1] + 1)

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


  ## Initializing matrix
  dag.tmp <- matrix(data = 0, nrow = n.var, ncol = n.var)

  ## start random matrix
  if (is.null(start.dag)) {
    start.dag <- "random"
  }
  if (is.character(start.dag) && start.dag == "random") {
    dag.tmp <- randomStartDag(n.var, max.parents, retain, ban)
  }

  if (is.character(start.dag) && start.dag == "hc"){
    start.dag <- searchHeuristic(score.cache = score.cache,
      score = score,
      num.searches = 100,
      max.steps = 500,
      seed = seed,
      verbose = verbose,
      start.dag = NULL,
      dag.retained = NULL,
      dag.banned = NULL,
      algo = "hc",
      tabu.memory = 10,
      temperature = 0.9)

    ## searchHeuristic() returns bic, aic and mdl on the abn scale (smaller is better),
    ## mlik as log marginal likelihood (larger is better)
    hc.scores <- unlist(start.dag$scores)
    best <- if (score %in% c("bic", "aic", "mdl")) which.min(hc.scores) else which.max(hc.scores)
    start.dag <- start.dag[["dags"]][[best]]
  }

  if (is.matrix(start.dag)) {
    start.dag[start.dag != 0] <- 1
    diag(start.dag) <- 0
    dag.tmp <- start.dag
    colnames(dag.tmp) <- rownames(dag.tmp) <- 1:n.var
  }


  ## scores
  if (score %in% c("bic", "aic", "mdl")) {
    tmp <- score.cache$node.defn[, as.numeric(colnames(dag.tmp))]
    colnames(tmp) <- as.numeric(colnames(dag.tmp))

    ## abn stores bic, aic and mdl on the deviance scale (-2 log L + penalty): the
    ## log target is -score/2. Scores are reported on the scale of the cache.
    sc <- cbind(tmp, -score.cache[[score]] / 2)
  }
  if (score == "mlik") {
    tmp <- score.cache$node.defn[, as.numeric(colnames(dag.tmp))]
    colnames(tmp) <- as.numeric(colnames(dag.tmp))

    sc <- cbind(tmp, score.cache[[score]])
  }



  ## scoring init: every parent set of the start DAG must be in the cache
  .checkStartSupport(dag.tmp, score.cache, sc, names(data.dists))
  score.init <- scoreDag(dag.tmp, score.cache, sc)

  ## index of the cache for the moves (Improvements 5.a)
  score.cache$index.mcmcabn <- .cacheIndex(sc, score.cache$children, n.var)
  ## local scores of the current DAG (Improvements 5.b)
  local <- localScores(dag.tmp, score.cache, sc)

  ## heating scheme: heating > 1 gives the number of steps over which the temperature
  ## 1/beta decreases linearly from 'heating' to one; beta is then kept at one.
  ## Steps are all MCMC steps: the burn-in steps, then every step of the sampling phase
  ## (mcmc.scheme[2] + 1 per returned DAG).
  if (heating > 1) {
    heating.orig <- heating
    ## returned DAG m follows step burn-in + m * (thinning + 1); the power is one from
    ## step 'heating' on
    n.tempered <- sum(mcmc.scheme[3] + seq_len(mcmc.scheme[1]) * (mcmc.scheme[2] + 1) < heating)
    if (n.tempered > 0) {
      warning("heating = ", heating, " exceeds the burn-in: ", n.tempered, " of the ",
        mcmc.scheme[1], " returned DAGs are sampled before the temperature has decreased to ",
        "one (see the output component 'heating'). Use a burn-in of at least 'heating' steps.")
    }
  }
  heating.at <- function(step) {
    if (is.null(heating.orig)) {
      return(heating)
    }
    1 / max(1, heating.orig - step + 1)
  }
  heating <- heating.at(1)


  ## out
  out.dags[, , 1] <- dag.tmp

  out.scores[1] <- score <- score.init

  ## the first element is the state at the end of the burn-in: no move belongs to it
  out.alpha[1] <- alpha <- NA

  out.method[1] <- NA

  out.rejection[1] <- NA

  out.heating[1] <- heating

  ## start mcmc search
  if (verbose) {
    cat("Start MCMC burn in \n")
  }

  j <- 1


  while (j <= mcmc.scheme[3]) {
    ## method choice:

    method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1,
      prob = c(prob.mc3, prob.rev, prob.mbr))

    heating <- heating.at(j)


    switch(method.choice, MC3 = {
      out <- MC3(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
        prior.choice, prior.lambda, prior.dag, verbose, heating, local = local)
      dag.tmp <- out$dag.tmp
      local <- out$local
      score <- out$score
    }, REV = {
      if (verbose) {
        print("REV move")
      }
      out <- REV(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
        verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
      dag.tmp <- out$dag.tmp
      local <- out$local
      score <- out$score
    }, MBR = {
      if (verbose) {
        print("MBR move")
      }
      out <- MBR(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
        verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
      dag.tmp <- out$dag.tmp
      local <- out$local
      score <- out$score
    })

    j <- j + 1
  }  # EOF Burn in

  out.scores[1] <- score
  out.dags[, , 1] <- dag.tmp
  out.heating[1] <- heating  # value used for the last burn-in step

  ### EOF: Burn-in phase!


  if (verbose) {
    cat("Start MCMC search \n")
  }
  for (mcmc.search in 1:mcmc.scheme[1]) {
    if (verbose) {
      cat("processing search ...", mcmc.search, "\n")
    }

    ## start blind search
    j <- 0

    while (j <= mcmc.scheme[2]) {
      ## step counter over burn-in and sampling: burn-in steps, then thinning + 1 steps
      ## per returned DAG
      heating <- heating.at(mcmc.scheme[3] + (mcmc.search - 1) * (mcmc.scheme[2] + 1) + j + 1)

      method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1,
        prob = c(prob.mc3, prob.rev, prob.mbr))

      switch(method.choice, MC3 = {
        out <- MC3(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
          prior.choice, prior.lambda, prior.dag, verbose, heating, local = local)
        dag.tmp <- out$dag.tmp
        local <- out$local
        score <- out$score
        alpha <- out$alpha
        rejection <- out$rejection
      }, REV = {
        if (verbose) {
          print("REV move")
        }
        out <- REV(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
          verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
        dag.tmp <- out$dag.tmp
        local <- out$local
        score <- out$score
        alpha <- out$alpha
        rejection <- out$rejection
      }, MBR = {
        if (verbose) {
          print("MBR move")
        }
        out <- MBR(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score,
          verbose, heating, prior.choice, prior.lambda, prior.dag, local = local)
        dag.tmp <- out$dag.tmp
        local <- out$local
        score <- out$score
        alpha <- out$alpha
        rejection <- out$rejection
      })

      j <- j + 1
    }  # EOF mcmc search

    out.dags[, , mcmc.search + 1] <- dag.tmp

    out.scores[mcmc.search + 1] <- score

    out.alpha[mcmc.search + 1] <- alpha

    out.method[mcmc.search + 1] <- method.choice

    out.rejection[mcmc.search + 1] <- rejection

    out.heating[mcmc.search + 1] <- heating
  }  # EOF mcmc search
  ## report scores on the scale of the cache, as abn::searchHeuristic() and abn::fitAbn():
  ## mlik as is, bic/aic/mdl as the score itself (-2 times the log target, smaller is better)
  score.scale <- if (score.name %in% c("bic", "aic", "mdl")) -2 else 1
  out.scores <- score.scale * out.scores
  out <- list(dags = out.dags, scores = out.scores, alpha = out.alpha, method = out.method,
    rejection = out.rejection, iterations = mcmc.scheme[1] * (mcmc.scheme[2] + 1),
    thinning = mcmc.scheme[2], burnin = mcmc.scheme[3], data.dists = data.dists, score = score.name,
    heating = out.heating)

  class(out) <- "mcmcabn"

  return(out)
}  # eof
