##############################################################################
## mcmcabn.R --- Author : Gilles Kratzer Document created: 28/11/2019 -

##-------------------------------------------------------------------------
## Coupled heated MCMC procedure
##-------------------------------------------------------------------------

CoupledHeatedmcmcabn <- function(score.cache = NULL, score = "mlik", data.dists = NULL, max.parents = NULL, mcmc.scheme = c(100, 1000,
    1000), seed = 42, verbose = FALSE, start.dag = NULL, prior.dag = NULL, prior.lambda = NULL, prob.rev = 0.05, prob.mbr = 0.05, heating = 1, n.chains = 4,
    prior.choice = 2) {

    #################################################### Tests

    checked <- .tests.mcmcabn(score.cache, data.dists, max.parents, mcmc.scheme, seed, verbose, start.dag, prior.dag, prior.lambda,
        prob.rev, prob.mbr, prior.choice,heating, coupled = TRUE)
    max.parents <- checked$max.parents
    start.dag <- checked$start.dag
    prior.dag <- checked$prior.dag
  if (!is.numeric(n.chains) || length(n.chains) != 1 || !is.finite(n.chains) ||
      n.chains != round(n.chains) || n.chains < 2)
    stop("n.chains should be a whole number; coupled heated MCMC runs should have two chains at minimum.")

    ## end of tests

    ## format
    if (is.character(score))
        score <- tolower(score)
    score <- c("bic", "aic", "mdl", "mlik")[pmatch(score, c("bic", "aic", "mdl", "mlik"))]
    if (score %!in% c("bic", "aic", "mdl", "mlik"))
        stop("A method should be provided and be one of: bic, aic, mdl or mlik.")
    if (length(score.cache[[score]]) != nrow(score.cache$node.defn))
        stop("The score cache does not contain '", score, "' scores (see 'method' in abn::buildScoreCache()).")
    ## all local scores must be finite: NA/NaN/Inf give NA/Inf DAG scores (MC3) and NA
    ## proposal weights (REV, MBR)
    bad <- !is.finite(score.cache[[score]])
    if (any(bad))
        stop("The score cache contains ", sum(bad), " non-finite '", score, "' score(s) (NA, NaN or Inf), for node(s) ",
             paste(unique(names(data.dists)[score.cache$children[bad]]), collapse = ", "),
             ". These parent sets have to be (re)computed.")
    score.name <- score
    if (is.matrix(prior.dag)) {
        if (!missing(prior.choice) && prior.choice != 3)
            warning("prior.dag is given: the user prior (prior.choice = 3) is used instead of prior.choice = ",
                    prior.choice, ".")
        prior.choice <- 3
    }
    if (is.null(prior.dag) && !is.null(prior.lambda))
        warning("prior.lambda is ignored without prior.dag.")
    if (is.matrix(prior.dag) && is.null(prior.lambda)) {
        prior.lambda <- 1
    }

    n.var <- length(data.dists)

    prob.mc3 <- 1 - (prob.rev + prob.mbr)

    ## output
    out.dags <- array(data = NA, dim = c(n.var, n.var, mcmc.scheme[1] + 1))
    out.scores <- array(data = NA, dim = c(mcmc.scheme[1] + 1))

    out.scores.coupled <- array(data = NA, dim = c(mcmc.scheme[1] + 1, n.chains))

    out.alpha <- array(data = NA, dim = c(mcmc.scheme[1] + 1))
    out.method <- array(data = NA, dim = c(mcmc.scheme[1] + 1))
    out.rejection <- array(data = NA, dim = c(mcmc.scheme[1] + 1))
    heating.para <- array(data = NA, dim = c(n.chains))
    ## proposed and accepted swaps per pair of chains (after burn-in)
    swap.proposed <- swap.accepted <- matrix(0, n.chains, n.chains)

    ## seeding
    set.seed(seed = seed)

    ## structural restriction

    retain <- score.cache$dag.retained
    ban <- score.cache$dag.banned

    if(is.null(retain)){retain <- matrix(data = 0, nrow = n.var, ncol = n.var)}

    if(is.null(ban)){ban <- matrix(data = 0, nrow = n.var, ncol = n.var)}


    ## Initializing matrix
    dag.tmp <- matrix(data = 0, nrow = n.var, ncol = n.var)

    ## start zero matrix if(!is.null(start.dag)){ colnames(dag.tmp) <- rownames(dag.tmp)<-name.dag<-sample(1:n.var) }

    ## start random matrix
    if (is.null(start.dag)) {
        start.dag <- "random"
    }
    if (is.character(start.dag) && start.dag == "random") {
        dag.tmp <- random.start.dag(n.var, max.parents, retain, ban)
    }

    if (is.character(start.dag) && start.dag == "hc"){

      start.dag <- searchHeuristic(score.cache = score.cache,
                       score =  score,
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
        ## log target is -score/2. Scores are reported on the original (-score) scale.
        sc <- cbind(tmp, -score.cache[[score]]/2)

    }
    if (score == "mlik") {

        tmp <- score.cache$node.defn[, as.numeric(colnames(dag.tmp))]
        colnames(tmp) <- as.numeric(colnames(dag.tmp))

        sc <- cbind(tmp, score.cache[[score]])
    }



    ## scoring init: every parent set of the start DAG must be in the cache
    .check.start.support(dag.tmp, score.cache, sc, names(data.dists))
    score.init <- score.dag(dag.tmp,score.cache,sc)

    ## index of the cache for the moves (Improvements 5.a)
    score.cache$index.mcmcabn <- .cache.index(sc, score.cache$children, n.var)
    ## local scores of the current DAG (Improvements 5.b)
    local <- local.scores(dag.tmp, score.cache, sc)

    ## out
    out.dags[, , 1] <- dag.tmp

    out.scores[1] <- score <- score.init

    out.scores.coupled[1,] <- rep(score.init, n.chains)

    out.alpha[1] <- alpha <- 0

    out.method[1] <- "MC3"

    out.rejection[1] <- 0

    for (j in 1:n.chains) {
      heating.para[j] <- 1/(1+heating*(j-1))
    }


    ## start mcmc search
    if (verbose)
        cat("Start MCMC burn in \n")

    j <- 1

    tmp.dag <- array(data = NA, dim = c(n.var, n.var, n.chains))
    tmp.scores <- array(data = NA, dim = c(n.chains))
    tmp.alpha <- array(data = NA, dim = c(n.chains))
    tmp.rejection <- array(data = NA, dim = c(n.chains))
    tmp.method <- array(data = NA, dim = c(n.chains))

#init
    tmp.dag[,,] <- dag.tmp
    tmp.scores[] <- score.init
    tmp.local <- matrix(local, n.var, n.chains)

    while (j <= mcmc.scheme[3]) {

        ## method choice:

for (c in 1:n.chains) {

  heating <- heating.para[c]
  dag.tmp <- tmp.dag[,,c]
  local <- tmp.local[, c]
  score <- tmp.scores[c]


  #print(score)
        method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1, prob = c(prob.mc3, prob.rev, prob.mbr))

        switch(method.choice, MC3 = {
            out <- MC3(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score, prior.choice, prior.lambda, prior.dag,
                verbose, heating, local = local)
            tmp.dag[,,c] <- out$dag.tmp
            tmp.local[, c] <- out$local
            tmp.scores[c] <- out$score
        }, REV = {
            if (verbose) {
                print("REV move")
            }
            out <- REV(n.var, (dag.tmp),retain, ban, max.parents, sc, score.cache, score, verbose, heating,
                prior.choice, prior.lambda, prior.dag, local = local)
            tmp.dag[,,c] <- out$dag.tmp
            tmp.local[, c] <- out$local
            tmp.scores[c] <- out$score
        }, MBR = {
            if (verbose) {
                print("MBR move")
            }
            out <- MBR(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score, verbose, heating,
                prior.choice, prior.lambda, prior.dag, local = local)
            tmp.dag[,,c] <- out$dag.tmp
            tmp.local[, c] <- out$local
            tmp.scores[c] <- out$score
        })
}#eof: multiple heated chains

        ## swap between two randomly chosen chains
        rand.chains <- sample(x = 1:n.chains,2)

        alpha <- .swap.alpha(.chain.log.post(tmp.dag, tmp.scores, prior.choice, prior.lambda, prior.dag),
                             heating.para, rand.chains)

        if (runif(1) < alpha) {
          rc <- rand.chains
          tmp.dag[, , rc] <- tmp.dag[, , rev(rc)]
          tmp.scores[rc] <- tmp.scores[rev(rc)]
          tmp.local[, rc] <- tmp.local[, rev(rc)]
        }
        j <- j + 1
    }  #EOF Burn in

    out.scores[1] <- tmp.scores[1]

    out.scores.coupled[1,] <- tmp.scores

    out.dags[,,1] <- tmp.dag[,,1]

    ### EOF: Burn-in phase!

    if (verbose)
        cat("Start MCMC search \n")
    for (mcmc.search in 1:mcmc.scheme[1]) {
        if (verbose)
            cat("processing search ...", mcmc.search, "\n")

        ## start blind search
        j <- 0


        while (j <= mcmc.scheme[2]) {

          method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1, prob = c(prob.mc3, prob.rev, prob.mbr))
          tmp.method[] <- method.choice

          for (c in 1:n.chains) {

            heating <- heating.para[c]
            dag.tmp <- tmp.dag[,,c]
            local <- tmp.local[, c]
            score <- tmp.scores[c]



            switch(method.choice, MC3 = {
                out <- MC3(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score, prior.choice, prior.lambda, prior.dag,
                  verbose, heating, local = local)
                tmp.dag[,,c] <- out$dag.tmp
                tmp.local[, c] <- out$local
                tmp.scores[c] <- out$score
                tmp.alpha[c] <- out$alpha
                tmp.rejection[c] <- out$rejection
            }, REV = {
                if (verbose) {
                  print("REV move")
                }
                out <- REV(n.var, (dag.tmp),retain, ban, max.parents, sc, score.cache, score, verbose, heating,
                prior.choice, prior.lambda, prior.dag, local = local)
                tmp.dag[,,c] <- out$dag.tmp
                tmp.local[, c] <- out$local
                tmp.scores[c] <- out$score
                tmp.alpha[c] <- out$alpha
                tmp.rejection[c] <- out$rejection
            }, MBR = {
                if (verbose) {
                  print("MBR move")
                }
                out <- MBR(n.var, (dag.tmp), retain, ban, max.parents, sc, score.cache, score, verbose, heating,
                prior.choice, prior.lambda, prior.dag, local = local)
                tmp.dag[,,c] <- out$dag.tmp
                tmp.local[, c] <- out$local
                tmp.scores[c] <- out$score
                tmp.alpha[c] <- out$alpha
                tmp.rejection[c] <- out$rejection
            })
          }#eof: multiple heated chains

            ## swap between two randomly chosen chains
            rand.chains <- sample(x = 1:n.chains,2)

            alpha <- .swap.alpha(.chain.log.post(tmp.dag, tmp.scores, prior.choice, prior.lambda, prior.dag),
                             heating.para, rand.chains)


            swap.proposed[rand.chains[1], rand.chains[2]] <- swap.proposed[rand.chains[1], rand.chains[2]] + 1
                        if (runif(1)<(alpha)) {
              swap.accepted[rand.chains[1], rand.chains[2]] <- swap.accepted[rand.chains[1], rand.chains[2]] + 1
              storage.tmp1 <- tmp.dag[,,rand.chains[1]]
              storage.tmp2 <-tmp.scores[rand.chains[1]]
              storage.tmp3 <- tmp.method[rand.chains[1]]
              storage.tmp4 <- tmp.local[, rand.chains[1]]

              tmp.dag[,,rand.chains[1]] <- tmp.dag[,,rand.chains[2]]
              tmp.scores[rand.chains[1]] <- tmp.scores[rand.chains[2]]
              tmp.method[rand.chains[1]] <- tmp.method[rand.chains[2]]
              tmp.local[, rand.chains[1]] <- tmp.local[, rand.chains[2]]

               tmp.dag[,,rand.chains[2]] <- storage.tmp1
               tmp.scores[rand.chains[2]] <- storage.tmp2
               tmp.method[rand.chains[2]] <- storage.tmp3
               tmp.local[, rand.chains[2]] <- storage.tmp4

              #rejection <- 0
            }

          j <- j + 1
        }  #EOF mcmc search


        out.dags[, , mcmc.search + 1] <- tmp.dag[,,1]

        out.scores[mcmc.search + 1] <- tmp.scores[1]

        ## acceptance probability and rejection of the last move of the cold chain
        ## (as in mcmcabn()); the swap acceptance is not reported here
        out.alpha[mcmc.search + 1] <- tmp.alpha[1]

        out.method[mcmc.search + 1] <- tmp.method[1]

        out.rejection[mcmc.search + 1] <- tmp.rejection[1]

        out.scores.coupled[mcmc.search + 1,] <- tmp.scores

    }  #EOF mcmc search

    out.scores.coupled <- data.frame(out.scores.coupled)
    ## share of accepted swaps per (unordered) pair of chains; NA if never proposed
    swap.proposed <- swap.proposed + t(swap.proposed)
    swap.accepted <- swap.accepted + t(swap.accepted)
    swap.acceptance <- ifelse(swap.proposed > 0, swap.accepted / swap.proposed, NA)
    dimnames(swap.acceptance) <- list(1:n.chains, 1:n.chains)
    names(out.scores.coupled) <- 1:n.chains
    ## report bic/aic/mdl on the scale of the cache (-score), as in earlier versions
    score.scale <- if (score.name %in% c("bic", "aic", "mdl")) 2 else 1
    out.scores <- score.scale * out.scores
    out.scores.coupled <- score.scale * out.scores.coupled
    out <- list(dags = out.dags, scores = out.scores, alpha = out.alpha, method = out.method, rejection = out.rejection,
        iterations = mcmc.scheme[1] * (mcmc.scheme[2] + 1), thinning = mcmc.scheme[2], burnin = mcmc.scheme[3], data.dist = data.dists, heating = heating.para, score.coupled = out.scores.coupled,
        swap.acceptance = swap.acceptance)

    class(out) <- "mcmcabn"

    return(out)

}  #eof

##-------------------------------------------------------------------------
## Swap acceptance probability between two tempered chains.
## Chain c targets (p(D|G) p(G))^beta_c, so exchanging the states (log posteriors
## l1, l2 = log score + log structural prior) of chains 1 and 2 is accepted with
## min(1, exp((beta1 - beta2) * (l2 - l1))).
## Computed on the log scale to avoid overflow of exp(score difference).
##-------------------------------------------------------------------------

.swap.alpha <- function(lpost, beta, chains) {
    log.alpha <- (beta[chains[1]] - beta[chains[2]]) * (lpost[chains[2]] - lpost[chains[1]])
    if (is.na(log.alpha)) return(0)
    return(exp(min(0, log.alpha)))
}

## unnormalised log posterior (log score + log structural prior) of the state of each chain
.chain.log.post <- function(dags, scores, prior.choice, prior.lambda = NULL, prior.dag = NULL) {
    scores + vapply(seq_along(scores), function(k)
        log.prior.dag(dags[, , k], prior.choice, prior.lambda, prior.dag), numeric(1))
}
