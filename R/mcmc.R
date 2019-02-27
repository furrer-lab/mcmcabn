################################################################################ mcmcabn.R --- Author : Gilles Kratzer Document created: 22/10/2019 -

##-------------------------------------------------------------------------
## MCMC procedure
##-------------------------------------------------------------------------

mcmcabn <- function(score.cache = NULL, score = "mlik", data.dists = NULL, max.parents = 1, mcmc.scheme = c(100, 1000, 
    1000), seed = 42, verbose = FALSE, start.dag = NULL, prior.dag = NULL, prior.lambda = NULL, prob.rev = 0.05, prob.mbr = 0.05, 
    prior.choice = 2) {
    
    #################################################### Tests
    
    .tests.mcmcabn(score.cache, data.dists, max.parents, mcmc.scheme, seed, verbose, start.dag, prior.dag, prior.lambda, 
        prob.rev, prob.mbr, prior.choice)
    
    # if(is.null(score.cache))stop('A cache of score should be provided. YOu can produce it using the R package abn.')
    # if(is.character(score)) score <- tolower(score) score <- c('bic', 'aic', 'mdl', 'mlik')[pmatch(score,c('bic',
    # 'aic', 'mdl', 'mlik'))] if(score %!in% c('bic', 'aic', 'mdl', 'mlik'))stop('A method should be provided and be one
    # of: bic, aic, mdl or mlik.') if(max(rowSums(score.cache$node.defn))<max.parents)stop('Check max.parents. It should
    # be the same as the one used in abn::buildscorecache() R function') if(length(mcmc.scheme)!=3)stop('An MCMC scheme
    # have to be provided. It should be such that c(returned,thinned,burned) made of non negative integers.')
    # if(!is.numeric(mcmc.scheme[1]) | !is.numeric(mcmc.scheme[2]) | !is.numeric(mcmc.scheme[3]) | mcmc.scheme[1]<0 |
    # mcmc.scheme[2]<0 | mcmc.scheme[3]<0){stop('An MCMC scheme have to be provided. It should be such that
    # c(returned,thinned,burned) made of non negative integers.')} if(max.parents<1 ||
    # max.parents>length(data.dists))stop('max.parents makes no sense.') if(is.numeric(prob.rev) && prob.rev>1 &&
    # prob.rev<0)stop('prob.rev should be a probability.') if(is.numeric(prob.mbr) && prob.mbr>1 &&
    # prob.mbr<0)stop('prob.mbr should be a probability.') if(is.matrix(start.dag) &&
    # dim(start.dag)!=c(length(data.dists),length(data.dists)))stop('start.dag should be a squared matrix with dimension
    # equal to the number of variables.') if(is.matrix(start.dag) && is.null(topoSortMAT((start.dag)))){stop('start.dag
    # should be a named DAG.')} if(length(data.dists)!=max(score.cache$children))stop('data.dists should be a named list
    # of all variables used to build the cache of precomputed score.') if(length(data.dists)==0 ||
    # is.null(names(data.dists))){stop('data.dists should be a named list of all variables used to build the cache of
    # precomputed score.')} if(is.matrix(prior.dag)){prior.choice <- 3} if(prior.choice %!in% 1:3){stop('prior.choice
    # should be either 1,2 or 3.')} if(is.matrix(prior.dag) && is.null(prior.lambda)){prior.lambda <- 1}
    # if(is.matrix(prior.dag) && dim(prior.dag)!=c(length(data.dists),length(data.dists)))stop('prior.dag should be a
    # squared matrix with dimension equal to the number of variables.')
    
    ## end of tests
    
    ## format
    if (is.character(score)) 
        score <- tolower(score)
    score <- c("bic", "aic", "mdl", "mlik")[pmatch(score, c("bic", "aic", "mdl", "mlik"))]
    if (score %!in% c("bic", "aic", "mdl", "mlik")) 
        stop("A method should be provided and be one of: bic, aic, mdl or mlik.")
    if (is.matrix(prior.dag)) {
        prior.choice <- 3
    }
    if (is.matrix(prior.dag) && is.null(prior.lambda)) {
        prior.lambda <- 1
    }
    
    n.var <- length(data.dists)
    
    prob.mc3 <- 1 - (prob.rev + prob.mbr)
    
    ## output
    out.dags <- array(data = NA, dim = c(n.var, n.var, mcmc.scheme[1] + 1))
    out.scores <- rep(NA, length = mcmc.scheme[1] + 1)
    out.alpha <- rep(NA, length = mcmc.scheme[1] + 1)
    out.method <- rep(NA, length = mcmc.scheme[1] + 1)
    out.rejection <- rep(NA, length = mcmc.scheme[1] + 1)
    
    ## seeding
    set.seed(seed = seed)
    
    ## Initializing matrix
    dag.tmp <- matrix(data = 0, nrow = n.var, ncol = n.var)
    
    ## start zero matrix if(!is.null(start.dag)){ colnames(dag.tmp) <- rownames(dag.tmp)<-name.dag<-sample(1:n.var) }
    
    ## start random matrix
    if (is.null(start.dag)) {
        start.dag <- "random"
    }
    if (is.character(start.dag) && start.dag == "random") {
        vec.tmp <- c(rep(1, max.parents), rep(0, 2 * n.var - max.parents))
        for (lines in 1:(n.var - 1)) {
            dag.tmp[1 + lines, 1:lines] <- sample(vec.tmp)[1:lines]
        }
        colnames(dag.tmp) <- rownames(dag.tmp) <- name.dag <- sample(1:n.var)
        dag.tmp <- dag.tmp[order(name.dag), order(name.dag)]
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
        sc <- cbind(tmp, -score.cache[[score]])
        
    }
    if (score == "mlik") {
        
        tmp <- score.cache$node.defn[, as.numeric(colnames(dag.tmp))]
        colnames(tmp) <- as.numeric(colnames(dag.tmp))
        sc <- cbind(tmp, score.cache[[score]])
    }
    
    ## scoring init
    score.init <- 0
    for (a in 1:n.var) {
        sc.tmp <- sc[score.cache$children == as.numeric(colnames(dag.tmp)[a]), ]
        score.init <- sum(min(sc.tmp[which(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag.tmp[a, 
            ])))), n.var + 1]), score.init)
        
    }
    
    
    ## out
    out.dags[, , 1] <- dag.tmp
    
    out.scores[1] <- score <- score.init
    
    out.alpha[1] <- alpha <- 0
    
    out.method[1] <- "MC3"
    
    out.rejection[1] <- 0
    
    ## start mcmc search
    if (verbose) 
        cat("Start MCMC burn in \n")
    
    j <- 1
    
    while (j <= mcmc.scheme[3]) {
        
        ## method choice:
        
        method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1, prob = c(prob.mc3, prob.rev, prob.mbr))
        
        switch(method.choice, MC3 = {
            out <- mc3(n.var, (dag.tmp), max.parents, sc, score.cache, score, prior.choice, prior.lambda, prior.dag, 
                verbose)
            dag.tmp <- out$dag.tmp
            score <- out$score
        }, REV = {
            if (verbose) {
                print("REV move")
            }
            out <- REV(n.var, (dag.tmp), max.parents, sc, score.cache, score, verbose)
            dag.tmp <- out$dag.tmp
            score <- out$score
        }, MBR = {
            if (verbose) {
                print("MBR move")
            }
            out <- MBR(n.var, (dag.tmp), max.parents, sc, score.cache, score, verbose)
            dag.tmp <- out$dag.tmp
            score <- out$score
        })
        
        j <- j + 1
    }  #EOF
    
    out.scores[1] <- score
    out.dags[, , 1] <- dag.tmp
    
    ### EOF: Burnin phase!
    
    if (verbose) 
        cat("Start MCMC search \n")
    for (mcmc.search in 1:mcmc.scheme[1]) {
        if (verbose) 
            cat("processing search ...", mcmc.search, "\n")
        
        ## start blind search
        j <- 0
        while (j <= mcmc.scheme[2]) {
            
            method.choice <- sample(x = c("MC3", "REV", "MBR"), size = 1, prob = c(prob.mc3, prob.rev, prob.mbr))
            
            switch(method.choice, MC3 = {
                out <- mc3(n.var, (dag.tmp), max.parents, sc, score.cache, score, prior.choice, prior.lambda, prior.dag, 
                  verbose)
                dag.tmp <- out$dag.tmp
                score <- out$score
                alpha <- out$alpha
                rejection <- out$rejection
            }, REV = {
                if (verbose) {
                  print("REV move")
                }
                out <- REV(n.var, (dag.tmp), max.parents, sc, score.cache, score, verbose)
                dag.tmp <- out$dag.tmp
                score <- out$score
                alpha <- out$alpha
                rejection <- out$rejection
            }, MBR = {
                if (verbose) {
                  print("MBR move")
                }
                out <- MBR(n.var, (dag.tmp), max.parents, sc, score.cache, score, verbose)
                dag.tmp <- out$dag.tmp
                score <- out$score
                alpha <- out$alpha
                rejection <- out$rejection
            })
            
            j <- j + 1
        }  #EOF mcmc search
        
        out.dags[, , mcmc.search + 1] <- dag.tmp
        
        out.scores[mcmc.search + 1] <- score
        
        out.alpha[mcmc.search + 1] <- alpha
        
        out.method[mcmc.search + 1] <- method.choice
        
        out.rejection[mcmc.search + 1] <- rejection
        
    }  #EOF mcmc search
    out <- list(dags = out.dags, scores = out.scores, alpha = out.alpha, method = out.method, rejection = out.rejection, 
        iterations = mcmc.scheme[1] * (mcmc.scheme[2] + 1), thinning = mcmc.scheme[2], burnin = mcmc.scheme[3], data.dist = data.dists)
    
    class(out) <- "mcmcabn"
    
    return(out)
    
}  #eof
TRUE
