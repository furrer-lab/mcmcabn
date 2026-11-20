MC3 <- function(n.var, dag.tmp, retain, ban, max.parents, sc, score.cache, score, prior.choice, prior.lambda, prior.dag, verbose, heating, local = NULL) {

    ## local scores of the current DAG (kept by the samplers, Improvements 5.b)
    if (is.null(local)) local <- local.scores(dag.tmp, score.cache, sc)

    alpha <- 0
    rejection <- 1

    ## choose the type of move, then a neighbour of that type uniformly
    moves.G <- mc3.move.types(dag.tmp, n.var, max.parents)
    mc.move <- if (length(moves.G) == 1) moves.G else sample(x = moves.G, size = 1)

    neighbours.list <- mc3.neighbours(dag.tmp, mc.move, retain, ban, max.parents)

    n.G <- length(neighbours.list)
    if (0 != n.G) {
        mcmc.move <- sample(x = 1:n.G, size = 1, replace = FALSE)
        dag.gprime <- neighbours.list[[mcmc.move]]

        ## proposal probability of the reverse move G' -> G:
        ## the reverse type (addition <-> removal, reversal <-> reversal) chosen among the
        ## move types available in G', then G among the neighbours of that type of G'
        reverse.move <- c(removal = "addition", addition = "removal", reversal = "reversal")[[mc.move]]
        moves.Gprime <- mc3.move.types(dag.gprime, n.var, max.parents)
        n.Gprime <- length(mc3.neighbours(dag.gprime, reverse.move, retain, ban, max.parents))

        ## log q(G' -> G) - log q(G -> G')
        log.hastings <- log(length(moves.G)) + log(n.G) - log(length(moves.Gprime)) - log(n.Gprime)

        ## log scores and log structural priors
        score.G <- sum.local(local)
        local.Gprime <- update.local(local, dag.tmp, dag.gprime, score.cache, sc)
        score.Gprime <- sum.local(local.Gprime)

        log.prior.G <- log.prior.dag(dag.tmp, prior.choice, prior.lambda, prior.dag)
        log.prior.Gprime <- log.prior.dag(dag.gprime, prior.choice, prior.lambda, prior.dag)

        ## Metropolis-Hastings: target (p(D|G) p(G))^heating, proposal ratio q(G'->G) / q(G->G')
        log.alpha <- heating * ((score.Gprime - score.G) + (log.prior.Gprime - log.prior.G)) +
            log.hastings

        alpha <- if (is.na(log.alpha)) 0 else exp(min(0, log.alpha))

        score <- score.G

        if (!is.null(dag.gprime) && runif(1) < alpha) {
            dag.tmp <- dag.gprime
            score <- score.Gprime
            local <- local.Gprime
            rejection <- 0
        }
    }

    return(list(dag.tmp = dag.tmp, score = score, alpha = alpha, rejection = rejection, local = local))
}  #EOF

##-------------------------------------------------------------------------
## MC3 helpers
##-------------------------------------------------------------------------

## move types available from a DAG (only depends on its number of arcs);
## max.parents: maximal number of parents per node (vector of length n.var; a single
## number is used for all nodes, as in abn)
mc3.move.types <- function(dag, n.var, max.parents) {
    max.parents <- node.vector(max.parents, n.var)
    n.arcs <- sum(dag)
    if (n.arcs == 0) return("addition")
    if (n.arcs >= sum(max.parents)) return("removal")
    return(c("removal", "addition", "reversal"))
}

## all DAGs reachable from 'dag' with one move of the given type
## (adjacency convention: dag[child, parent] == 1)
mc3.neighbours <- function(dag, move, retain, ban, max.parents) {
    n.var <- nrow(dag)
    max.parents <- node.vector(max.parents, n.var)
    out <- list()
    for (a in 1:n.var) {
        for (b in 1:n.var) {
            if (a == b) next
            tmp <- NULL
            if (move == "removal") {
                if (dag[a, b] == 1 && retain[a, b] != 1) {
                    tmp <- dag
                    tmp[a, b] <- 0
                }
            } else if (move == "addition") {
                if (dag[a, b] == 0 && dag[b, a] == 0 && sum(dag[a, ]) <= (max.parents[a] - 1) && ban[a, b] != 1) {
                    tmp <- dag
                    tmp[a, b] <- 1
                }
            } else if (move == "reversal") {
                if (dag[a, b] == 1 && sum(dag[b, ]) <= (max.parents[b] - 1) && retain[a, b] != 1 && ban[b, a] != 1) {
                    tmp <- dag
                    tmp[a, b] <- 0
                    tmp[b, a] <- 1
                }
            }
            if (!is.null(tmp) && (move == "removal" || !identical(topoSortMAT(amat = tmp, index = FALSE), character(0)))) {
                out[[length(out) + 1]] <- tmp
            }
        }
    }
    return(out)
}
