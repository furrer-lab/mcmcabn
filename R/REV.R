##-------------------------------------------------------------------------
## New edge reversal move (REV), Grzegorczyk and Husmeier (2008)
##
## Adjacency convention: dag[child, parent] == 1. An arc i -> j is reversed by
##  1. choosing it uniformly among the N reversible arcs of G,
##  2. removing all parents of i and j (graph M.dot),
##  3. sampling a new parent set of i that contains j and no descendant of i in M.dot,
##  4. sampling a new parent set of j that contains no descendant of j in the new graph.
## Parent sets are drawn proportionally to their (tempered) local posterior from the
## score cache. The acceptance probability is the exact Metropolis-Hastings ratio,
## where the reverse move reverses j -> i in the proposed graph and re-draws the
## original parent sets of j and then i from the same M.dot.
##-------------------------------------------------------------------------

REV <- function(n.var, dag.tmp, retain, ban, max.parents, sc, score.cache, score, verbose, heating,
                prior.choice = 1, prior.lambda = NULL, prior.dag = NULL, local = NULL) {

    ## local scores of the current DAG (kept by the samplers, Improvements 5.b)
    if (is.null(local)) local <- local.scores(dag.tmp, score.cache, sc)

    rejection <- 1
    A <- 0

    rev.G <- rev.arcs(dag.tmp, retain, ban)
    n.edges <- nrow(rev.G)

    if (n.edges > 0) {

        edge <- rev.G[sample.int(n.edges, 1), ]
        j <- edge[[1]]  # child
        i <- edge[[2]]  # parent

        ## M.dot: remove the parents of i and j
        dag.M.dot <- dag.tmp
        dag.M.dot[c(i, j), ] <- 0

        ## new parent set of i: must contain j, no descendant of i in M.dot
        cand.i <- local.candidates(i, sc, score.cache, n.var, include = j,
                                   exclude = dag.descendants(dag.M.dot, i))
        if (nrow(cand.i$parents) == 0) return(list(dag.tmp = dag.tmp, score = score, alpha = A, rejection = rejection, local = local))
        w.i <- local.log.weights(cand.i, i, heating, prior.choice, prior.lambda, prior.dag)
        k.i <- sample.int(length(w.i), 1, prob = exp(w.i - max(w.i)))

        dag.M.cross <- dag.M.dot
        dag.M.cross[i, ] <- cand.i$parents[k.i, ]

        ## new parent set of j: no descendant of j in M.cross
        cand.j <- local.candidates(j, sc, score.cache, n.var, exclude = dag.descendants(dag.M.cross, j))
        if (nrow(cand.j$parents) == 0) return(list(dag.tmp = dag.tmp, score = score, alpha = A, rejection = rejection, local = local))
        w.j <- local.log.weights(cand.j, j, heating, prior.choice, prior.lambda, prior.dag)
        k.j <- sample.int(length(w.j), 1, prob = exp(w.j - max(w.j)))

        dag.M.tilde <- dag.M.cross
        dag.M.tilde[j, ] <- cand.j$parents[k.j, ]

        ## log q(G -> G~)
        log.q.fwd <- -log(n.edges) + (w.i[k.i] - log.sum.exp(w.i)) + (w.j[k.j] - log.sum.exp(w.j))

        ## log q(G~ -> G): reverse j -> i, re-draw old parents of j (must contain i), then of i
        n.edges.tilde <- nrow(rev.arcs(dag.M.tilde, retain, ban))
        rcand.j <- local.candidates(j, sc, score.cache, n.var, include = i,
                                    exclude = dag.descendants(dag.M.dot, j))
        rw.j <- local.log.weights(rcand.j, j, heating, prior.choice, prior.lambda, prior.dag)
        dag.back <- dag.M.dot
        dag.back[j, ] <- dag.tmp[j, ]
        rcand.i <- local.candidates(i, sc, score.cache, n.var, exclude = dag.descendants(dag.back, i))
        rw.i <- local.log.weights(rcand.i, i, heating, prior.choice, prior.lambda, prior.dag)
        log.q.rev <- -log(n.edges.tilde) +
            (rw.j[row.match(rcand.j$parents, dag.tmp[j, ])] - log.sum.exp(rw.j)) +
            (rw.i[row.match(rcand.i$parents, dag.tmp[i, ])] - log.sum.exp(rw.i))

        ## Metropolis-Hastings acceptance for the target (p(D|G) p(G))^heating
        s.current <- sum.local(local)
        local.proposed <- update.local(local, dag.tmp, dag.M.tilde, score.cache, sc)
        s.proposed <- sum.local(local.proposed)
        log.A <- heating * ((s.proposed - s.current) +
                            log.prior.dag(dag.M.tilde, prior.choice, prior.lambda, prior.dag) -
                            log.prior.dag(dag.tmp, prior.choice, prior.lambda, prior.dag)) +
            log.q.rev - log.q.fwd
        A <- if (is.na(log.A)) 0 else exp(min(0, log.A))

        if (runif(1) < A) {
            rejection <- 0
            dag.tmp <- dag.M.tilde
            score <- s.proposed
            local <- local.proposed
        }
    }

    return(list(dag.tmp = dag.tmp, score = score, alpha = A, rejection = rejection, local = local))
}  #EOF
