## -------------------------------------------------------------------------
## Markov blanket resampling move (MBR), Su and Borsuk (2016)
##
## Adjacency convention: dag[child, parent] == 1.
##  1. choose a node i uniformly,
##  2. remove the parents of i and, for every child c of i, all parents of c except i
##     (graph G.0),
##  3. sample a new parent set of i without descendants of i in G.0,
##  4. for the children of i in random order, sample a new parent set that contains i
##     and no descendant of the child in the current graph.
## Parent sets are drawn proportionally to their (tempered) local posterior from the
## score cache. The acceptance probability is the exact Metropolis-Hastings ratio; the
## reverse move starts from the same G.0 (the children of i are unchanged) and re-draws
## the original parent sets in the same child order.
## -------------------------------------------------------------------------

MBR <- function(n.var, dag.tmp, retain, ban, max.parents, sc, score.cache, score, verbose, heating,
                prior.choice = 1, prior.lambda = NULL, prior.dag = NULL, local = NULL) {
  ## local scores of the current DAG (kept by the samplers, Improvements 5.b)
  if (is.null(local)) local <- localScores(dag.tmp, score.cache, sc)

  rejection <- 1
  A <- 0
  no.move <- list(dag.tmp = dag.tmp, score = score, alpha = A, rejection = rejection, local = local)

  i <- sample.int(n.var, 1)
  children <- which(dag.tmp[, i] == 1)
  if (length(children) > 1) children <- children[sample.int(length(children))]

  ## G.0: remove parents of i and co-parents (parents of the children of i other than i)
  dag.G.0 <- dag.tmp
  dag.G.0[i, ] <- 0
  dag.G.0[children, -i] <- 0

  ## draw parent sets of i and then of its children; returns the new DAG and
  ## log q(target parent sets) when 'target' is given (reverse move)
  resample <- function(target = NULL) {
    dag <- dag.G.0
    log.q <- 0
    cand <- localCandidates(i, sc, score.cache, n.var, exclude = dagDescendants(dag.G.0, i))
    if (nrow(cand$parents) == 0) {
      return(NULL)
    }
    w <- localLogWeights(cand, i, heating, prior.choice, prior.lambda, prior.dag)
    k <- if (is.null(target)) {
      sample.int(length(w), 1, prob = exp(w - max(w)))
    } else {
      rowMatch(cand$parents, target[i, ])
    }
    if (is.na(k)) {
      return(NULL)
    }
    log.q <- log.q + w[k] - logSumExp(w)
    dag[i, ] <- cand$parents[k, ]
    for (c in children) {
      cand <- localCandidates(c, sc, score.cache, n.var,
        include = i, exclude = dagDescendants(dag, c))
      if (nrow(cand$parents) == 0) {
        return(NULL)
      }
      w <- localLogWeights(cand, c, heating, prior.choice, prior.lambda, prior.dag)
      k <- if (is.null(target)) {
        sample.int(length(w), 1, prob = exp(w - max(w)))
      } else {
        rowMatch(cand$parents, target[c, ])
      }
      if (is.na(k)) {
        return(NULL)
      }
      log.q <- log.q + w[k] - logSumExp(w)
      dag[c, ] <- cand$parents[k, ]
    }
    list(dag = dag, log.q = log.q)
  }

  ## available: new parent sets could be drawn (otherwise the chain stays); a reverse move
  ## that cannot return to the current DAG is a rejection (acceptance probability 0)
  fwd <- resample()
  if (is.null(fwd)) {
    no.move$available <- FALSE
    return(no.move)
  }
  no.move$available <- TRUE
  dag.MBR <- fwd$dag

  ## reverse move: from the proposed DAG back to the current one (same G.0, same order)
  rev <- resample(target = dag.tmp)
  if (is.null(rev)) {
    return(no.move)
  }

  ############################## Acceptance probability
  s.current <- sumLocal(local)
  local.proposed <- updateLocal(local, dag.tmp, dag.MBR, score.cache, sc)
  s.proposed <- sumLocal(local.proposed)
  log.A <- heating * ((s.proposed - s.current) +
    logPriorDag(dag.MBR, prior.choice, prior.lambda, prior.dag) -
    logPriorDag(dag.tmp, prior.choice, prior.lambda, prior.dag)) +
    rev$log.q - fwd$log.q
  A <- if (is.na(log.A)) 0 else exp(min(0, log.A))

  if (runif(1) < A) {
    rejection <- 0
    dag.tmp <- dag.MBR
    score <- s.proposed
    local <- local.proposed
  }

  ############################## Return
  return(list(dag.tmp = dag.tmp, score = score, alpha = A, rejection = rejection, local = local,
    available = TRUE))
}  # EOF
