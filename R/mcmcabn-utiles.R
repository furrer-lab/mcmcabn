## -------------------------------------------------------------------------
## Internal function to test input of mcmcabn()
## -------------------------------------------------------------------------

.testsMcmcabn <- function(score.cache, max.parents, mcmc.scheme, seed, verbose, start.dag,
                          prior.dag, prior.lambda, prob.rev, prob.mbr, prior.choice, heating,
                          coupled = FALSE) {
  # start tests
  if (is.null(score.cache)) {
    stop("A cache of score should be provided. You can produce it using the R package abn.")
  }

  ## c(returned, thinned, burned): whole numbers, at least one returned DAG
  if (!is.numeric(mcmc.scheme) || length(mcmc.scheme) != 3 || any(!is.finite(mcmc.scheme)) ||
    any(mcmc.scheme != round(mcmc.scheme)) || any(mcmc.scheme < 0) || mcmc.scheme[1] < 1) {
    stop("An MCMC scheme have to be provided. It should be such that c(returned,thinned,burned) ",
      "made of non negative integers, with at least one returned DAG.")
  }

  if (!is.null(start.dag) &&
    !(is.matrix(start.dag) && (is.numeric(start.dag) || is.logical(start.dag))) &&
    !(is.character(start.dag) && length(start.dag) == 1 && start.dag %in% c("random", "hc"))) {
    stop("start.dag should be \"random\", \"hc\" or a named adjacency matrix.")
  }

  if (!is.numeric(prob.rev) || length(prob.rev) != 1 || prob.rev > 1 || prob.rev < 0) {
    stop("prob.rev should be a probability.")
  }

  if (!is.numeric(prob.mbr) || length(prob.mbr) != 1 || prob.mbr > 1 || prob.mbr < 0) {
    stop("prob.mbr should be a probability.")
  }

  if (prob.rev + prob.mbr > 1) {
    stop("prob.rev + prob.mbr should not exceed one (the remainder is the MC3 probability).")
  }

  ## the node distributions are taken from the cache (as in abn::mostProbable()); nodes are
  ## identified by their position in the cache, data.dists names all output
  data.dists <- score.cache$data.dists
  if (length(data.dists) == 0 || is.null(names(data.dists)) ||
    length(data.dists) != max(score.cache$children)) {
    stop("The score cache should contain the named list data.dists of all its variables, ",
      "as built by abn::buildScoreCache().")
  }

  max.parents <- .maxParentsCheck(max.parents, score.cache, data.dists)
  ## a smaller max.parents than in the cache restricts the cache to these parent sets
  score.cache <- .restrictCache(score.cache, max.parents, data.dists)

  if (is.matrix(start.dag) && any(dim(start.dag) != length(data.dists))) {
    stop("start.dag should be a squared matrix with dimension equal to the number of variables.")
  }

  if (is.matrix(start.dag) && is.null(colnames(start.dag)) && is.null(rownames(start.dag))) {
    stop("start.dag should be a named DAG.")
  }

  ## rows and columns in the order of data.dists
  if (is.matrix(start.dag)) start.dag <- .matchNames(start.dag, names(data.dists), "start.dag")

  if (is.matrix(start.dag) && !isAcyclic(start.dag)) {
    stop("start.dag should be a DAG, i.e. acyclic.")
  }

  if (is.matrix(start.dag) && any(rowSums(start.dag != 0) > max.parents)) {
    stop("start.dag should not have more parents than max.parents allows.")
  }

  if (prior.choice %!in% 1:3) {
    stop("prior.choice should be either 1,2 or 3.")
  }

  ## user prior (prior.choice = 3; a given prior.dag sets prior.choice to 3)
  if (!is.null(prior.dag)) {
    if (!is.matrix(prior.dag) || !is.numeric(prior.dag) ||
      any(dim(prior.dag) != length(data.dists))) {
      stop("prior.dag should be a squared numeric matrix with dimension equal to the number of ",
        "variables.")
    }
    if (anyNA(prior.dag) || any(prior.dag < 0 | prior.dag > 1)) {
      stop("prior.dag entries should range from zero to one (0.5 is non-informative).")
    }
    prior.dag <- .matchNames(prior.dag, names(data.dists), "prior.dag")
  }

  if (prior.choice == 3 && is.null(prior.dag)) {
    stop("prior.choice = 3 (user prior) requires prior.dag.")
  }

  if (!is.null(prior.lambda) && (!is.numeric(prior.lambda) || length(prior.lambda) != 1 ||
    is.na(prior.lambda) || prior.lambda < 0)) {
    stop("prior.lambda should be a single non-negative number.")
  }


  if (!is.numeric(heating) || length(heating) != 1) {
    stop("heating parameter should be a single number.")
  }

  ## mcmcabnHeated(): chain c has inverse temperature 1/(1 + heating * (c - 1)), so
  ## heating = 0 (no tempering) is valid; mcmcabn(): heating is the inverse temperature itself
  if (coupled && heating < 0) {
    stop("heating parameter should be a non-negative real number. Zero means no tempering; ",
      "the larger, the hotter the auxiliary chains.")
  }
  if (!coupled && heating <= 0) {
    stop("heating parameter should be a positive real number. One is neutral. Smaller than one ",
      "is heating up. Larger than one indicates the number of steps over which the temperature ",
      "is decreased linearly to one.")
  }

  ## per-node maximal number of parents, the user matrices in the order of data.dists, the
  ## node distributions and the (possibly restricted) cache
  return(invisible(list(max.parents = max.parents, start.dag = start.dag, prior.dag = prior.dag,
    data.dists = data.dists, score.cache = score.cache)))
}

## -------------------------------------------------------------------------
## Internal: a user-supplied n.var x n.var matrix (start.dag, prior.dag, query matrix)
## with row/column names is reordered to the order of 'vars' (names of data.dists);
## the names must then be exactly these variables. Without names, the matrix is taken
## as is (rows and columns in the order of 'vars'). Only row or column names: the same
## names are used for both.
## -------------------------------------------------------------------------

.matchNames <- function(m, vars, what) {
  rn <- rownames(m)
  cn <- colnames(m)
  if (is.null(rn) && is.null(cn)) {
    return(m)
  }
  if (is.null(rn)) rn <- cn
  if (is.null(cn)) cn <- rn
  ok <- function(x) length(x) == length(vars) && !anyDuplicated(x) && setequal(x, vars)
  if (!ok(rn) || !ok(cn)) {
    stop("The row and column names of ", what,
      " should be the names of the variables (data.dists).")
  }
  m <- m[match(vars, rn), match(vars, cn), drop = FALSE]
  dimnames(m) <- list(vars, vars)
  return(m)
}

## -------------------------------------------------------------------------
## Internal: maximal number of parents per node.
## 'max.parents' may be NULL (take it from the cache), a single number, a vector with
## one value per node or a list (as in abn::buildScoreCache()); a named vector/list is
## matched to names(data.dists). Returns an integer vector of length n.var that must not
## exceed the cache (the cache has no larger parent sets); smaller values restrict the
## cache (.restrictCache()). MC3 adds arcs up to these limits, whereas REV and MBR draw
## parent sets from the cache, so both must agree.
## -------------------------------------------------------------------------

.maxParentsCheck <- function(max.parents, score.cache, data.dists) {
  n.var <- length(data.dists)
  vars <- names(data.dists)

  as.node.vector <- function(mp, what) {
    if (is.list(mp)) {
      nm <- names(mp)
      if (any(vapply(mp, function(x) length(x) != 1, logical(1)))) {
        stop(what, " given as a list should contain one number per node.")
      }
      mp <- unlist(mp, use.names = FALSE)
      names(mp) <- nm
    }
    if (!is.numeric(mp) || anyNA(mp) || any(mp < 0) || any(mp != round(mp))) {
      stop(what, " should contain non-negative integers.")
    }
    if (length(mp) == 1) mp <- rep(mp, n.var)
    if (length(mp) != n.var) {
      stop(what, " should be a single number or have one value per node (", n.var, ").")
    }
    if (!is.null(names(mp)) && all(names(mp) != "")) {
      if (!setequal(names(mp), vars)) {
        stop("The names of ", what, " should be the names of data.dists.")
      }
      mp <- mp[vars]
    }
    ## abn::buildScoreCache() reduces values >= n.var to n.var - 1
    as.integer(pmin(unname(mp), n.var - 1))
  }

  ## maximal number of parents in the cache, per node
  if (!is.null(score.cache$max.parents)) {
    mp.cache <- as.node.vector(score.cache$max.parents, "score.cache$max.parents")
  } else {
    mp.cache <- vapply(seq_len(n.var), function(v) {
      as.integer(max(0, rowSums(score.cache$node.defn[score.cache$children == v, , drop = FALSE])))
    },
    integer(1))
  }

  if (is.null(max.parents)) {
    return(mp.cache)
  }

  mp <- as.node.vector(max.parents, "max.parents")
  if (any(mp > mp.cache)) {
    stop("max.parents (", paste(mp, collapse = ", "), ") exceeds the score cache (",
      paste(mp.cache, collapse = ", "),
      "): the cache has no larger parent sets. Use a smaller value, NULL to take it from the ",
      "cache, or build the cache with a larger max.parents in abn::buildScoreCache().")
  }
  return(mp)
}

## -------------------------------------------------------------------------
## Internal: restrict the cache to parent sets with at most max.parents[child] parents
## (per-node vector from .maxParentsCheck()). The result is the cache that
## abn::buildScoreCache() builds with this max.parents (same rows in the same order).
## Only the components with one entry per parent set are subset.
## -------------------------------------------------------------------------

.restrictCache <- function(score.cache, max.parents, data.dists) {
  keep <- rowSums(score.cache$node.defn) <= max.parents[score.cache$children]
  if (all(keep)) {
    return(score.cache)
  }
  n.row <- nrow(score.cache$node.defn)
  score.cache$node.defn <- score.cache$node.defn[keep, , drop = FALSE]
  for (k in c("children", "mlik", "aic", "bic", "mdl", "error.code", "hessian.accuracy",
    "used.INLA")) {
    if (length(score.cache[[k]]) == n.row) score.cache[[k]] <- score.cache[[k]][keep]
  }
  score.cache$max.parents <- max.parents
  ## retained arcs can require more parents than max.parents allows
  empty <- setdiff(seq_along(data.dists), score.cache$children)
  if (length(empty) > 0) {
    stop("max.parents leaves no parent set in the score cache for node(s) ",
      paste(names(data.dists)[empty], collapse = ", "), " (retained arcs need more parents).")
  }
  return(score.cache)
}

## a single max.parents is used for all nodes (as in abn::buildScoreCache())
nodeVector <- function(x, n.var) {
  if (length(x) == 1) rep(x, n.var) else x
}

## -------------------------------------------------------------------------
## Internal function that produces a square {0,1} matrix of dimension length(name) from the
## formula f, which has to start with ~. The terms are entries of name, separated by +;
## term1 | term2 puts a 1 in row(term1), col(term2); term1 | term2:term3: ... uses : as
## separator; . stands for all terms in name.
## -------------------------------------------------------------------------

formulaMcmcabn <- function(f, name) {
  name_orignial <- name

  f <- as.character(f)

  ## tests for consistence ----------------------------------------------------------------------

  ## transformation name + or | or : or . or name to name_name
  if (sum((c("+", "|", ":", ".") %in% unlist(strsplit(name, split = c(""))))) != 0) {
    for (i in seq_along(name)) {
      if (sum(unlist(strsplit(name[i], split = c(""))) %in% c("+")) != 0) {
        f[[2]] <- gsub(name[i], gsub("+", "_", name[i], fixed = TRUE), f[[2]], fixed = TRUE)
        name[i] <- gsub("+", "_", name[i], fixed = TRUE)
      }
      if (sum(unlist(strsplit(name[i], split = c(""))) %in% c("|")) != 0) {
        f[[2]] <- gsub(name[i], gsub("|", "_", name[i], fixed = TRUE), f[[2]], fixed = TRUE)
        name[i] <- gsub("|", "_", name[i], fixed = TRUE)
      }
      if (sum(unlist(strsplit(name[i], split = c(""))) %in% c(":")) != 0) {
        f[[2]] <- gsub(name[i], gsub(":", "_", name[i], fixed = TRUE), f[[2]], fixed = TRUE)
        name[i] <- gsub(":", "_", name[i], fixed = TRUE)
      }
      if (sum(unlist(strsplit(name[i], split = c(""))) %in% c(".")) != 0) {
        f[[2]] <- gsub(name[i], gsub(".", "_", name[i], fixed = TRUE), f[[2]], fixed = TRUE)
        name[i] <- gsub(".", "_", name[i], fixed = TRUE)
      }
    }
  }

  ## collapse name
  name.c <- paste(name, collapse = ":")
  ## Split by terms
  f.p <- strsplit(x = f[[2]], split = "+", fixed = TRUE)

  ## nothing more than name variable in the dag formula
  tmp.test <- strsplits(x = f[[2]], splits = c("+", "|", ":", "."), fixed = TRUE)
  if (sum(!(tmp.test %in% name)) != 0) {
    stop("Formula contains some variables not used in the mcmcabn search")
  }
  ## End of tests for consistence ----------------------------------------------------------------

  ## creat the void matrix
  out <- matrix(data = 0, nrow = length(name), ncol = length(name))

  ## delete all spaces
  f.p <- gsub(" ", "", f.p[[1]], fixed = TRUE)

  ## every term must be child(ren)|parent(s), otherwise it would be silently ignored
  bad <- !grepl("^[^|]+[|][^|]+$", f.p)
  if (any(bad)) {
    stop("Each term of the formula should have the form child|parent (not: ",
      paste(f.p[bad], collapse = ", "), ").")
  }

  ## replace '.' by all names
  f.p.completed <- gsub(".", name.c, f.p, fixed = TRUE)

  ## atomization of left term


  ## contruction of the output matrix
  for (i in seq_along(f.p)) {
    tmp <- f.p.completed[i]

    ## forget unique terms -> test for |
    if (grepl("|", tmp, fixed = TRUE)) {
      ## split wrt |
      tmp.p <- strsplit(x = tmp, split = "|", fixed = TRUE)

      ## test for multiple terms and contruction of the list first term
      if (grepl(":", tmp.p[[1]][1])) {
        tmp.p.p.1 <- strsplit(x = tmp.p[[1]][1], split = ":", fixed = TRUE)
      }
      if (!grepl(":", tmp.p[[1]][1])) {
        tmp.p.p.1 <- tmp.p[[1]][1]
      }

      ## test for multiple terms and contruction of the list second term
      if (grepl(":", tmp.p[[1]][2])) {
        tmp.p.p.2 <- strsplit(x = tmp.p[[1]][2], split = ":", fixed = TRUE)
      }
      if (!grepl(":", tmp.p[[1]][2])) {
        tmp.p.p.2 <- tmp.p[[1]][2]
      }

      ## loop over the
      for (j in seq_along(tmp.p.p.1[[1]])) {
        for (k in seq_along(tmp.p.p.2[[1]])) {
          ## update of matrix
          out[match(tmp.p.p.1[[1]][j], name), match(tmp.p.p.2[[1]][k], name)] <- 1
        }
      }
    }
  }

  ## avoid auto dependance
  diag(out) <- 0

  ## only 0 and 1
  out[out > 1] <- 1

  ## naming
  colnames(out) <- name_orignial
  rownames(out) <- name_orignial
  ## output
  return(out)
}


## -------------------------------------------------------------------------
## not in function
## -------------------------------------------------------------------------

"%!in%" <- function(x, y) !(x %in% y)

## -------------------------------------------------------------------------
## scoring DAGs
## -------------------------------------------------------------------------

## sum of the local scores of the parent sets of 'dag'; a parent set that is not in the
## cache is an error (min() over no match used to give +Inf, an absorbing state)
scoreDag <- function(dag, bsc.score, sc){
  return(sumLocal(localScores(dag, bsc.score, sc)))
}

## local score of node a with parent indicator vector 'parents'
localScoreOf <- function(a, parents, bsc.score, sc) {
  n.var <- length(parents)
  idx <- bsc.score$index.mcmcabn
  if (!is.null(idx)) {
    ## indexed cache (built by the samplers): row of the parent set via its key
    k <- match(sum(idx$pow[parents != 0]), idx$keys[[a]])
    row <- idx$rows[[a]][k]
  } else {
    rows <- which(bsc.score$children == a)
    k <- if (length(rows) == 0) {
      NA_integer_
    } else {
      rowMatch(unname(sc[rows, 1:n.var, drop = FALSE]), unname(parents))
    }
    row <- rows[k]
  }
  if (is.na(k)) {
    stop("The parent set of node ", a, " (", paste(which(parents != 0), collapse = ", "),
      ") is not in the score cache: the cache is incomplete.")
  }
  return(sc[row, n.var + 1])
}

## local scores of all nodes of 'dag'
localScores <- function(dag, bsc.score, sc) {
  vapply(seq_len(nrow(dag)), function(a) localScoreOf(a, dag[a, ], bsc.score, sc), numeric(1))
}

## DAG score from the local scores; summed node by node exactly as scoreDag() always did,
## so that the result is bit-identical to a full rescoring
sumLocal <- function(local) {
  score <- 0
  for (a in seq_along(local)) score <- sum(local[a], score)
  return(score)
}

## local scores of 'dag.new' from those of 'dag.old': only nodes whose parent set changed
## are looked up (Improvements 5.b)
updateLocal <- function(local, dag.old, dag.new, bsc.score, sc) {
  for (a in which(rowSums(dag.old != dag.new) > 0)) {
    local[a] <- localScoreOf(a, dag.new[a, ], bsc.score, sc)
  }
  return(local)
}

## index of the score cache, built once by the samplers and stored as
## score.cache$index.mcmcabn: per node the rows of the cache and the keys of their parent
## sets (key = sum of 2^(j - 1) over the parents j; exact for up to 52 nodes, otherwise
## no index and the cache is searched as before)
.cacheIndex <- function(sc, children, n.var) {
  if (n.var > 52) {
    return(NULL)
  }
  pow <- 2^(0:(n.var - 1))
  keys <- drop((sc[, 1:n.var, drop = FALSE] != 0) %*% pow)
  rows <- lapply(seq_len(n.var), function(v) which(children == v))
  list(rows = rows, keys = lapply(rows, function(r) keys[r]), pow = pow)
}

## -------------------------------------------------------------------------
## Start DAG
## -------------------------------------------------------------------------

## random start DAG: in a random node order, each node gets parents among the preceding
## nodes (sparse), then retained arcs are added and banned ones removed; surplus
## non-retained parents are dropped at random to respect max.parents (per-node vector).
## With retained arcs, the node order is a random topological order of the retained
## arcs, so that adding them keeps the graph acyclic. Without retained arcs and with a
## scalar max.parents, the random draws are the same as in versions <= 0.7.
randomStartDag <- function(n.var, max.parents, retain, ban) {
  max.parents <- nodeVector(max.parents, n.var)
  dag <- matrix(data = 0, nrow = n.var, ncol = n.var)
  mp <- max(max.parents)
  vec.tmp <- c(rep(1, mp), rep(0, 2 * n.var - mp))
  for (lines in 1:(n.var - 1)) {
    dag[1 + lines, 1:lines] <- sample(vec.tmp)[1:lines]
  }
  name.dag <- if (any(retain != 0)) randomTopoOrder(retain) else sample(1:n.var)
  colnames(dag) <- rownames(dag) <- name.dag
  dag <- dag[order(name.dag), order(name.dag)]
  ## constraints of the cache
  dag[retain != 0] <- 1
  dag[ban != 0] <- 0
  diag(dag) <- 0
  ## per-node limits
  for (v in which(rowSums(dag) > max.parents)) {
    pa <- which(dag[v, ] == 1 & retain[v, ] == 0)
    n.drop <- sum(dag[v, ]) - max.parents[v]
    if (n.drop > length(pa)) next  # too many retained parents: see .checkStartSupport()
    dag[v, pa[sample.int(length(pa), n.drop)]] <- 0
  }
  return(dag)
}

## random topological order (parents first) of the graph given by 'amat' (amat[child, parent])
randomTopoOrder <- function(amat) {
  left <- seq_len(nrow(amat))
  ord <- integer(0)
  while (length(left) > 0) {
    free <- left[rowSums(amat[left, left, drop = FALSE] != 0) == 0]
    if (length(free) == 0) stop("The retained arcs of the score cache contain a cycle.")
    v <- free[sample.int(length(free), 1)]
    ord <- c(ord, v)
    left <- setdiff(left, v)
  }
  return(ord)
}

## stop if a parent set of the start DAG is not in the score cache (it would get the
## score min(numeric(0)) = Inf and the chain would never leave it)
.checkStartSupport <- function(dag, score.cache, sc, node.names) {
  n.var <- nrow(dag)
  missing <- vapply(seq_len(n.var), function(a) {
    rows <- sc[score.cache$children == a, 1:n.var, drop = FALSE]
    nrow(rows) == 0 || is.na(rowMatch(unname(rows), unname(dag[a, ])))
  }, logical(1))
  if (any(missing)) {
    stop("The parent set(s) of node(s) ", paste(node.names[missing], collapse = ", "),
      " in the start DAG are not in the score cache: the start DAG violates max.parents ",
      "or the banned/retained arcs used to build the cache.")
  }
  invisible(TRUE)
}

## start.dag = "hc": greedy hill climbing on the log posterior (log score + log structural
## prior) with the MC3 neighbourhood of the sampler (mc3Moves()), so that the result respects
## the banned and retained arcs and max.parents of the (possibly restricted) cache. Each of
## 'num.searches' climbs starts from a random DAG (randomStartDag()) and moves to the best
## neighbour as long as it improves; the best local optimum is returned.
hillClimbDag <- function(n.var, retain, ban, max.parents, score.cache, sc, prior.choice,
                         prior.lambda, prior.dag, num.searches = 100, max.steps = 500) {
  log.post <- function(dag, local) {
    sumLocal(local) + logPriorDag(dag, prior.choice, prior.lambda, prior.dag)
  }
  best.dag <- NULL
  best.val <- -Inf
  for (s in seq_len(num.searches)) {
    dag <- randomStartDag(n.var, max.parents, retain, ban)
    dimnames(dag) <- NULL
    local <- localScores(dag, score.cache, sc)
    val <- log.post(dag, local)
    for (step in seq_len(max.steps)) {
      new.dag <- NULL
      for (move in c("addition", "removal", "reversal")) {
        V <- which(mc3Moves(dag, move, retain, ban, max.parents), arr.ind = TRUE)
        for (i in seq_len(nrow(V))) {
          g <- mc3Apply(dag, move, a = V[i, 1], b = V[i, 2])
          l <- updateLocal(local, dag, g, score.cache, sc)
          v <- log.post(g, l)
          if (v > val) {
            new.dag <- g
            new.local <- l
            val <- v
          }
        }
      }
      if (is.null(new.dag)) break
      dag <- new.dag
      local <- new.local
    }
    if (val > best.val) {
      best.dag <- dag
      best.val <- val
    }
  }
  return(best.dag)
}

## -------------------------------------------------------------------------
## log structural prior of a DAG (up to a constant)
##   prior.choice 1: uniform
##   prior.choice 2: Koivisto & Sood (2004), prod_i 1 / choose(n.var - 1, |pa_i|)
##   prior.choice 3: user prior, exp(-prior.lambda * sum |G - prior.dag|)
## -------------------------------------------------------------------------

logPriorDag <- function(dag, prior.choice, prior.lambda = NULL, prior.dag = NULL) {
  switch(as.character(prior.choice),
    "1" = 0,
    "2" = -sum(lchoose(nrow(dag) - 1, rowSums(dag))),
    "3" = -prior.lambda * sum(abs(dag - prior.dag)))
}

## -------------------------------------------------------------------------
## Helpers for the parent-set resampling moves (REV, MBR)
## -------------------------------------------------------------------------

## TRUE if the graph (nonzero entries, diagonal ignored) has no directed cycle;
## topoSortMAT(index = TRUE) returns -1 for cyclic graphs, with or without dimnames
isAcyclic <- function(dag) {
  m <- unname(1 * (dag != 0))
  diag(m) <- 0
  topoSortMAT(m, index = TRUE)[1] != -1
}

## all descendants of node v (adjacency convention dag[child, parent] == 1)
dagDescendants <- function(dag, v) {
  desc <- integer(0)
  front <- v
  while (length(front) > 0) {
    ch <- which(rowSums(dag[, front, drop = FALSE]) > 0)
    ch <- setdiff(ch, desc)
    desc <- c(desc, ch)
    front <- ch
  }
  return(sort(desc))
}

## parent sets of node v in the score cache that contain all nodes in 'include'
## and none of the nodes in 'exclude'; returns the parent matrix and the scores
localCandidates <- function(v, sc, score.cache, n.var, include = NULL, exclude = NULL) {
  idx <- score.cache$index.mcmcabn
  rows <- sc[if (is.null(idx)) score.cache$children == v else idx$rows[[v]], , drop = FALSE]
  pa <- rows[, 1:n.var, drop = FALSE]
  keep <- rep(TRUE, nrow(pa))
  if (length(include) > 0) {
    keep <- keep & rowSums(pa[, include, drop = FALSE] == 1) == length(include)
  }
  if (length(exclude) > 0) {
    keep <- keep & rowSums(pa[, exclude, drop = FALSE] == 0) == length(exclude)
  }
  return(list(parents = unname(pa[keep, , drop = FALSE]), score = unname(rows[keep, n.var + 1])))
}

## log weights (tempered local score + local log prior) of candidate parent sets of node v
localLogWeights <- function(cand, v, heating, prior.choice, prior.lambda = NULL, prior.dag = NULL) {
  pa <- cand$parents
  lp <- switch(as.character(prior.choice),
    "1" = 0,
    "2" = -lchoose(ncol(pa) - 1, rowSums(pa)),
    "3" = -prior.lambda * rowSums(abs(sweep(pa, 2, prior.dag[v, ]))))
  return(heating * (cand$score + lp))
}

## arcs that may be reversed: rows (child, parent) of arcs that are not retained and
## whose reversal is not banned
revArcs <- function(dag, retain, ban) {
  which(dag == 1 & retain != 1 & t(ban) != 1, arr.ind = TRUE)
}

logSumExp <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}

## index of the row of 'mat' equal to 'vec' (NA if none)
rowMatch <- function(mat, vec) {
  k <- which(rowSums(mat != matrix(vec, nrow(mat), ncol(mat), byrow = TRUE)) == 0)
  if (length(k) == 0) NA_integer_ else k[1]
}
