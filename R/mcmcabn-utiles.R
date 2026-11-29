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

  ## c(returned, discarded, burn-in): whole numbers, at least one returned DAG
  if (!is.numeric(mcmc.scheme) || length(mcmc.scheme) != 3 || any(!is.finite(mcmc.scheme)) ||
    any(mcmc.scheme != round(mcmc.scheme)) || any(mcmc.scheme < 0) || mcmc.scheme[1] < 1) {
    stop("An MCMC scheme have to be provided. It should be such that c(returned, discarded, ",
      "burn-in) made of non negative integers, with at least one returned DAG.")
  }

  ## single finite number
  is.scalar <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)

  if (!is.scalar(seed)) {
    stop("seed should be a single number.")
  }

  if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) {
    stop("verbose should be TRUE or FALSE.")
  }

  if (!is.null(start.dag) &&
    !(is.matrix(start.dag) && (is.numeric(start.dag) || is.logical(start.dag))) &&
    !(is.character(start.dag) && length(start.dag) == 1 && start.dag %in% c("random", "hc"))) {
    stop("start.dag should be \"random\", \"hc\" or a named adjacency matrix.")
  }

  if (!is.scalar(prob.rev) || prob.rev > 1 || prob.rev < 0) {
    stop("prob.rev should be a probability.")
  }

  if (!is.scalar(prob.mbr) || prob.mbr > 1 || prob.mbr < 0) {
    stop("prob.mbr should be a probability.")
  }

  if (prob.rev + prob.mbr > 1) {
    stop("prob.rev + prob.mbr should not exceed one (the remainder is the MC3 probability).")
  }

  ## no MC3 moves: REV alone is not irreducible, MBR alone mixes very slowly
  if (prob.rev + prob.mbr > 1 - 1e-12) {
    warning("prob.rev + prob.mbr = 1: no MC3 moves. REV alone cannot reach all DAGs (e.g. ",
      "never leaves the empty DAG) and MBR alone mixes very slowly; the sample may not ",
      "represent the posterior. Use them in addition to MC3 moves.")
  }

  ## the node distributions are taken from the cache (as in abn::mostProbable()); nodes are
  ## identified by their position in the cache, data.dists names all output
  data.dists <- score.cache$data.dists
  if (length(data.dists) == 0 || is.null(names(data.dists)) ||
    length(data.dists) != max(score.cache$children)) {
    stop("The score cache should contain the named list data.dists of all its variables, ",
      "as built by abn::buildScoreCache().")
  }

  ## abn accepts banned arcs with ones on the diagonal (e.g. 1 - an allow matrix with zero
  ## diagonal) and stores them as given; a node is never its own parent, so the diagonal carries
  ## no information and is set to zero
  if (is.matrix(score.cache$dag.banned)) diag(score.cache$dag.banned) <- 0
  .checkCacheFormat(score.cache, names(data.dists))
  max.parents <- .maxParentsCheck(max.parents, score.cache, data.dists)
  ## a smaller max.parents than in the cache restricts the cache to these parent sets
  score.cache <- .restrictCache(score.cache, max.parents, data.dists)
  .checkCache(score.cache, max.parents, names(data.dists))

  if (is.matrix(start.dag) && any(dim(start.dag) != length(data.dists))) {
    stop("start.dag should be a squared matrix with dimension equal to the number of variables.")
  }

  ## a user DAG is taken as given: zeros and ones (or FALSE/TRUE), no arc from a node to itself
  if (is.matrix(start.dag) && (anyNA(start.dag) || !all(start.dag %in% c(0, 1)))) {
    stop("start.dag should contain only zeros and ones (no NA).")
  }

  if (is.matrix(start.dag) && any(diag(start.dag) != 0)) {
    stop("start.dag should have a zero diagonal (no arc from a node to itself).")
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

  if (!is.scalar(prior.choice) || prior.choice %!in% 1:3) {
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

  if (!is.null(prior.lambda) && (!is.scalar(prior.lambda) || prior.lambda < 0)) {
    stop("prior.lambda should be a single non-negative number.")
  }


  if (!is.scalar(heating)) {
    stop("heating parameter should be a single finite number.")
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
    if (!is.numeric(mp) || any(!is.finite(mp)) || any(mp < 0) || any(mp != round(mp))) {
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

## -------------------------------------------------------------------------
## Internal: the parent sets of the cache must be exactly the admissible ones. MC3 adds and
## removes arcs within max.parents and the banned/retained arcs and needs every such parent
## set in the cache; REV and MBR draw parent sets from the cache rows and rely on them being
## admissible; a parent set must have one row (one score). Checked: node.defn is a 0/1
## matrix with one column per node, children are node indices, no node is its own parent,
## every row respects max.parents (per-node vector) and the banned/retained arcs, no parent
## set appears twice, and no admissible parent set is missing (the number of rows of each
## node equals the number of admissible parent sets). .checkCacheFormat() checks the format
## before the cache is used, .checkCache() the parent sets after the restriction to
## max.parents.
## -------------------------------------------------------------------------

.checkCacheFormat <- function(score.cache, vars) {
  n.var <- length(vars)
  nd <- score.cache$node.defn
  ch <- score.cache$children
  if (!is.matrix(nd) || ncol(nd) != n.var || anyNA(nd) || !all(nd %in% c(0, 1))) {
    stop("The score cache is inconsistent: node.defn should be a 0/1 matrix with one column ",
      "per variable.")
  }
  if (length(ch) != nrow(nd) || anyNA(ch) || any(ch != round(ch)) || any(ch < 1 | ch > n.var)) {
    stop("The score cache is inconsistent: children should give the node (1, ..., ", n.var,
      ") of each row of node.defn.")
  }
  ## banned and retained arcs: n.var x n.var 0/1 matrices [child, parent] in the order of the
  ## variables, zero diagonal of the retained arcs (that of the banned arcs is set to zero by
  ## .testsMcmcabn()); no arc both banned and retained, retained arcs acyclic
  cons <- list(dag.banned = score.cache$dag.banned, dag.retained = score.cache$dag.retained)
  for (nm in names(cons)) {
    m <- cons[[nm]]
    if (is.null(m)) next
    if (!is.matrix(m) || any(dim(m) != n.var) || anyNA(m) || !all(m %in% c(0, 1))) {
      stop("The score cache is inconsistent: ", nm, " should be a ", n.var, " x ", n.var,
        " matrix of zeros and ones.")
    }
    if (nm == "dag.retained" && any(diag(m) != 0)) {
      stop("The score cache is inconsistent: ", nm, " should have a zero diagonal.")
    }
    dn <- dimnames(m)
    if ((!is.null(dn[[1]]) && !identical(dn[[1]], vars)) ||
      (!is.null(dn[[2]]) && !identical(dn[[2]], vars))) {
      stop("The score cache is inconsistent: the row and column names of ", nm,
        " should be the variable names, in the order of data.dists.")
    }
  }
  if (!is.null(cons$dag.banned) && !is.null(cons$dag.retained) &&
    any(cons$dag.banned == 1 & cons$dag.retained == 1)) {
    stop("The score cache is inconsistent: some arcs are both banned and retained.")
  }
  if (!is.null(cons$dag.retained) && !isAcyclic(cons$dag.retained)) {
    stop("The score cache is inconsistent: the retained arcs contain a cycle.")
  }
  invisible(TRUE)
}

.checkCache <- function(score.cache, max.parents, vars) {
  n.var <- length(vars)
  nd <- score.cache$node.defn
  ch <- score.cache$children
  retain <- score.cache$dag.retained
  ban <- score.cache$dag.banned
  if (is.null(retain)) retain <- matrix(0, n.var, n.var)
  if (is.null(ban)) ban <- matrix(0, n.var, n.var)
  retain <- unname(retain != 0)
  ban <- unname(ban != 0)
  if (any(rowSums(retain) > max.parents)) {
    stop("The retained arcs give node(s) ",
      paste(vars[rowSums(retain) > max.parents], collapse = ", "),
      " more parents than max.parents allows.")
  }

  ## rows that are not admissible: self-parent, too many parents, banned or missing retained
  ## parents
  bad <- nd[cbind(seq_along(ch), ch)] == 1 | rowSums(nd) > max.parents[ch] |
    rowSums(nd == 1 & ban[ch, , drop = FALSE]) > 0 |
    rowSums(nd == 0 & retain[ch, , drop = FALSE]) > 0
  if (any(bad)) {
    stop("The score cache is inconsistent: it contains parent sets of node(s) ",
      paste(vars[sort(unique(ch[bad]))], collapse = ", "), " that are not admissible ",
      "(the node itself, more than max.parents, a banned arc or without a retained arc).")
  }

  ## each parent set once
  dup <- duplicated(cbind(ch, nd))
  if (any(dup)) {
    stop("The score cache is inconsistent: parent sets of node(s) ",
      paste(vars[sort(unique(ch[dup]))], collapse = ", "), " appear more than once.")
  }

  ## all admissible parent sets: free parents (not the node, not banned, not retained) and
  ## at most max.parents - #retained of them
  n.adm <- vapply(seq_len(n.var), function(v) {
    n.free <- sum(!ban[v, -v] & !retain[v, -v])
    k <- max.parents[v] - sum(retain[v, ])
    if (k < 0) 0 else sum(choose(n.free, 0:min(k, n.free)))
  }, numeric(1))
  n.rows <- tabulate(ch, nbins = n.var)
  missing <- n.rows < n.adm
  if (any(missing)) {
    stop("The score cache is incomplete: parent sets of node(s) ",
      paste(vars[missing], collapse = ", "), " are missing (", paste(n.rows[missing],
        collapse = ", "), " instead of ", paste(n.adm[missing], collapse = ", "), "). ",
      "All parent sets allowed by max.parents and the banned/retained arcs are needed.")
  }
  invisible(TRUE)
}

## a single max.parents is used for all nodes (as in abn::buildScoreCache())
nodeVector <- function(x, n.var) {
  if (length(x) == 1) rep(x, n.var) else x
}

## -------------------------------------------------------------------------
## Internal function that produces a square {0,1} matrix of dimension length(name) from the
## formula f, which has to start with ~. The terms are separated by +; each term is
## children|parents, where children and parents are variable names separated by : and
## . stands for all variables; it puts a 1 in rows(children), columns(parents).
## The formula is split into tokens, which are matched exactly to the names: the names are
## never rewritten, so e.g. x.1 and x_1 are different variables. The text is split only
## outside backticks, so names with +, -, |, : or spaces are given in backticks.
## formulaMcmcabn() takes a formula, formulaTermsMatrix() the terms "child|parent" as text.
## -------------------------------------------------------------------------

formulaMcmcabn <- function(f, name) {
  f <- as.character(f)
  formulaTermsMatrix(splitOutsideBackticks(f[[length(f)]], "+"), name)
}

## split the text x at the characters in 'sep' that are not between backticks; the attribute
## "sep" gives the separator before each piece ("" for the first)
splitOutsideBackticks <- function(x, sep) {
  ch <- strsplit(x, "", fixed = TRUE)[[1]]
  inside <- cumsum(ch == "`") %% 2 == 1
  cut <- which(ch %in% sep & !inside)
  pieces <- substring(x, c(1, cut + 1), c(cut - 1, length(ch)))
  attr(pieces, "sep") <- c("", ch[cut])
  pieces
}

formulaTermsMatrix <- function(terms, name) {
  ## tokens: without surrounding spaces and backticks (non-syntactic names)
  tokens <- function(x) gsub("^`|`$", "", trimws(x))

  sides <- lapply(terms, function(tt) as.vector(splitOutsideBackticks(tt, "|")))
  ## every term must be child(ren)|parent(s), otherwise it would be silently ignored
  bad <- vapply(sides, function(sd) length(sd) != 2 || any(trimws(sd) == ""), logical(1))
  if (any(bad)) {
    stop("Each term of the formula should have the form child|parent (not: ",
      paste(trimws(terms[bad]), collapse = ", "), ").")
  }

  vars <- lapply(sides, function(sd) {
    lapply(sd, function(s) tokens(as.vector(splitOutsideBackticks(s, ":"))))
  })
  unknown <- setdiff(unlist(vars), c(name, "."))
  if (length(unknown) > 0) {
    stop("Formula contains some variables not used in the mcmcabn search: ",
      paste(unknown, collapse = ", "),
      if (any(grepl("[-+|: ]", name))) " (names with +, -, |, : or spaces need backticks)", ".")
  }

  out <- matrix(data = 0, nrow = length(name), ncol = length(name))
  index <- function(v) if (any(v == ".")) seq_along(name) else match(v, name)
  for (v in vars) out[index(v[[1]]), index(v[[2]])] <- 1

  ## no arc from a node to itself
  diag(out) <- 0

  colnames(out) <- rownames(out) <- name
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
  for (lines in seq_len(n.var - 1)) {
    dag[1 + lines, 1:lines] <- sample(vec.tmp)[1:lines]
  }
  name.dag <- if (any(retain != 0)) randomTopoOrder(retain) else sample(1:n.var)
  colnames(dag) <- rownames(dag) <- name.dag
  dag <- dag[order(name.dag), order(name.dag), drop = FALSE]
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
  ## the log posterior is a sum over nodes of local log score + local log prior: a move only
  ## changes the terms of the nodes whose parent sets change (one node; two for a reversal)
  node.val <- function(v, pa) {
    localScoreOf(v, pa, score.cache, sc) + switch(as.character(prior.choice),
      "1" = 0,
      "2" = -lchoose(n.var - 1, sum(pa)),
      "3" = -prior.lambda * sum(abs(pa - prior.dag[v, ])))
  }
  best.dag <- NULL
  best.val <- -Inf
  for (s in seq_len(num.searches)) {
    dag <- randomStartDag(n.var, max.parents, retain, ban)
    dimnames(dag) <- NULL
    cur <- vapply(seq_len(n.var), function(v) node.val(v, dag[v, ]), numeric(1))
    ## toggle[a, b]: term of node a if the arc b -> a is added or removed; computed when
    ## first needed and reset for the nodes whose parent sets change
    toggle <- matrix(NA_real_, n.var, n.var)
    delta.of <- function(a, b) {
      if (is.na(toggle[a, b])) {
        pa <- dag[a, ]
        pa[b] <- 1 - pa[b]
        toggle[a, b] <<- node.val(a, pa)
      }
      toggle[a, b] - cur[a]
    }
    for (step in seq_len(max.steps)) {
      ## best neighbour (first one in case of ties), in the order addition, removal, reversal
      best.delta <- 0
      best.move <- NULL
      for (move in c("addition", "removal", "reversal")) {
        V <- which(mc3Moves(dag, move, retain, ban, max.parents), arr.ind = TRUE)
        for (i in seq_len(nrow(V))) {
          a <- V[i, 1]
          b <- V[i, 2]
          delta <- delta.of(a, b)
          if (move == "reversal") delta <- delta + delta.of(b, a)
          if (delta > best.delta) {
            best.delta <- delta
            best.move <- list(move = move, a = a, b = b)
          }
        }
      }
      if (is.null(best.move)) break
      a <- best.move$a
      b <- best.move$b
      changed <- if (best.move$move == "reversal") c(a, b) else a
      cur[changed] <- toggle[cbind(changed, c(b, a)[seq_along(changed)])]
      dag <- mc3Apply(dag, best.move$move, a, b)
      toggle[changed, ] <- NA_real_
    }
    val <- sum(cur)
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

## The log target of a DAG is a sum of n.var local log scores and the log structural prior;
## the moves compute such sums, their differences and log-sum-exps of local log weights. With
## extreme (finite) local scores or prior.lambda these overflow to +-Inf, and Inf - Inf gives
## NaN acceptance and proposal probabilities. B bounds the absolute log target of every DAG
## (and of every local log weight); 4 B finite leaves room for the differences and sums.
.checkLogTarget <- function(log.score, children, n.var, prior.choice, prior.lambda) {
  b.score <- sum(vapply(split(abs(log.score), children), max, numeric(1)))
  b.prior <- switch(as.character(prior.choice),
    "1" = 0,
    "2" = n.var * max(lchoose(n.var - 1, 0:(n.var - 1))),
    "3" = prior.lambda * n.var^2)
  if (!is.finite(4 * (b.score + b.prior))) {
    stop("The log posterior of the DAGs is too large to be computed (|log score| up to ",
      signif(b.score, 3), ", |log prior| up to ", signif(b.prior, 3), "): ",
      "use a smaller prior.lambda or rescale the scores.")
  }
  invisible(TRUE)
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

## constraints of the sample, stored in the output (needed to compute MPDAGs of the sampled
## DAGs, Design.md P3): banned and retained arcs as 0/1 matrices [child, parent] and the
## per-node max.parents, named by the variables
.constraintsOutput <- function(ban, retain, max.parents, data.dists) {
  vars <- names(data.dists)
  n.var <- length(vars)
  as01 <- function(m) matrix(1L * (m != 0), n.var, n.var, dimnames = list(vars, vars))
  list(dag.banned = as01(ban), dag.retained = as01(retain),
    max.parents = setNames(rep_len(as.integer(max.parents), n.var), vars))
}
