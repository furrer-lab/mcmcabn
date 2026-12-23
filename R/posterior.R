## -------------------------------------------------------------------------
## Summaries of a sample of DAGs (dev/Design.md P2, layer 2): every summary is the average over
## the sampled DAGs of a property of each DAG. All DAGs of x$dags are used (the state at the end of
## the burn-in and the returned DAGs), as query() of version 1.0.0.
## -------------------------------------------------------------------------

posteriorEdges <- function(x, type = c("arc", "directed", "adjacency", "blanket"),
                           max.parents = c("ignore", "flag", "strict")) {
  .checkSample(x)
  type <- match.arg(type)
  max.parents <- match.arg(max.parents)
  if (max.parents == "strict") {
    stop("max.parents = \"strict\" is not implemented yet.")
  }
  vars <- names(x$data.dists)
  p <- length(vars)

  ## each distinct DAG once, with its proportion in the sample
  s <- .distinctDags(x)
  feature <- switch(type,
    arc = function(d) d,
    adjacency = function(d) 1L * ((d + t(d)) > 0),
    blanket = moralGraph,
    directed = {
      cons <- .sampleConstraints(x)
      function(d) {
        m <- mpdag(d, banned = cons$banned, retained = cons$retained)
        m * (1L - t(m))  # directed arcs only
      }
    }
  )
  out <- matrix(0, p, p)
  for (k in seq_along(s$weight)) {
    out <- out + s$weight[k] * feature(s$dags[[k]])
  }
  dimnames(out) <- list(vars, vars)

  ## a per-node max.parents can exclude some DAGs of a class (dev/Design.md P7, P8)
  if (type == "directed" && max.parents == "flag") {
    mp <- .sampleConstraints(x)$max.parents
    if (length(unique(mp)) > 1) {
      split <- sapply(s$dags, function(d) {
        m <- mpdag(d, banned = cons$banned, retained = cons$retained)
        any(sapply(.mpdagMembers(m), function(g) any(rowSums(g) > mp)))
      })
      attr(out, "max.parents.split") <- sum(s$weight[split])
      if (any(split)) {
        warning("For ", round(100 * sum(s$weight[split]), 1), "% of the sampled DAGs the ",
          "class contains DAGs with more parents than max.parents allows: some edges reported ",
          "as undirected may be directed by max.parents.")
      }
    } else {
      attr(out, "max.parents.split") <- 0
    }
  }
  return(out)
}

posteriorFeature <- function(x, feature) {
  .checkSample(x)
  vars <- names(x$data.dists)
  s <- .distinctDags(x)
  if (is.function(feature)) {
    has <- vapply(s$dags, function(d) {
      dimnames(d) <- list(vars, vars)
      r <- feature(d)
      if (!is.logical(r) || length(r) != 1 || is.na(r)) {
        stop("The function feature should return TRUE or FALSE (one value, not NA) for a DAG.")
      }
      r
    }, logical(1))
  } else {
    m <- .featureMasks(feature, vars)
    has <- vapply(s$dags, function(d) all(d[m$present] == 1) && all(d[m$absent] == 0),
      logical(1))
  }
  return(sum(s$weight[has]))
}

## arcs required (present) and excluded (absent) by a formula or a matrix (as query() of
## version 1.0.0)
.featureMasks <- function(feature, vars) {
  n.var <- length(vars)
  if (is.matrix(feature)) {
    if (!all(dim(feature) == c(n.var, n.var))) {
      stop("The feature matrix should be a square matrix with dimension equal to the number of ",
        "variables.")
    }
    if (anyNA(feature) || !all(feature %in% c(-1, 0, 1))) {
      stop("The feature matrix entries should be 1 (required arc), -1 (excluded arc) or 0.")
    }
    feature <- .matchNames(feature, vars, "the feature matrix")
    return(list(present = feature == 1, absent = feature == -1))
  }
  if (!inherits(feature, "formula")) {
    stop("feature should be a formula, a matrix or a function of a DAG.")
  }
  f <- as.character(feature)
  if (length(f) != 2) {
    stop("A feature formula should be one-sided: ~ child|parent + ...")
  }
  ## signed terms: '+term' required, '-term' excluded (+ and - outside backticks)
  terms <- splitOutsideBackticks(f[2], c("+", "-"))
  excluded <- attr(terms, "sep") == "-"
  terms <- as.vector(terms)
  ## a formula starting with a sign (~ -a|b) gives an empty first piece
  if (length(terms) > 1 && trimws(terms[1]) == "") {
    terms <- terms[-1]
    excluded <- excluded[-1]
  }
  to.matrix <- function(tt) {
    if (length(tt) == 0) {
      return(matrix(0, n.var, n.var))
    }
    formulaTermsMatrix(tt, name = vars)
  }
  present <- to.matrix(terms[!excluded]) == 1
  absent <- to.matrix(terms[excluded]) == 1
  if (!any(present) && !any(absent)) {
    stop("The formula does not specify any arc (child|parent with child and parent different).")
  }
  return(list(present = present, absent = absent))
}

posteriorGraphs <- function(x, type = c("dag", "mpdag"),
                            max.parents = c("ignore", "flag", "strict"), window = NULL) {
  .checkSample(x)
  type <- match.arg(type)
  max.parents <- match.arg(max.parents)
  if (max.parents == "strict") {
    stop("max.parents = \"strict\" is not implemented yet.")
  }
  if (!is.null(window) && (!is.numeric(window) || length(window) != 1 || is.na(window) ||
    window < 0)) {
    stop("window should be NULL or a non-negative number (a log Bayes factor).")
  }
  vars <- names(x$data.dists)
  p <- length(vars)
  s <- .distinctDags(x)
  n <- dim(x$dags)[3]
  count <- round(s$weight * n)
  score <- as.vector(x$scores)[s$first]   # the same DAG has the same score
  ## log Bayes factor of the best sampled DAG against a DAG of score sc: the difference of the
  ## log marginal likelihoods, or half the difference of bic, aic or mdl (the log target)
  lower.better <- isTRUE(x[["score"]] %in% c("bic", "aic", "mdl"))
  logBf <- if (lower.better) {
    function(sc) (sc - min(score)) / 2
  } else {
    function(sc) max(score) - sc
  }

  if (type == "dag") {
    o <- order(-count, s$first)
    graphs <- s$dags[o]
    out <- data.frame(frequency = count[o] / n, cumulative = 0, count = count[o],
      score = score[o], log.bf = logBf(score[o]), arcs = vapply(graphs, sum, numeric(1)),
      first = s$first[o])
  } else {
    cons <- .sampleConstraints(x)
    m <- lapply(s$dags, mpdag, banned = cons$banned, retained = cons$retained)
    key <- vapply(m, paste, character(1), collapse = "")
    cls <- match(key, unique(key))         # class of each distinct DAG
    cnt <- as.vector(tapply(count, cls, sum))
    first <- as.vector(tapply(s$first, cls, min))
    o <- order(-cnt, first)
    graphs <- m[match(seq_along(cnt), cls)][o]
    score.min <- as.vector(tapply(score, cls, min))[o]
    score.max <- as.vector(tapply(score, cls, max))[o]
    out <- data.frame(frequency = cnt[o] / n, cumulative = 0, count = cnt[o],
      n.dags = tabulate(cls, length(cnt))[o], score.min = score.min, score.max = score.max,
      log.bf = logBf(if (lower.better) score.min else score.max),
      edges = vapply(graphs, function(g) sum((g + t(g)) > 0) / 2, numeric(1)),
      undirected = vapply(graphs, function(g) sum(g == 1 & t(g) == 1) / 2, numeric(1)),
      first = first[o])
    if (max.parents == "flag") {
      mp <- cons$max.parents
      out$max.parents.split <- if (length(unique(mp)) > 1) {
        vapply(graphs, function(g) any(vapply(.mpdagMembers(g), function(d) any(rowSums(d) > mp),
          logical(1))), logical(1))
      } else {
        rep(FALSE, length(graphs))
      }
      if (any(out$max.parents.split)) {
        warning(sum(out$max.parents.split), " of the ", nrow(out), " classes contain DAGs with ",
          "more parents than max.parents allows: some edges reported as undirected may be ",
          "directed by max.parents.")
      }
    }
  }
  if (!is.null(window)) {
    keep <- out$log.bf <= window
    out <- out[keep, , drop = FALSE]
    graphs <- graphs[keep]
    rownames(out) <- NULL
  }
  out$cumulative <- cumsum(out$frequency)
  attr(out, "graphs") <- array(unlist(graphs), c(p, p, length(graphs)),
    dimnames = list(vars, vars, NULL))
  attr(out, "type") <- type
  return(out)
}

## an object of class mcmcabn
.checkSample <- function(x) {
  if (!inherits(x, "mcmcabn")) {
    stop("x should be the output of mcmcabn() or mcmcabnHeated() (class 'mcmcabn').")
  }
  invisible(TRUE)
}

## banned and retained arcs and max.parents of the sample (stored since version 1.1.0)
.sampleConstraints <- function(x) {
  if (is.null(x$dag.banned) || is.null(x$dag.retained) || is.null(x$max.parents)) {
    stop("x does not contain the banned and retained arcs and max.parents of the sample ",
      "(created before version 1.1.0): run the sampler again.")
  }
  list(banned = x$dag.banned, retained = x$dag.retained, max.parents = x$max.parents)
}

## the distinct DAGs of the sample (in the order of their first occurrence) and their
## proportions
.distinctDags <- function(x) {
  key <- apply(x$dags, 3, paste, collapse = "")
  u <- unique(key)
  first <- match(u, key)
  p <- dim(x$dags)[1]
  list(dags = lapply(first, function(k) matrix(x$dags[, , k], p, p)),
    weight = tabulate(match(key, u), length(u)) / length(key), first = first)
}
