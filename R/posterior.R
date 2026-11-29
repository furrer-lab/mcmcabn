## -------------------------------------------------------------------------
## Summaries of a sample of DAGs (Design.md P2, layer 2): every summary is the average over the
## sampled DAGs of a property of each DAG. All DAGs of x$dags are used (the state at the end of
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
  attr(out, "type") <- type

  ## a per-node max.parents can exclude some DAGs of a class (Design.md P7, P8)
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
