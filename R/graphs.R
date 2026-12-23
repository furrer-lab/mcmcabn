## -------------------------------------------------------------------------
## Functions of a single graph (dev/Design.md P2, layer 1): the maximally oriented PDAG (MPDAG)
## of a DAG given banned and retained arcs (the CPDAG without them) and the moral graph.
## Convention of the package: dag[child, parent] = 1.
## -------------------------------------------------------------------------

mpdag <- function(dag, banned = NULL, retained = NULL) {
  dag <- .graphInput(dag, "dag")
  p <- nrow(dag)
  vars <- rownames(dag)
  if (!isAcyclic(dag)) {
    stop("dag should be acyclic.")
  }
  ban <- .constraintInput(banned, p, vars, "banned")
  ret <- .constraintInput(retained, p, vars, "retained")
  diag(ban) <- 0  # a node is never its own parent (as for the cache, BugFixes #51)
  if (any(ret == 1 & ban == 1)) {
    stop("Some arcs are both banned and retained.")
  }
  if (any(dag == 1 & ban == 1)) {
    stop("dag contains banned arcs.")
  }
  if (any(dag == 0 & ret == 1)) {
    stop("dag does not contain all retained arcs.")
  }

  ## work with A[i, j] = 1 for the arc i -> j
  A <- t(dag) == 1
  adj <- A | t(A)
  D <- matrix(FALSE, p, p)  # D[i, j]: the arc i -> j is directed in the MPDAG
  ## v-structures i -> j <- k with i and k not adjacent
  for (j in seq_len(p)) {
    pa <- which(A[, j])
    for (i in pa) {
      if (any(!adj[i, setdiff(pa, i)])) D[i, j] <- TRUE
    }
  }
  ## background knowledge: retained arcs, and arcs whose reverse is banned
  D <- D | (A & t(ret == 1)) | (A & ban == 1)

  D <- .meekClosure(D, adj)
  U <- adj & !D & !t(D)
  out <- t(D | U) * 1L
  dimnames(out) <- dimnames(dag)
  return(out)
}

cpdag <- function(dag) {
  mpdag(dag)
}

moralGraph <- function(dag) {
  dag <- .graphInput(dag, "dag")
  if (!isAcyclic(dag)) {
    stop("dag should be acyclic.")
  }
  m <- (dag == 1) | t(dag == 1)
  ## marry the parents of every node
  for (k in seq_len(nrow(dag))) {
    pa <- which(dag[k, ] == 1)
    m[pa, pa] <- TRUE
  }
  diag(m) <- FALSE
  out <- m * 1L
  dimnames(out) <- dimnames(dag)
  return(out)
}

## closure under Meek's rules R1-R4 (Meek, 1995): D[i, j] TRUE for the directed arc i -> j,
## adj the (symmetric) skeleton; edges are oriented until no rule applies
.meekClosure <- function(D, adj) {
  p <- nrow(D)
  repeat {
    U <- adj & !D & !t(D)  # undirected edges
    changed <- FALSE
    for (a in seq_len(p)) {
      for (b in which(U[a, ])) {
        if (!U[a, b]) next
        orient <-
          ## R1: c -> a - b, c and b not adjacent
          any(D[, a] & !adj[, b] & seq_len(p) != b) ||
          ## R2: a -> c -> b
          any(D[a, ] & D[, b]) ||
          ## R3: a - c -> b, a - d -> b, c and d not adjacent
          .meekR3(a, b, U, D, adj) ||
          ## R4: a - c -> d -> b, c and b not adjacent, a and d adjacent
          .meekR4(a, b, U, D, adj)
        if (orient) {
          D[a, b] <- TRUE
          U[a, b] <- U[b, a] <- FALSE
          changed <- TRUE
        }
      }
    }
    if (!changed) break
  }
  D
}

## all DAGs represented by an MPDAG m ([child, parent], undirected edges symmetric): orient
## one undirected edge in both directions and close under Meek's rules, recursively. By the
## completeness of Meek's rules (Meek, 1995) every orientation of an undirected edge of an
## MPDAG is part of some DAG of it, so every branch ends in a different DAG of the class.
.mpdagMembers <- function(m) {
  A <- t(m == 1)
  adj <- A | t(A)
  members <- function(D) {
    U <- adj & !D & !t(D)
    if (!any(U)) {
      out <- t(D) * 1L
      dimnames(out) <- dimnames(m)
      return(list(out))
    }
    e <- which(U, arr.ind = TRUE)[1, ]
    D1 <- D
    D1[e[1], e[2]] <- TRUE
    D2 <- D
    D2[e[2], e[1]] <- TRUE
    c(members(.meekClosure(D1, adj)), members(.meekClosure(D2, adj)))
  }
  members(A & !t(A))
}

## R3: a - c -> b and a - d -> b with c and d not adjacent
.meekR3 <- function(a, b, U, D, adj) {
  cs <- which(U[a, ] & D[, b])
  if (length(cs) < 2) {
    return(FALSE)
  }
  any(!adj[cs, cs][upper.tri(diag(length(cs)))])
}

## R4: a - c -> d -> b with c and b not adjacent and a and d adjacent
.meekR4 <- function(a, b, U, D, adj) {
  for (c in which(U[a, ] & !adj[, b])) {
    if (any(D[c, ] & D[, b] & adj[a, ])) {
      return(TRUE)
    }
  }
  FALSE
}

## a graph [child, parent]: square 0/1 matrix without NA, zero diagonal; names (if any) the
## same for rows and columns
.graphInput <- function(m, what) {
  if (!is.matrix(m) || nrow(m) != ncol(m) || nrow(m) == 0) {
    stop(what, " should be a square matrix.")
  }
  if (anyNA(m) || !all(m %in% c(0, 1))) {
    stop(what, " should contain only zeros and ones (no NA).")
  }
  if (any(diag(m) != 0)) {
    stop(what, " should have a zero diagonal (no arc from a node to itself).")
  }
  rn <- rownames(m)
  cn <- colnames(m)
  if (is.null(rn)) rn <- cn
  if (is.null(cn)) cn <- rn
  if (!identical(rn, cn)) {
    stop("The row and column names of ", what, " should be the same, in the same order.")
  }
  out <- matrix(1L * (m != 0), nrow(m), ncol(m))
  if (!is.null(rn)) dimnames(out) <- list(rn, rn)
  return(out)
}

## banned or retained arcs for a graph with p nodes (names vars, possibly NULL): NULL gives no
## constraint; a named matrix is matched by name if the graph is named
.constraintInput <- function(m, p, vars, what) {
  if (is.null(m)) {
    return(matrix(0L, p, p))
  }
  if (!is.matrix(m) || any(dim(m) != p) || anyNA(m) || !all(m %in% c(0, 1))) {
    stop(what, " should be a ", p, " x ", p, " matrix of zeros and ones.")
  }
  rn <- rownames(m)
  cn <- colnames(m)
  if (!is.null(vars) && (!is.null(rn) || !is.null(cn))) {
    if (is.null(rn)) rn <- cn
    if (is.null(cn)) cn <- rn
    ok <- function(x) !anyDuplicated(x) && setequal(x, vars)
    if (!ok(rn) || !ok(cn)) {
      stop("The row and column names of ", what, " should be the names of the nodes of dag.")
    }
    m <- m[match(vars, rn), match(vars, cn), drop = FALSE]
  }
  return(unname(1L * (m != 0)))
}
