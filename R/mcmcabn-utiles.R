############################################################################### mcmcabn-utiles.R --- Author : Gilles Kratzer Document created : 13/02/2018 Last modification :

##-------------------------------------------------------------------------
## Internal function to test input of mcmcabn()
##-------------------------------------------------------------------------

.tests.mcmcabn <- function(score.cache, data.dists, max.parents, mcmc.scheme, seed, verbose, start.dag, prior.dag, prior.lambda,
    prob.rev, prob.mbr, prior.choice,heating) {
    # start tests
    if (is.null(score.cache))
        stop("A cache of score should be provided. You can produce it using the R package abn.")

    if (max(rowSums(score.cache$node.defn)) > (max.parents+1))
        stop("Check max.parents. It should be the same as the one used in abn::buildScoreCache() R function")

    if (length(mcmc.scheme) != 3)
        stop("An MCMC scheme have to be provided. It should be such that c(returned,thinned,burned) made of non negative integers.")

    if (!is.numeric(mcmc.scheme[1]) | !is.numeric(mcmc.scheme[2]) | !is.numeric(mcmc.scheme[3]) | mcmc.scheme[1] < 0 |
        mcmc.scheme[2] < 0 | mcmc.scheme[3] < 0) {
        stop("An MCMC scheme have to be provided. It should be such that c(returned,thinned,burned) made of non negative integers.")
    }

    if (max.parents < 1 || max.parents > length(data.dists))
        stop("max.parents makes no sense.")

    if (!is.numeric(prob.rev) || length(prob.rev) != 1 || prob.rev > 1 || prob.rev < 0)
        stop("prob.rev should be a probability.")

    if (!is.numeric(prob.mbr) || length(prob.mbr) != 1 || prob.mbr > 1 || prob.mbr < 0)
        stop("prob.mbr should be a probability.")

    if (prob.rev + prob.mbr > 1)
        stop("prob.rev + prob.mbr should not exceed one (the remainder is the MC3 probability).")

    if (is.matrix(start.dag) && (dim(start.dag)[1] != length(data.dists)))
        stop("start.dag should be a squared matrix with dimension equal to the number of variables.")

    if (is.matrix(start.dag) && is.null(topoSortMAT((start.dag)))) {
        stop("start.dag should be a named DAG.")
    }

    if (is.matrix(start.dag) && max(rowSums(start.dag))>max.parents) {
      stop("start.dag should not have more parent than max.parent argument.")
    }

    if (length(data.dists) != max(score.cache$children))
        stop("data.dists should be a named list of all variables used to build the cache of precomputed score.")

    if (length(data.dists) == 0 || is.null(names(data.dists))) {
        stop("data.dists should be a named list of all variables used to build the cache of precomputed score.")
    }

    if (prior.choice %!in% 1:3) {
        stop("prior.choice should be either 1,2 or 3.")
    }

    if (is.matrix(prior.dag) && dim(prior.dag)[1] != length(data.dists))
        stop("prior.dag should be a squared matrix with dimension equal to the number of variables.")


  if(!is.numeric(heating) || length(heating) != 1 || heating <= 0)
    stop("heating parameter shoud be between a positive real number. One is neutral. Smaller than one is heating up. Larger than one indicates the number of steps when a linearly decreased heating scheme should be performed.")
}

##-------------------------------------------------------------------------
## Internal function that call multiple times strsplit() and remove space
##-------------------------------------------------------------------------

strsplits <- function(x, splits, ...) {
    for (split in splits) {
        x <- unlist(strsplit(x, split, ...))
    }
    x <- gsub(" ", "", x, fixed = TRUE)  #remove space
    return(x[!x == ""])  # Remove empty values
}

##-------------------------------------------------------------------------
## Internal function that produce a square matrix length(name) with {0,1} depending on f. f have to start with ~
## terms are entries of name terms are separated by + term1 | term2 indicates col(term1) row(term2) puts a 1 term1 |
## term2:term3: ... : is used as a sep . = all terms in name
##-------------------------------------------------------------------------

formula.mcmcabn <- function(f, name) {

    name_orignial <- name

    f <- as.character(f)

    ## tests for consistence ----------------------------------------------------------------------

    ## transformation name + or | or : or . or name to name_name
    if (sum((c("+", "|", ":", ".") %in% unlist(strsplit(name, split = c(""))))) != 0) {
        for (i in 1:length(name)) {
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

    ## replace '.' by all names
    f.p.completed <- gsub(".", name.c, f.p, fixed = TRUE)

    ## atomization of left term


    ## contruction of the output matrix
    for (i in 1:length(f.p)) {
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
            for (j in 1:length(tmp.p.p.1[[1]])) {
                for (k in 1:length(tmp.p.p.2[[1]])) {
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


##-------------------------------------------------------------------------
## Ancestor function
##-------------------------------------------------------------------------

##-------------------------------------------------------------------------
## descendent function
##-------------------------------------------------------------------------

descendents <- function(nodes, dag) {
    if (!identical(topoSortMAT(amat = dag, index = FALSE), character(0))) {
        if (!is.integer0(which(x = dag[, nodes] == 1, arr.ind = TRUE)) && sum(diag(dag)) == 0) {
            if (length(nodes) == 1) {
                tmp <- unname(which(x = dag[, nodes] == 1, arr.ind = TRUE))
            } else {
                tmp <- t(unname(which(x = dag[, nodes] == 1, arr.ind = TRUE)))[1, ]
            }
            return(unique(unname(c(tmp, descendents(nodes = (tmp), dag = dag)))))
        } else {
            return(NULL)
        }
    }
    return("Not a DAG")
}

##-------------------------------------------------------------------------
## range function
##-------------------------------------------------------------------------

range01 <- function(x) {
  if (length(x) == 1) return(1)
  rg <- max(x) - min(x)
  ## all values tied: uniform weights (otherwise 0/0 = NaN or all-zero weights break sample())
  if (!is.finite(rg) || rg == 0) return(rep(1, length(x)))
  return((x - min(x))/rg)
}

##-------------------------------------------------------------------------
## not in function
##-------------------------------------------------------------------------

"%!in%" <- function(x, y) !(x %in% y)

##-------------------------------------------------------------------------
## is.integer0
##-------------------------------------------------------------------------

is.integer0 <- function(x) {
    is.integer(x) && length(x) == 0L
}

##-------------------------------------------------------------------------
## scoring DAGs
##-------------------------------------------------------------------------

score.dag <- function(dag,bsc.score,sc){
  n.var <- dim(dag)[1]
  score <- 0
  for (a in 1:n.var) {
    sc.tmp <- sc[bsc.score$children == a, ,drop=FALSE]
    score <- sum(min(sc.tmp[(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag[a,])))), n.var + 1]), score)
  }
  return(score)
}

##-------------------------------------------------------------------------
## Raising negative numbers to a fractional exponent
##-------------------------------------------------------------------------

exponent <- function(a, pow) (abs(a)^pow)*sign(a)

##-------------------------------------------------------------------------
## log structural prior of a DAG (up to a constant)
##   prior.choice 1: uniform
##   prior.choice 2: Koivisto & Sood (2004), prod_i 1 / choose(n.var - 1, |pa_i|)
##   prior.choice 3: user prior, exp(-prior.lambda * sum |G - prior.dag|)
##-------------------------------------------------------------------------

log.prior.dag <- function(dag, prior.choice, prior.lambda = NULL, prior.dag = NULL) {
    switch(as.character(prior.choice),
           "1" = 0,
           "2" = -sum(lchoose(nrow(dag) - 1, rowSums(dag))),
           "3" = -prior.lambda * sum(abs(dag - prior.dag)))
}

##-------------------------------------------------------------------------
## Helpers for the parent-set resampling moves (REV, MBR)
##-------------------------------------------------------------------------

## all descendants of node v (adjacency convention dag[child, parent] == 1)
dag.descendants <- function(dag, v) {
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
local.candidates <- function(v, sc, score.cache, n.var, include = NULL, exclude = NULL) {
    rows <- sc[score.cache$children == v, , drop = FALSE]
    pa <- rows[, 1:n.var, drop = FALSE]
    keep <- rep(TRUE, nrow(pa))
    if (length(include) > 0) keep <- keep & rowSums(pa[, include, drop = FALSE] == 1) == length(include)
    if (length(exclude) > 0) keep <- keep & rowSums(pa[, exclude, drop = FALSE] == 0) == length(exclude)
    return(list(parents = unname(pa[keep, , drop = FALSE]), score = unname(rows[keep, n.var + 1])))
}

## log weights (tempered local score + local log prior) of candidate parent sets of node v
local.log.weights <- function(cand, v, heating, prior.choice, prior.lambda = NULL, prior.dag = NULL) {
    pa <- cand$parents
    lp <- switch(as.character(prior.choice),
                 "1" = 0,
                 "2" = -lchoose(ncol(pa) - 1, rowSums(pa)),
                 "3" = -prior.lambda * rowSums(abs(sweep(pa, 2, prior.dag[v, ]))))
    return(heating * (cand$score + lp))
}

## arcs that may be reversed: rows (child, parent) of arcs that are not retained and
## whose reversal is not banned
rev.arcs <- function(dag, retain, ban) {
    which(dag == 1 & retain != 1 & t(ban) != 1, arr.ind = TRUE)
}

log.sum.exp <- function(x) {
    m <- max(x)
    m + log(sum(exp(x - m)))
}

## index of the row of 'mat' equal to 'vec' (NA if none)
row.match <- function(mat, vec) {
    k <- which(rowSums(mat != matrix(vec, nrow(mat), ncol(mat), byrow = TRUE)) == 0)
    if (length(k) == 0) NA_integer_ else k[1]
}
