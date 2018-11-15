mc3<-function(n.var, dag.tmp, max.parents, sc,score.cache, score, prior, verbose){

  ##construction of neighbours list
  neighbours.list <- NULL

  ##Removal of an arc
  for(a in 1:n.var){
    for(b in 1:n.var){
      if(dag.tmp[a,b]==1){
        tmp <- dag.tmp
        tmp[a,b] <- 0
        neighbours.list[[length(neighbours.list)+1]] <- tmp
      }
    }
  }

  ##Addition of an arc
  for(a in 1:n.var){
    for(b in 1:n.var){
      if((dag.tmp[a,b]==0 & dag.tmp[b,a]==0) & sum(dag.tmp[a,])<=(max.parents-1)){
        tmp <- dag.tmp
        tmp[a,b] <- 1
        if(!identical(topoSortMAT(amat = tmp,index = FALSE),character(0))){
          neighbours.list[[length(neighbours.list)+1]] <- tmp
        }
      }
    }
  }

  ##Reversal of an arc
  for(a in 1:n.var){
    for(b in 1:n.var){
      if(dag.tmp[a,b]==1 & sum(dag.tmp[b,])<=(max.parents-1)){
        tmp <- dag.tmp
        tmp[a,b] <- 0
        tmp[b,a] <- 1
        if(!identical(topoSortMAT(amat = tmp,index = FALSE),character(0))){
          neighbours.list[[length(neighbours.list)+1]] <- tmp
        }
      }
    }
  }

  ##choose of an mcmc move
  n.G <- length(neighbours.list)
  mcmc.move <- sample(x = 1:n.G,size = 1,replace = FALSE)
  dag.gprime <- neighbours.list[[mcmc.move]]

  ##construction of neighbours list of GPRIME
  neighbours.list.gprime <- NULL

  ##Removal of an arc
  for(a in 1:n.var){
    for(b in 1:n.var){
      if(dag.gprime[a,b]==1){
        tmp <- dag.gprime
        tmp[a,b] <- 0
        neighbours.list.gprime[[length(neighbours.list.gprime)+1]] <- tmp
      }
    }
  }

  ##Addition of an arc
  for(a in 1:n.var){
    for(b in 1:n.var){
      if((dag.tmp[a,b]==0 & dag.tmp[b,a]==0) & sum(dag.tmp[a,])<=(max.parents-1)){
        tmp <- dag.gprime
        tmp[a,b] <- 1
        if(!identical(topoSortMAT(amat = tmp,index = FALSE),character(0))){
          neighbours.list.gprime[[length(neighbours.list.gprime)+1]] <- tmp
        }
      }
    }
  }

  ##Reveral of an arc
  for(a in 1:n.var){
    for(b in 1:n.var){
      if(dag.tmp[a,b]==1 & sum(dag.tmp[b,])<=(max.parents-1)){
        tmp <- dag.gprime
        tmp[a,b] <- 0
        tmp[b,a] <- 1
        if(!identical(topoSortMAT(amat = tmp,index = FALSE),character(0))){
          neighbours.list.gprime[[length(neighbours.list.gprime)+1]] <- tmp
        }
      }
    }
  }

  n.Gprime <- length(neighbours.list.gprime)

  ##prior computation
  prior.G <- prior.Gprime <- 1
  score.G <- score.Gprime <- 0
  for(a in 1:n.var){

    #Koivisto priors
    if(prior==2){
      prior.G <- prod(1/choose(n = (n.var-1),k = sum(dag.tmp[a,])),prior.G)
      prior.Gprime <- prod(1/choose(n = (n.var-1),k = sum(dag.gprime[a,])),prior.Gprime)
    }

    sc.tmp <- sc[score.cache$children==a,]
    score.G <- sum(min(sc.tmp[(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag.tmp[a,])))),n.var+1]),score.G)
    score.Gprime <- sum(min(sc.tmp[(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag.gprime[a,])))),n.var+1]),score.Gprime)
  }

  alpha <- min(exp((score.Gprime + log(prior.Gprime) + log(n.Gprime)) - ((score.G + log(prior.G)) + log(n.G))),1)

  score <- score.G

  if(rbinom(n = 1,size = 1,prob = alpha)==1){
    dag.tmp <- dag.gprime
    score <- score.Gprime
    cat("Regular move")
  }

  return(list(dag.tmp=dag.tmp, score=score, alpha=alpha))

}
