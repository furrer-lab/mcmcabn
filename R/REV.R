REV<-function(n.var, dag.tmp, max.parents, sc,score.cache, score, prior, verbose){

#stor number of edges

n.edges <- sum(dag.tmp)

#randomly select one

selected.edge <- which(x = dag.tmp==1,arr.ind = TRUE)[sample(x = 1:n.edges,1),]

#store current parent set

parent.set <- dag.tmp[selected.edge[1],]

#remove parent set
dag.M.dot <- dag.tmp
dag.M.dot[selected.edge[1],] <- 0

ancestors()






















  ##old code
  ##sum of logs

  sumlogs<-function(x){
    xprime<-sort(x,decreasing = TRUE)
    n<-length(xprime)
    out1<-0
    if(n>1){

    for(i in 2:n){
      out1<-out1+exp(1)**(xprime[i]-xprime[1])
    }}
      out<-xprime[1]+log(1+out1)

      return(out)
  }

  alpha <- 0
  indices <- NULL

  for(a in 1:n.var){
    for(b in 1:n.var){
      if(dag.tmp[a,b]==1 & sum(dag.tmp[b,])<=(max.parents-1)){
        tmp <- dag.tmp
        #print(tmp)
        tmp[a,b] <- 0
        tmp[b,a] <- 1
        if(!identical(topoSortMAT(amat = tmp,index = FALSE),character(0))){
          #neighbours.list[[length(neighbours.list)+1]] <- tmp
          indices[[length(indices)+1]] <- c(a,b)
        }
      }
    }
  }
  if(length(indices)!=0){

    ##step1:
    n.G <- length(indices)

    mcmc.move <- sample(x = 1:n.G,size = 1,replace = FALSE)

    dag.gprime <- dag.tmp

    #reverse computing

    ##Q1:

    sc.tmp <- sc[score.cache$children==indices[[mcmc.move]][1],]
    sc.tmp <- sc.tmp[sc.tmp[,indices[[mcmc.move]][2]]==1,]


    #Q1.tmp <- sc.tmp[which(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag.gprime[indices[[mcmc.move]][1],])))),ncol(sc.tmp)]

    #Q.G1 <- Q1.tmp/sum(sc.tmp[,ncol(sc.tmp)])
    Q.G1 <- sumlogs(sc.tmp[,ncol(sc.tmp)])

    ##Q2:

    sc.tmp <- sc[score.cache$children==indices[[mcmc.move]][2],]


    #Q2.tmp <- sc.tmp[which(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag.gprime[indices[[mcmc.move]][2],])))),ncol(sc.tmp)]

    Q.G2 <- sumlogs(sc.tmp[,ncol(sc.tmp)])

    ##Orphaning
    N.G <- sum(dag.tmp)
    dag.gprime[indices[[mcmc.move]][1],] <- dag.gprime[indices[[mcmc.move]][2],] <- rep(0,n.var)

    ##step2:

    sc.tmp <- sc[score.cache$children==indices[[mcmc.move]][2],]

    sc.tmp <- sc.tmp[sc.tmp[,indices[[mcmc.move]][1]]==1,]


    d.tmp <- dag.gprime
    d.list.tmp <- NULL
    s.list.tmp <-NULL

    ##test all b -> a

    for(i in 1:dim(sc.tmp)[1]){
      d.tmp[indices[[mcmc.move]][2],] <- sc.tmp[i,-ncol(sc.tmp)]

      if(!identical(topoSortMAT(amat = d.tmp,index = FALSE),character(0))){
        d.list.tmp[[length(d.list.tmp)+1]] <- d.tmp
        s.list.tmp[[length(s.list.tmp)+1]] <- sc.tmp[i,ncol(sc.tmp)]
      }}



    step2 <- sample(x = 1:length(d.list.tmp),size = 1,replace = FALSE,prob = 1/abs(s.list.tmp))


    ##end step2:
    dag.gprime[indices[[mcmc.move]][2],] <- sc.tmp[step2,-ncol(sc.tmp)]
    Q.Gprime1 <- sumlogs(sc.tmp[,ncol(sc.tmp)])

    ##step3
    sc.tmp <- sc[score.cache$children==indices[[mcmc.move]][1],]

    d.tmp <- dag.gprime
    d.list.tmp <- NULL
    s.list.tmp <- NULL

    ##test all b -> a
    for(i in 1:dim(sc.tmp)[1]){
      d.tmp[indices[[mcmc.move]][1],] <- sc.tmp[i,-ncol(sc.tmp)]

      if(!identical(topoSortMAT(amat = d.tmp,index = FALSE),character(0))){
        d.list.tmp[[length(d.list.tmp)+1]] <- d.tmp
        s.list.tmp[[length(s.list.tmp)+1]] <- sc.tmp[i,ncol(sc.tmp)]
      }}

    if(!is.null(s.list.tmp)){
      step3 <- sample(x = 1:length(d.list.tmp),size = 1,replace = FALSE,prob = 1/abs(s.list.tmp))

      ##endstep3
      dag.gprime[indices[[mcmc.move]][1],] <- sc.tmp[step3,-ncol(sc.tmp)]
      Q.Gprime2 <- sumlogs(sc.tmp[,ncol(sc.tmp)])

      N.Gprime <- sum(dag.gprime)

      ##output:
      score.G <- score.Gprime <- 0
      prior.G <- prior.Gprime <- 1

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


      score <- score.G
      #print(min(exp(log(prior.G) + log(N.G) + Q.G2 + Q.G1 - (log(prior.Gprime) + log(N.Gprime) + Q.Gprime2 + Q.Gprime1)),1))
      #alpha<-1
      alpha <- min(exp((log(prior.G) + log(N.G)  + Q.G2 + Q.G1) - (log(prior.Gprime) + log(N.Gprime) + Q.Gprime2 + Q.Gprime1)),1)
    }}#if tests!


      if(rbinom(n = 1,size = 1,prob = alpha)==1){
        dag.tmp <- dag.gprime
        if(verbose)cat("REV move\n");
        score <- score.Gprime
      }

  return(list(dag.tmp=dag.tmp, score=score, alpha=alpha))
}
