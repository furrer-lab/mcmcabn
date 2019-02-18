################################################################################
## heuristic.search.R ---
## Author          : Gilles Kratzer
## Document created: 22/10/2018
## -
################################################################################

##-------------------------------------------------------------------------
## MCMC procedure
##
##-------------------------------------------------------------------------

mcmc <- function(score.cache = NULL,
                 score = "mlik",
                 data.dists = NULL,
                 max.parents = 1,
                 mcmc.scheme = c(100,1000,1000), #returned, #thinned, #burned
                 seed = 42,
                 verbose = FALSE,
                 start.dag = NULL,
                 dag.retained = NULL,
                 dag.banned = NULL,
                 prob.rev = 0.05,
                 prob.mbr = 0.05,
                 prior = 2){

  ####################################################
  ##Tests
  ####################################################

  if(is.null(score.cache))stop("A cache of score should be provided. YOu can produce it using the R package abn.")
  if(is.character(score)) score <- tolower(score)
  score <- c("bic", "aic", "mdl", "mlik")[pmatch(score,c("bic", "aic", "mdl", "mlik"))]
  if(score %!in% c("bic", "aic", "mdl", "mlik"))stop("A method should be provided and be one of: bic, aic, mdl or mlik.")
  if(max(rowSums(score.cache$node.defn))<max.parents)stop("Check max.parents. It should be the same as the one used in abn::buildscorecache() R function")
  if(length(mcmc.scheme)!=3)stop("An MCMC scheme have to be provided. It should be such that c(returned,thinned,burned).")

  ##end of tests

  n.var <- length(data.dists)

  prob.mc3 <- 1-(prob.rev+prob.mbr)

  ##output
  out.dags <- array(data = NA,dim = c(n.var,n.var,mcmc.scheme[1]+1))
  out.scores <- rep(NA,length = mcmc.scheme[1]+1)
  out.alpha <- rep(NA,length = mcmc.scheme[1]+1)

  ##seeding
  set.seed(seed = seed)

  ##Initializing matrix
  dag.tmp <- matrix(data = 0,nrow = n.var,ncol = n.var)

  ##start zero matrix
  # if(!is.null(start.dag)){
  #   colnames(dag.tmp) <- rownames(dag.tmp)<-name.dag<-sample(1:n.var)
  # }

  ##start random matrix
  if(is.null(start.dag)){start.dag <- "random"}
  if(start.dag=="random"){
    vec.tmp <- c(rep(1,max.parents),rep(0,2*n.var-max.parents))
    for(lines in 1:(n.var-1)){
      dag.tmp[1+lines,1:lines] <- sample(vec.tmp)[1:lines]
    }
    colnames(dag.tmp) <- rownames(dag.tmp)<-name.dag<-sample(1:n.var)
    dag.tmp<-dag.tmp[order(name.dag),order(name.dag)]
  }
  if(is.matrix(start.dag)){dag.tmp <- start.dag;colnames(dag.tmp) <- rownames(dag.tmp)<-1:n.var}

  ##scores
  if(score %in% c("bic", "aic", "mdl")){
  tmp<-score.cache$node.defn[,as.numeric(colnames(dag.tmp))]
  colnames(tmp)<-as.numeric(colnames(dag.tmp))
    sc <- cbind(tmp,-score.cache[[score]])

  }
  if(score=="mlik"){

    tmp<-score.cache$node.defn[,as.numeric(colnames(dag.tmp))]
    colnames(tmp)<-as.numeric(colnames(dag.tmp))
    sc <- cbind(tmp,score.cache[[score]])
  }

  ##scoring init
  score.init <- 0
  for(a in 1:n.var){
    sc.tmp <- sc[score.cache$children==as.numeric(colnames(dag.tmp)[a]),]
    score.init <- sum(min(sc.tmp[which(apply(sc.tmp, 1, function(x) identical(unname(x[1:n.var]), unname(dag.tmp[a,])))),n.var+1]),score.init)

  }


  ##out
  out.dags[,,1] <- dag.tmp

  out.scores[1] <- score <- score.init

  out.alpha[1] <- alpha <- 0

  ##start mcmc search
  if(verbose) cat("Start MCMC burn in \n");

  j <- 1

  while(j<=mcmc.scheme[3]){

    ##method choice:

    method.choice <- sample(x = c("mc3","REV","MBR"),size = 1,prob = c(prob.mc3,prob.rev,prob.mbr))

switch (method.choice, "mc3" = {
        out <- mc3(n.var,(dag.tmp),max.parents,sc,score.cache,score,prior,verbose)
        dag.tmp <- out$dag.tmp
        score <- out$score
        },
        "REV" = {
          if(verbose){print("REV move")}
          out <- REV(n.var,(dag.tmp),max.parents,sc,score.cache,score,verbose)
          dag.tmp <- out$dag.tmp
          score <- out$score
        },
        "MBR" = {
          if(verbose){print("MBR move")}
          out <- MBR(n.var,(dag.tmp),max.parents,sc,score.cache,score,verbose)
          dag.tmp <- out$dag.tmp
          score <- out$score
        })

      j<-j+1
    }#EOF

  out.scores[1] <- score

  ###EOF: Burnin phase!

  if(verbose) cat("Start MCMC search \n");
   for(mcmc.search in 1:mcmc.scheme[1]){
     if (verbose) cat("processing search ...", mcmc.search,"\n");

     ##start blind search
     j <- 0
    while(j<=mcmc.scheme[2]){

      method.choice <- sample(x = c("mc3","REV","MBR"),size = 1,prob = c(prob.mc3,prob.rev,prob.mbr))

      switch (method.choice, "mc3" = {
        out <- mc3(n.var,(dag.tmp),max.parents,sc,score.cache,score,prior,verbose)
        dag.tmp <- out$dag.tmp
        score <- out$score
        alpha <- out$alpha
      },
      "REV" = {
        if(verbose){print("REV move")}
        out <- REV(n.var,(dag.tmp),max.parents,sc,score.cache,score,verbose)
        dag.tmp <- out$dag.tmp
        score <- out$score
        alpha <- out$alpha
      },
      "MBR" = {
        if(verbose){print("MBR move")}
        out <- MBR(n.var,(dag.tmp),max.parents,sc,score.cache,score,verbose)
        dag.tmp <- out$dag.tmp
        score <- out$score
        alpha <- out$alpha
      })

      j<-j+1
     }#EOF mcmc search

     out.dags[,,mcmc.search+1] <- dag.tmp

     out.scores[mcmc.search+1] <- score

     out.alpha[mcmc.search+1] <- alpha

   }#EOF mcmc search

return(list(dags = out.dags,
            scores = out.scores,
            alpha = out.alpha))
}#eof
