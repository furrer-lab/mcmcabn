\name{mcmc_run_asia.rda}
     \docType{data}
     \alias{mcmc_run_asia.rda}
     \alias{mcmc_run_asia}
\alias{mcmc_run_asia.mcmcabn}

     \title{MCMC search from the synthetic asia dataset for use with mcmcabn library examples}
     \description{10^5 MCMC runs with 1000 burn in run from the asia synthetic datasets from Lauritzen and Spiegelhalter (1988) provided by Scutari (2010).
     }
     \usage{ex0.dag.data}
\format{A data frame, binary variables are factors. The relevant formulas are given below (note these do not give parameter estimates just the form of the relationships, e.g. logit()=1 means a logit link function and comprises of only an intercept term).
     \describe{
     The data contains an object of class mcmcabn and a cache of score compute with abn R package.
     \item{bsc.compute}{cache of score with a maximum of two parents per node.}
     \item{dist}{a named list giving the distribution for each node in the network}
     \item{mcmc.out}{an object of class mcmcabn.}
     }}

\examples{
\dontrun{
## This data set was generated using the following code:
library(bnlearn) #for the dataset
library(abn) #for the cache of score function

#renaming columns of the dataset
colnames(asia) <- c("Asia","Smoking", "Tuberculosis", "LungCancer", "Bronchitis", "Either", "XRay", "Dyspnea")

#lets define the distribution list
dist <- list(Asia = "binomial",
            Smoking = "binomial",
            Tuberculosis = "binomial",
            LungCancer = "binomial",
            Bronchitis = "binomial",
            Either = "binomial",
            XRay = "binomial",
            Dyspnea = "binomial")

bsc.compute <- buildscorecache(data.df = asia,
                                 data.dists = dist,
                                 max.parents = 2)

mcmc.out <- mcmcabn(score.cache = bsc.compute,
                  score = "mlik",
                  data.dists = dist,
                  max.parents = 2,
                  mcmc.scheme = c(10000,9,1000),
                  seed = 6,
                  verbose = FALSE,
                  start.dag = "random",
                  prob.rev = 0.005,
                  prob.mbr = 0.005,
                  prior.choice = 1)
}
}

\keyword{datasets}
