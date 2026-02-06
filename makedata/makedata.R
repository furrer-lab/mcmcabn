# script to make data:

# asia
data(asia, package='bnlearn') # for the dataset

# Renaming columns of the dataset
colnames(asia) <- c("Asia",
                    "Smoking",
                    "Tuberculosis",
                    "LungCancer",
                    "Bronchitis",
                    "Either",
                    "XRay",
                    "Dyspnea")

# Defining the distribution list
dist.asia <- list(Asia = "binomial",
                  Smoking = "binomial",
                  Tuberculosis = "binomial",
                  LungCancer = "binomial",
                  Bronchitis = "binomial",
                  Either = "binomial",
                  XRay = "binomial",
                  Dyspnea = "binomial")

save("asia","dist.asia",file="data/asia.rda",compress='xz')

#
set.seed(3)
require(abn)
abnCache.4par.asia <- buildScoreCache(data.df = asia,
                                    data.dists = dist.asia,
                                    max.parents = 4)

mcmc.4par.asia <- mcmcabn(score.cache = abnCache.4par.asia,
                  score = "mlik",
                  data.dists = dist.asia,
                  max.parents = 4,
                  mcmc.scheme = c(1000, 99, 1000),
                  seed = 42,
                  verbose = FALSE,
                  start.dag = "random",
                  prob.rev = 0.03,
                  prob.mbr = 0.03,
                  prior.choice = 2)


set.seed(3)
abnCache.2par.asia <- buildScoreCache(data.df = asia,
                                    data.dists = dist.asia,
                                    max.parents = 2)

mcmc.2par.asia <- mcmcabn(score.cache = abnCache.2par.asia,
                         score = "mlik",
                         data.dists = dist.asia,
                         max.parents = 2,
                         mcmc.scheme = c(1000,99,1000),
                         seed = 42,
                         verbose = FALSE,
                         start.dag = "random",
                         prob.rev = 0.03,
                         prob.mbr = 0.03,
                         prior.choice = 2)

save("abnCache.4par.asia","abnCache.2par.asia",
     "mcmc.4par.asia", "mcmc.2par.asia", file="data/mcmc_asia.rda",compress='xz')

# for testing only:

plot(density(mcmc.4par.asia$scores))
lines(density(mcmc.2par.asia$scores), col = 2)




plot(mcmc.4par.asia$scores, type='l', col='gray')
#
{
  mcmc.4par.asia$dags[,,1] -> tt
  dimnames(tt) <- list(colnames(asia),colnames(asia))
tt
plotAbn(tt, dist.asia)
rowSums(tt)  # number of parents
colSums(tt)  # number of desendants
  }

plot(mcmc.4par.asia$scores, type='l', col='gray')
maxpar <- apply(mcmc.4par.asia$dags, 3, function(x) max(rowSums(x)))
rug((1:1001)[maxpar==4], side = 3, col = 2)
