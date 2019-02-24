

# mcmcabn: An R Package for sampling DAGs using structural MCMC

(PUBLIC) !!! UNSTABLE VERSION !!!

mcmcabn is a one man show (me!) and made of more than 10000 lines of code which are not bug free! So use it with caution and awareness.

## Installation

install.packages("https://git.math.uzh.ch/gkratz/mcmcabn/raw/master/mcmcabn_0.1.tar.gz", repo=NULL, type="source")

## Description

Flexible implementation of a structural MCMC sampler for Directed Acyclic Graphs (DAGs). It supports the new edge reversal move from Grzegorczyk and Husmeier (2008) and the Markov blanket resampling from Su and Borsuk (2016). It supports three priors: the one from Koivisto and Sood (2004), an uninformative prior and a user defined prior. The three main problems that can be addressed by this R package is selecting the most probable structure based on a cache of pre-computed scores, controlling for overfitting and sampling the landscape of high scoring structures which can be used as an alternative to parametric bootstrapping and allow the end user to make model averaging with DAGs.

## Future implementations (ordered by urgency)
