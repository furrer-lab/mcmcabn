% mcmc.Rd ---
% Author           : Gilles Kratzer
% Created on :       18.02.2019
% Last modification :
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

\name{mcmcabn}
\alias{mcmcabn}
\title{Structural MCMC sampler for DAGs.}

\usage{
mcmcabn(score.cache = NULL,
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
                 prior.choice = 2
                 }

\arguments{
  \item{score.cache}{output from \code{buildscorecache()} from the \code{abn} R package.}
  \item{score}{character giving which network score should be used to sample the DAGs landscape.}
  \item{max.parents}{a constant giving the maximum number of parents allowed.}
  \item{mcmc.scheme}{a sampling scheme. It is vector giving in that order: the number of returned DAGS, the number of thinned steps and length of the burn in phase.}
\item{seed}{a non-negative integer which sets the seed.}
\item{verbose}{extra output, see output for details.}
  \item{start.dag}{a DAG given as a matrix, see details for format, which can be used to explicity provide a starting point for the structural search. Alternativelly charachter "random" will select a random DAG as strating point.}
   \item{dag.banned}{a matrix or a formula statement defining which arcs are not permitted - banned - see details for format. Note that colnames and rownames must be set, otherwise same row/column names as \code{score.cache} will be assumed. If set as NULL an empty matrix is assumed.}
  \item{dag.retained}{a matrix or a formula statement (see details for format) defining which arcs are must be retained in any model search, see details for format. Note that colnames and rownames must be set, otherwise same row/column names as \code{score.cache} will be assumed. If set as NULL an empty matrix is assumed.}
\item{prob.rev}{probability of selecting a new edge reversal.}
\item{prob.mbr}{proability of selecting a Markov blanket resampling move.}
  \item{prior.choice}{an integer, 1 or 2, where 1 is a uniform structural prior and 2 uses a weighted prior, see details}
  }

\description{
This function is a structural Monte Carlo Markov Chain Model Choice (MC^3) that is equipped with two radical possible MCMC moves that are purposed to accelerate chain mixing.
}

\details{The procedure runs a structural Monte Carlo Markov Chain Model Choice (MC^3) to find the most probable posterior network (DAG). The default algorithm is based on three MCMC move: edge addition, edge deletion and edge reversal. This algorithm is known as the MC^3 (Monte Carlo Markov Chain Model Choice). It is know to mix slowly and getting stuck in low probability regions. Indeed, changing of Markov equivalence region often requires multiple MCMC moves. Then two radical MCMC move are implemented and can be probability wise tunned by user. The new edge reversal move (REV) from Grzegorczyk and Husmeier (2008) and the  Markov blanket resampling (MBR) from Su and Borsuk (2016). The classical reversal move depends on the global configuration of the parents and children, but then fails to propose MCMC jumps that produce valid but very different DAGs in a unique move. The MBR workaround applies the same idea but to the entire Markov blanket of a randomly chosen node.

The classical MC^3 is unbiased but ineficient in mixing, the two radical MCMC alternative move are known to massivelly accelerate mixing without introducing biases. But those move are computationally expensive. Then low frequencies are advised.

The parameter prior.choice determines the prior used within each individual node for a given choice of parent combination. In Koivisto and Sood (2004) p.554 a form of prior is used which assumes that the prior probability for parent combinations comprising of the same number of parents are all equal. Specifically, that the prior probability for parent set G with cardinality |G| is proportional to 1/[n-1 choose |G|] where there are n total nodes. Note that this favours parent combinations with either very low or very high cardinality which may not be appropriate. This prior is used when prior.choice=2. When prior.choice=1 an uninformative prior is used where parent combinations of all cardinalities are equally likely.

MCMC sampler came with asymptotic statistical guarantees. Therefore it is highly advised to run multiple long enough chains. The burn in phase length (i.e throwing away first MCMC iterations) should be adequatelly chosen.
}

\value{A list with an entry for the list of sampled DAGs, the list of scores and the acceptance probability.}

\author{Gilles Kratzer}

\references{Kratzer, G. Furrer, R.  "Is a single unique Bayesian network enough to accurately represent your data?". arXiv preprint.}

\examples{

}
