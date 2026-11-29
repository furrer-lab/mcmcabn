\name{mcmcabnHeated}
\alias{mcmcabnHeated}
\title{Coupled heated structural MCMC sampler for DAGs}

\description{
Samples DAGs from their posterior distribution given a cache of local scores from
\pkg{abn}, with several coupled chains at different temperatures (parallel tempering, Geyer
1991) and the moves MC3, REV and MBR of \code{\link{mcmcabn}}.
}

\usage{
mcmcabnHeated(
  score.cache = NULL,
  score = "mlik",
  max.parents = NULL,
  mcmc.scheme = c(1000, 15, 4000),
  seed = 42,
  verbose = FALSE,
  start.dag = NULL,
  prior.dag = NULL,
  prior.lambda = NULL,
  prob.rev = 0.05,
  prob.mbr = 0.05,
  heating = 1,
  n.chains = 4,
  prior.choice = 2)
}

\arguments{
  \item{score.cache}{score cache, the output of \link[abn:buildScoreCache]{buildScoreCache}
    from the \pkg{abn} package. The distributions (\code{data.dists}), the variable names, the
    maximum number of parents and the banned and retained arcs are taken from it. It must
    contain every parent set allowed by these, each once, and no other (as built by
    \code{buildScoreCache()}); this is checked.}
  \item{score}{the score to sample with: \code{"mlik"} (log marginal likelihood, the default),
    \code{"bic"}, \code{"aic"} or \code{"mdl"}. \pkg{abn} stores the latter on the deviance
    scale (\eqn{-2 \log L}{-2 log L} plus penalty), so the sampler targets
    \eqn{\exp(-score/2)}{exp(-score/2)}. The returned \code{scores} are on the scale of the
    cache, as in \code{abn::searchHeuristic()} and \code{abn::fitAbn()}: larger is better for
    \code{"mlik"}, smaller is better for \code{"bic"}, \code{"aic"} and \code{"mdl"}. Only
    \code{"mlik"} gives the posterior distribution of the DAGs; with the other scores the
    target \eqn{\exp(-score/2)}{exp(-score/2)} times the structural prior is a score-based
    weighting of the DAGs (for \code{"bic"} an approximation of the posterior for large
    samples), and so are the probabilities estimated from the sample with
    \code{\link{posteriorEdges}}, \code{\link{posteriorFeature}} and \code{\link{posteriorGraphs}}.}
  \item{max.parents}{maximum number of parents per node: a single number, a vector with one
    value per node or a list (as in \code{abn::buildScoreCache()}; a named vector or list is
    matched to the variable names). The default \code{NULL} takes the values of the cache.
    Smaller values restrict the sampler to parent sets of at most that size (the cache is
    reduced to the one \code{abn::buildScoreCache()} builds with this \code{max.parents});
    larger values are an error.}
  \item{mcmc.scheme}{a vector of three integers: the number of returned DAGs, the number of
    steps discarded between two returned DAGs (thinning) and the number of burn-in steps. The
    first returned DAG is the state at the end of the burn-in, so the total number of
    steps (per chain) is \code{mcmc.scheme[3] + (mcmc.scheme[1] - 1) * (mcmc.scheme[2] + 1)}. The
    default gives 1000 DAGs from 19984 steps, 4000 of them burn-in.}
  \item{seed}{a non-negative integer, the seed of the random number generator.}
  \item{verbose}{logical; if \code{TRUE}, progress messages are printed.}
  \item{start.dag}{the starting DAG: \code{"random"}, \code{"hc"} or an adjacency matrix, see
    details. The default \code{NULL} is \code{"random"}.}
  \item{prior.dag}{user-defined prior: a matrix of the prior beliefs in the arcs
    (\code{prior.dag[child, parent]}), with entries between zero and one; 0.5 is
    non-informative. If it has row and column names, they must be the variable names (in any
    order); otherwise rows and columns are taken in the order of the cache. See details.}
  \item{prior.lambda}{the strength of belief in the user-defined prior (default one).}
  \item{prob.rev}{probability of a new edge reversal (REV) move.}
  \item{prob.mbr}{probability of a Markov blanket resampling (MBR) move. With probability
    \code{1 - prob.rev - prob.mbr} an MC3 move is proposed.}
  \item{heating}{a non-negative number that sets the temperatures of the chains, see details.
    Zero gives \code{n.chains} chains that all sample the posterior.}
  \item{n.chains}{the number of chains, at least two.}
  \item{prior.choice}{structural prior: 1 (uniform), 2 (Koivisto and Sood, the default) or 3
    (user-defined, \code{prior.dag}), see details.}
}

\details{
Chain \eqn{j = 1, \dots, n.chains} targets the posterior raised to the power
\eqn{\beta_j = 1/(1 + heating\,(j - 1))}{beta_j = 1/(1 + heating (j - 1))}. The first chain
(\eqn{\beta_1 = 1}) is the cold chain, which samples the posterior; the hot chains see a
flatter posterior and move more easily between regions of high posterior probability. Every
step updates each chain with one move (the move type is drawn independently for each chain)
and then proposes to exchange the states of two randomly
chosen chains; the exchange is accepted with the Metropolis probability of the tempered
posteriors. Only the cold chain is returned in \code{dags} and \code{scores}.

The sampler runs \code{mcmc.scheme[3]} burn-in steps and returns the state at the end of the
burn-in and then a DAG every \code{mcmc.scheme[2] + 1} steps, \code{mcmc.scheme[1]} DAGs in
total. The element
\code{swap.acceptance} is the main diagnostic of the temperatures: if exchanges between
neighbouring chains are rarely accepted, \code{heating} should be decreased.
}

\section{Moves}{
The classical structural MCMC sampler, MC3 (Madigan and York, 1995), proposes the addition,
the removal or the reversal of a single arc. It is known to mix slowly: moving between Markov
equivalence classes often needs several moves through low-probability DAGs. Two moves that
change larger parts of the DAG are therefore available, with frequencies set by
\code{prob.rev} and \code{prob.mbr}. The new edge reversal (REV) of Grzegorczyk and Husmeier
(2008) reverses an arc and resamples the parent sets of both of its nodes. The Markov blanket
resampling (MBR) of Su and Borsuk (2016) resamples the parent set of a node and of its
children. All three moves leave the posterior invariant (Metropolis-Hastings acceptance
probabilities with the exact proposal probabilities of the reverse moves). REV and MBR are more
expensive than MC3; REV alone is not irreducible, and MBR alone mixes slowly on
score-equivalent problems, so low frequencies in addition to MC3 are recommended (a warning is
given if \code{prob.rev + prob.mbr = 1}). The
validation vignette (\code{vignette("mcmcabn-validation", package = "mcmcabn")}) describes the
moves and checks them against an exactly enumerated posterior.
}

\section{Start DAG}{
With \code{start.dag = "random"} a random DAG that respects \code{max.parents}, the banned and
the retained arcs is drawn (sparse DAGs are favoured). With \code{"hc"} the best of 100
greedy hill-climbing searches, each from a random DAG, is used: they maximise the log posterior
(log score plus log structural prior) with the MC3 moves of the sampler, so the result respects
\code{max.parents} and the banned and retained arcs. Note that the structural prior is part of
the objective, as in the target of the sampler, whereas the searches of \pkg{abn} (e.g.
\code{abn::searchHeuristic()}) maximise the score alone; the search budget (100 restarts, at
most 500 steps each) is fixed. For a start DAG from another search, e.g. on the score alone,
compute it with \pkg{abn} and give it as a matrix. A user-defined
start DAG is a square matrix of zeros and ones (or \code{FALSE}/\code{TRUE};
\code{start.dag[child, parent] = 1}) with a zero diagonal whose row
and column names are the variable names (in any order); it must be acyclic and its parent sets
must be in the cache.

The first element of \code{dags} is the state at the end of the burn-in, or the start DAG
itself without burn-in; it is used by the \code{posterior*()} functions and \code{summary()} like the returned
DAGs. A start DAG of high posterior probability (\code{"hc"} or a user-defined DAG) is not a
draw from the posterior, so a burn-in (\code{mcmc.scheme[3] > 0}) is advisable.
}

\section{Structural priors}{
\code{prior.choice = 1} is the uniform prior on DAGs. \code{prior.choice = 2} is the prior of
Koivisto and Sood (2004, p. 554): all parent sets with the same number of parents are equally
probable, i.e. the prior of a parent set \eqn{P} of a node is proportional to
\eqn{1/\binom{n-1}{|P|}}{1/choose(n - 1, |P|)}, where \eqn{n} is the number of nodes. This
favours parent sets with very few or very many parents. \code{prior.choice = 3} is the
user-defined prior of Werhli and Husmeier (2007) given by \code{prior.dag} and
\code{prior.lambda}. If \code{prior.dag} is given, the user prior is used (with a warning if
another \code{prior.choice} was given explicitly) and \code{prior.lambda} defaults to one;
without \code{prior.dag}, \code{prior.lambda} is ignored (with a warning).
}

\value{An object of class \code{mcmcabn}, a list with the elements
  \item{dags}{array of the sampled DAGs (adjacency matrices \code{dag[child, parent]}): the
    \code{mcmc.scheme[1]} returned DAGs, the first of which is the state at the end of the
    burn-in (the start DAG if there is no burn-in).}
  \item{scores}{scores of the sampled DAGs, see \code{score}.}
  \item{alpha}{acceptance probability of the last local move of the cold chain before each
    returned DAG (\code{NA} for the first element, which no move belongs to; also for
    \code{method} and \code{rejection}).}
  \item{method}{type of this move: \code{"MC3"}, \code{"REV"} or \code{"MBR"}.}
  \item{rejection}{whether this move was rejected (1) or accepted (0). The returned DAG can
    still differ from the previous state of the cold chain through a swap, see \code{swap}.}
  \item{iterations}{total number of steps after the burn-in.}
  \item{thinning, burnin}{the number of discarded steps between two returned DAGs and the
    number of burn-in steps.}
  \item{data.dists}{the distributions, from the cache.}
  \item{score}{the name of the score.}
  \item{heating}{the powers \eqn{\beta_j}{beta_j} of the chains.}
  \item{score.coupled}{data frame of the scores of all chains (columns \code{1}, ...,
    \code{n.chains}; rows: the returned DAGs).}
  \item{moves}{array of the numbers of proposed, accepted and unavailable moves of each type,
    over all steps of the burn-in and of the sampling phase, for each chain
    (\code{[type, c("proposed", "accepted", "unavailable"), c("burnin", "sampling"), chain]}).
    An unavailable move is one for which no valid proposal exists (MC3: no neighbour of the
    chosen type; REV: no reversible arc or no admissible new parent set; MBR: no admissible
    new parent set); the chain stays, and the move also counts as proposed, not accepted.}
  \item{swap}{logical: whether the cold chain took part in an accepted swap after this move,
    i.e. the returned DAG comes from another chain (\code{NA} for the first element).}
  \item{swap.acceptance}{matrix of the proportions of accepted exchanges for each pair of
    chains after the burn-in (\code{NA} if a pair was never proposed).}
  \item{dag.banned, dag.retained}{the banned and retained arcs of the cache, 0/1 matrices
    \code{[child, parent]} named by the variables (zero matrices if the cache has none; the
    diagonal is zero).}
  \item{max.parents}{the maximal number of parents of each node used for sampling, an integer
    vector named by the variables.}
}

\references{
Geyer, C. J. (1991). Markov chain Monte Carlo maximum likelihood. In Computing Science and
Statistics: Proceedings of the 23rd Symposium on the Interface, 156-163.

Madigan, D. and York, J. (1995). Bayesian graphical models for discrete data. International
Statistical Review, 63(2), 215-232. \doi{10.2307/1403615}.

Grzegorczyk, M. and Husmeier, D. (2008). Improving the structure MCMC sampler for Bayesian
networks by introducing a new edge reversal move. Machine Learning, 71(2-3), 265-305.
\doi{10.1007/s10994-008-5057-7}.

Su, C. and Borsuk, M. E. (2016). Improving structure MCMC for Bayesian networks through Markov
blanket resampling. Journal of Machine Learning Research, 17(118), 1-20.
\url{https://jmlr.org/papers/v17/su16a.html}.

Koivisto, M. and Sood, K. (2004). Exact Bayesian structure discovery in Bayesian networks.
Journal of Machine Learning Research, 5, 549-573.

Werhli, A. V. and Husmeier, D. (2007). Reconstructing gene regulatory networks with Bayesian
networks by combining expression data with multiple sources of prior knowledge. Statistical
Applications in Genetics and Molecular Biology, 6(1), Article 15. \doi{10.2202/1544-6115.1282}.

Kratzer, G., Lewis, F. I., Willi, B., Meli, M. L., Boretti, F. S., Hofmann-Lehmann, R.,
Torgerson, P., Furrer, R. and Hartnack, S. (2020). Bayesian network modeling applied to feline
calicivirus infection among cats in Switzerland. Frontiers in Veterinary Science, 7, 73.
\doi{10.3389/fvets.2020.00073}.
}

\author{Gilles Kratzer, Reinhard Furrer}

\seealso{\code{\link{mcmcabn}}; \code{\link{posteriorEdges}}, \code{\link{posteriorFeature}},
  \code{\link{posteriorGraphs}}, \code{\link{summary.mcmcabn}}, \code{\link{plot.mcmcabn}}.}

\examples{
## Score cache of a subsample of the asia data, at most two parents per node.
## The chains are deliberately short (computing time).

## three chains with powers 1, 0.8 and 0.67
out <- mcmcabnHeated(score.cache = abnCache.2par.asia, mcmc.scheme = c(100, 9, 100),
  seed = 5416, prob.rev = 0.03, prob.mbr = 0.03, heating = 0.25, n.chains = 3)
summary(out)
out$heating
round(out$swap.acceptance, 2)
}

\keyword{models}
