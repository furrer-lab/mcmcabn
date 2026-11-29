\name{mcmcabn}
\alias{mcmcabn}
\title{Structural MCMC sampler for DAGs}

\description{
Samples DAGs from their posterior distribution given a cache of local scores from
\pkg{abn}, with the MC3 move and the two large moves REV (new edge reversal) and MBR (Markov
blanket resampling).
}

\usage{
mcmcabn(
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
    steps is \code{mcmc.scheme[3] + (mcmc.scheme[1] - 1) * (mcmc.scheme[2] + 1)}. The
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
  \item{heating}{a positive number. One (the default) samples the posterior. A value between
    zero and one flattens it, see details. A value larger than one is the number of steps over
    which the temperature decreases linearly to one.}
  \item{prior.choice}{structural prior: 1 (uniform), 2 (Koivisto and Sood, the default) or 3
    (user-defined, \code{prior.dag}), see details.}
}

\details{
The sampler runs \code{mcmc.scheme[3]} burn-in steps and returns the state at the end of the
burn-in and then a DAG every \code{mcmc.scheme[2] + 1} steps, \code{mcmc.scheme[1]} DAGs in
total. Markov chain
Monte Carlo has asymptotic guarantees only: the burn-in and the number of steps should be
chosen generously, and several chains (e.g. with different seeds and start DAGs) compared.

The parameter \code{heating} can help to reach the high-posterior region. With a value
between zero and one the log posterior is multiplied by it (the target is the posterior raised to
this power), so moves to worse DAGs are accepted more often: the sample is then no longer from
the posterior. With a value larger than one the temperature decreases linearly: at step
\eqn{t} the power is \eqn{1/\max(1, heating - t + 1)}{1/max(1, heating - t + 1)}, so from
step \code{heating} on the posterior is sampled. Steps are counted over the burn-in and then over
all steps of the sampling phase, the discarded ones included (\code{mcmc.scheme[2] + 1} per returned
DAG). The power at the step before each returned DAG is returned in \code{heating}. The
tempered steps should be part of the burn-in: a warning is given if returned DAGs are sampled
before the power has reached one.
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
  \item{alpha}{acceptance probability of the last move before each returned DAG (\code{NA}
    for the first element, which no move belongs to; also for \code{method} and
    \code{rejection}).}
  \item{method}{type of the last move before each returned DAG: \code{"MC3"}, \code{"REV"}
    or \code{"MBR"}.}
  \item{rejection}{whether this move was rejected (1) or accepted (0).}
  \item{iterations}{total number of steps after the burn-in.}
  \item{thinning, burnin}{the number of discarded steps between two returned DAGs and the
    number of burn-in steps.}
  \item{data.dists}{the distributions, from the cache.}
  \item{score}{the name of the score.}
  \item{heating}{the power applied to the posterior at the step before each returned DAG.}
  \item{moves}{array of the numbers of proposed, accepted and unavailable moves of each type,
    over all steps of the burn-in and of the sampling phase
    (\code{[type, c("proposed", "accepted", "unavailable"), c("burnin", "sampling")]}).
    An unavailable move is one for which no valid proposal exists (MC3: no neighbour of the
    chosen type; REV: no reversible arc or no admissible new parent set; MBR: no admissible
    new parent set); the chain stays, and the move also counts as proposed, not accepted.}
  \item{dag.banned, dag.retained}{the banned and retained arcs of the cache, 0/1 matrices
    \code{[child, parent]} named by the variables (zero matrices if the cache has none; the
    diagonal is zero).}
  \item{max.parents}{the maximal number of parents of each node used for sampling, an integer
    vector named by the variables.}
}

\references{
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

\seealso{\code{\link{mcmcabnHeated}} for coupled heated chains; \code{\link{posteriorEdges}},
  \code{\link{posteriorFeature}}, \code{\link{posteriorGraphs}}, \code{\link{summary.mcmcabn}},
  \code{\link{plot.mcmcabn}}.}

\examples{
## Score cache of a subsample of the asia data, at most two parents per node.
## The chains are deliberately short (computing time).

## 0.03 REV, 0.03 MBR and 0.94 MC3 moves, random start DAG, Koivisto prior
out <- mcmcabn(score.cache = abnCache.2par.asia, mcmc.scheme = c(100, 9, 100),
  seed = 321, start.dag = "random", prob.rev = 0.03, prob.mbr = 0.03, prior.choice = 2)
summary(out)

## MC3 moves only, uniform prior, user-defined start DAG
start <- matrix(0, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
start["Tuberculosis", "Asia"] <- start["LungCancer", "Smoking"] <- 1
out <- mcmcabn(score.cache = abnCache.2par.asia, mcmc.scheme = c(100, 9, 100),
  start.dag = start, prob.rev = 0, prob.mbr = 0, prior.choice = 1)
posteriorFeature(out, ~ LungCancer|Smoking)

## User-defined prior: the arc Smoking -> LungCancer is believed to exist
prior <- matrix(0.5, 8, 8, dimnames = list(names(dist.asia), names(dist.asia)))
prior["LungCancer", "Smoking"] <- 1
out <- mcmcabn(score.cache = abnCache.2par.asia, mcmc.scheme = c(100, 9, 100),
  prior.choice = 3, prior.dag = prior)
posteriorFeature(out, ~ LungCancer|Smoking)

## At most one parent per node: restricts the cache
out <- mcmcabn(score.cache = abnCache.2par.asia, max.parents = 1,
  mcmc.scheme = c(100, 9, 100))
max(apply(out$dags, 3, rowSums))

## bic (smaller is better) needs a cache built with method = "mle"
\dontrun{
cache.mle <- abn::buildScoreCache(data.df = abnCache.2par.asia$data.df,
  data.dists = dist.asia, max.parents = 2, method = "mle")
out <- mcmcabn(score.cache = cache.mle, score = "bic", mcmc.scheme = c(100, 9, 100))
summary(out)
}

## Heating: the temperature decreases to one over the first 50 steps
out <- mcmcabn(score.cache = abnCache.2par.asia, mcmc.scheme = c(100, 0, 100),
  heating = 50)
plot(out)
}

\keyword{models}
