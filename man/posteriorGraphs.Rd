\name{posteriorGraphs}
\alias{posteriorGraphs}

\title{Distinct DAGs or equivalence classes of the sample and their frequencies}

\description{The distinct DAGs of the sample, or their Markov equivalence classes represented by
  MPDAGs, ordered by decreasing frequency: the posterior distribution over DAGs or over classes
  as estimated by the sample.}

\usage{
posteriorGraphs(x, type = c("dag", "mpdag"), max.parents = c("ignore", "flag", "strict"),
                window = NULL)
}

\arguments{
  \item{x}{an object of class \code{mcmcabn}, the output of \code{\link{mcmcabn}} or
    \code{\link{mcmcabnHeated}}.}
  \item{type}{\code{"dag"}: the distinct DAGs; \code{"mpdag"}: the distinct MPDAGs of the
    sampled DAGs (\code{\link{mpdag}} with the banned and retained arcs of \code{x}), i.e. the
    classes of Markov equivalent DAGs that respect these arcs.}
  \item{max.parents}{only for \code{type = "mpdag"}: \code{"ignore"} (the default);
    \code{"flag"} adds a column that says whether a maximal number of parents that differs
    between the nodes excludes some DAGs of the class, see \code{\link{posteriorEdges}};
    \code{"strict"} is not implemented yet.}
  \item{window}{\code{NULL} (the default) or a non-negative number: keep only the DAGs or
    classes whose log Bayes factor against the best sampled DAG (column \code{log.bf}) is at most
    \code{window} (Occam's window), see details.}
}

\details{
All DAGs of \code{x$dags} are used (the state at the end of the burn-in and the returned DAGs).
The frequency of a DAG estimates its posterior probability; the frequency of a class, the sum of
the frequencies of its sampled DAGs, estimates the posterior probability of the class. Markov
equivalent DAGs encode the same conditional independences and are hardly distinguished by the
data, so the posterior is often spread over several DAGs of a class: the classes are fewer and
more probable than the DAGs, and the most probable class is what the data determine best. The
scores of abn are not exactly score equivalent, so the DAGs of a class have different (but
similar) scores; \code{score.min} and \code{score.max} show their range among the sampled DAGs.

The column \code{log.bf} is the natural log of the Bayes factor of the best sampled DAG against
the DAG (for a class: against its best sampled DAG), i.e. the difference of their log marginal
likelihoods. For \code{score = "bic"}, \code{"aic"} or \code{"mdl"} it is half the difference
of the scores, the difference of the log targets of the sampler; for BIC an approximation of
the log Bayes factor. It measures the evidence of the data alone and does not include the
structural prior, so that the ordering by \code{log.bf} may differ from the ordering by
frequency. On the scale of Kass and Raftery (1995), a log Bayes factor below 1 is "not worth
more than a bare mention", 1 to 3 "positive", 3 to 5 "strong" and above 5 "very strong"
evidence. With \code{window = 1}, the result contains the DAGs or classes that the data cannot
distinguish from the best one; this is Occam's window of Madigan and Raftery (1994), there
defined with posterior odds, which coincide with the Bayes factors for a uniform prior. Only
sampled DAGs are considered: a DAG of the window that was never sampled is missing, which is
unlikely for a DAG nearly as good as the best one in a sample long enough.

For samples drawn with \code{score = "bic"}, \code{"aic"} or \code{"mdl"} the frequencies are
score-based weights rather than posterior probabilities (see \code{score} in
\code{\link{mcmcabn}}).
}

\value{A data.frame with one row per distinct graph, ordered by decreasing frequency (ties: by
  first occurrence), with the columns
  \item{frequency, count}{the proportion and the number of sampled DAGs (of the class).}
  \item{cumulative}{the cumulative sum of \code{frequency} over the rows: the proportion of
    the sampled DAGs that belong to this or a more frequent row (of the rows kept by
    \code{window}).}
  \item{score}{(\code{"dag"}) the score of the DAG, on the scale of the cache.}
  \item{arcs}{(\code{"dag"}) the number of arcs.}
  \item{n.dags}{(\code{"mpdag"}) the number of distinct sampled DAGs of the class.}
  \item{score.min, score.max}{(\code{"mpdag"}) the smallest and largest score of the sampled
    DAGs of the class.}
  \item{log.bf}{the log Bayes factor of the best sampled DAG against the DAG (the best sampled
    DAG of the class), see details; 0 for the best one.}
  \item{edges, undirected}{(\code{"mpdag"}) the number of edges of the MPDAG and of its
    undirected edges.}
  \item{first}{the index in \code{x$dags} of the first sampled DAG (of the class), e.g.
    \code{x$dags[, , first]} is a DAG of the row; 1 is the state at the end of the burn-in.}
  \item{max.parents.split}{(\code{"mpdag"} with \code{max.parents = "flag"}) whether the class
    contains DAGs with more parents than \code{x$max.parents} allows.}
  The attribute \code{graphs} is an array \code{[child, parent, k]} with the DAGs or MPDAGs in
  the order of the rows (for an MPDAG, an undirected edge has a one in both directions), the
  attribute \code{type} the type.}

\references{
Kass, R. E. and Raftery, A. E. (1995). Bayes factors. Journal of the American Statistical
Association, 90(430), 773-795.

Madigan, D. and Raftery, A. E. (1994). Model selection and accounting for model uncertainty in
graphical models using Occam's window. Journal of the American Statistical Association,
89(428), 1535-1546.
}

\seealso{\code{\link{mpdag}}, \code{\link{posteriorEdges}}, \code{\link{posteriorFeature}}}

\examples{
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))
dags <- posteriorGraphs(out)
head(dags)
classes <- posteriorGraphs(out, "mpdag")
head(classes)
attr(classes, "graphs")[, , 1]   # the MPDAG of the most frequent class
## the classes that the data cannot distinguish from the best one
posteriorGraphs(out, "mpdag", window = 1)
}

\keyword{graphs}
