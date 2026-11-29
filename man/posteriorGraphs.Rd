\name{posteriorGraphs}
\alias{posteriorGraphs}

\title{Distinct DAGs or equivalence classes of the sample and their frequencies}

\description{The distinct DAGs of the sample, or their Markov equivalence classes represented by
  MPDAGs, ordered by decreasing frequency: the posterior distribution over DAGs or over classes
  as estimated by the sample.}

\usage{
posteriorGraphs(x, type = c("dag", "mpdag"), max.parents = c("ignore", "flag", "strict"))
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

For samples drawn with \code{score = "bic"}, \code{"aic"} or \code{"mdl"} the frequencies are
score-based weights rather than posterior probabilities (see \code{score} in
\code{\link{mcmcabn}}).
}

\value{A data.frame with one row per distinct graph, ordered by decreasing frequency (ties: by
  first occurrence), with the columns
  \item{frequency, count}{the proportion and the number of sampled DAGs (of the class).}
  \item{score}{(\code{"dag"}) the score of the DAG, on the scale of the cache.}
  \item{arcs}{(\code{"dag"}) the number of arcs.}
  \item{n.dags}{(\code{"mpdag"}) the number of distinct sampled DAGs of the class.}
  \item{score.min, score.max}{(\code{"mpdag"}) the smallest and largest score of the sampled
    DAGs of the class.}
  \item{edges, undirected}{(\code{"mpdag"}) the number of edges of the MPDAG and of its
    undirected edges.}
  \item{first}{the index in \code{x$dags} of the first sampled DAG (of the class).}
  \item{max.parents.split}{(\code{"mpdag"} with \code{max.parents = "flag"}) whether the class
    contains DAGs with more parents than \code{x$max.parents} allows.}
  The attribute \code{graphs} is an array \code{[child, parent, k]} with the DAGs or MPDAGs in
  the order of the rows (for an MPDAG, an undirected edge has a one in both directions), the
  attribute \code{type} the type.}

\seealso{\code{\link{mpdag}}, \code{\link{posteriorEdges}}, \code{\link{posteriorFeature}}}

\examples{
out <- mcmcabn(abnCache.sim4, mcmc.scheme = c(1000, 4, 1000))
dags <- posteriorGraphs(out)
head(dags)
classes <- posteriorGraphs(out, "mpdag")
head(classes)
attr(classes, "graphs")[, , 1]   # the MPDAG of the most frequent class
}

\keyword{graphs}
