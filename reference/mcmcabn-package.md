# mcmcabn: a structural MCMC sampler for DAGs

mcmcabn samples directed acyclic graphs (DAGs) from their posterior
distribution, given a cache of local scores computed with
[buildScoreCache](https://r-bayesian-networks.org/reference/buildScoreCache.html)
from the abn package. Instead of a single best structure it quantifies
the uncertainty about the structure: posterior probabilities of arcs and
of other structural features, averaged over all supported DAGs.

## Details

Bayesian network modeling is suited to messy, highly correlated and
complex data. Its focus is structure discovery: finding the graphical
model that describes the relations between the variables. When the data
do not determine a single structure, reporting only the best DAG hides
this uncertainty. mcmcabn samples the DAGs instead.

The sampler
[`mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/mcmc.md)
combines the classical MC3 move (addition, removal or reversal of an
arc) with the new edge reversal (REV) of Grzegorczyk and Husmeier (2008)
[doi:10.1007/s10994-008-5057-7](https://doi.org/10.1007/s10994-008-5057-7)
and the Markov blanket resampling (MBR) of Su and Borsuk (2016)
<https://jmlr.org/papers/v17/su16a.html>. Three structural priors are
available: the prior of Koivisto and Sood (2004), a uniform prior and a
user-defined prior. Banned and retained arcs and the maximum number of
parents are taken from the score cache.
[`mcmcabnHeated`](https://furrer-lab.github.io/mcmcabn/reference/mcmcabnHeated.md)
runs coupled heated chains (parallel tempering) for multimodal
posteriors. The samples are analyzed with
[`posteriorEdges`](https://furrer-lab.github.io/mcmcabn/reference/posteriorEdges.md),
[`posteriorFeature`](https://furrer-lab.github.io/mcmcabn/reference/posteriorFeature.md)
and
[`posteriorGraphs`](https://furrer-lab.github.io/mcmcabn/reference/posteriorGraphs.md)
(edges, features and equivalence classes; graph functions
[`mpdag`](https://furrer-lab.github.io/mcmcabn/reference/mpdag.md) and
[`moralGraph`](https://furrer-lab.github.io/mcmcabn/reference/moralGraph.md)),
[`summary.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/summary.md)
and
[`plot.mcmcabn`](https://furrer-lab.github.io/mcmcabn/reference/plot.md).

The vignettes give an introduction
([`vignette("mcmcabn")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn.md)),
the choices of the model and the sampler, heating and parallel tempering
([`vignette("mcmcabn-advanced")`](https://furrer-lab.github.io/mcmcabn/articles/mcmcabn-advanced.md))
and a validation of the sampler against exactly enumerated posteriors
(`vignette("mcmcabn-validation")`). The website
<https://furrer-lab.github.io/mcmcabn/> shows them online. The analysis
of the feline calicivirus data (Kratzer et al., 2020) is in the package
directory `FCV-analysis`
(`system.file("FCV-analysis", package = "mcmcabn")`).

## References

Kratzer, G., Lewis, F. I., Willi, B., Meli, M. L., Boretti, F. S.,
Hofmann-Lehmann, R., Torgerson, P., Furrer, R. and Hartnack, S. (2020).
Bayesian network modeling applied to feline calicivirus infection among
cats in Switzerland. Frontiers in Veterinary Science, 7, 73.
[doi:10.3389/fvets.2020.00073](https://doi.org/10.3389/fvets.2020.00073)
. (Preferred reference.)

Kratzer, G. and Furrer, R. (2019). Is a single unique Bayesian network
enough to accurately represent your data? arXiv preprint
arXiv:1902.06641.

## Development

Since version 1.0.0 the package has been developed by Reinhard Furrer
with extensive use of the AI coding assistant Claude (Anthropic). Bug
fixes, new functions, tests, help pages and vignettes were drafted with
it; the maintainer reviewed every change, validated the sampler
(`vignette("mcmcabn-validation")`) and is responsible for the package.

## Author

Gilles Kratzer, Reinhard Furrer

## Examples

``` r
citation("mcmcabn")
#> To cite `mcmcabn` package in publication use select the most
#> appropriate among:
#> 
#>   Kratzer G, Lewis FI, Willi B, Meli ML, Boretti FS, Hofmann-Lehmann R,
#>   Torgerson P, Furrer R and Hartnack S (2020) Bayesian Network Modeling
#>   Applied to Feline Calicivirus Infection Among Cats in Switzerland.
#>   Front. Vet. Sci. 7:73. doi: 10.3389/fvets.2020.00073
#> 
#>   Kratzer, G. and Furrer, R. (2019). Is a single unique Bayesian
#>   network enough to accurately represent your data?. arXiv preprint
#>   arXiv:1902.06641
#> 
#>   Furrer, R. and Kratzer, G. (2026). mcmcabn: Flexible Implementation
#>   of a Structural MCMC Sampler for DAGs. R package version 1.1.0.
#>   https://github.com/furrer-lab/mcmcabn
#> 
#> To see these entries in BibTeX format, use 'print(<citation>,
#> bibtex=TRUE)', 'toBibtex(.)', or set
#> 'options(citation.bibtex.max=999)'.
```
