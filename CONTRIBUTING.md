# Contributing to mcmcabn

This outlines how to report a problem with `mcmcabn` and how to propose
a change.

## Reporting a problem

Please open an [issue](https://github.com/furrer-lab/mcmcabn/issues)
(first check the [closed
issues](https://github.com/furrer-lab/mcmcabn/issues?q=is%3Aissue+is%3Aclosed)).
A good report contains

- a minimal reproducible example, ideally with a score cache shipped
  with the package (`abnCache.asia`, `abnCache.sim4`) or built from a
  small data set,
- the output of
  [`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html), including
  the versions of `mcmcabn`, `abn` and `INLA`.

For a suspected error of the sampler (a wrong posterior rather than an
error message), a problem with few nodes whose posterior can be
enumerated exactly is the most helpful; see the validation vignette
(`vignettes/mcmcabn-validation.pdf`) for how we compare a sample with
the exact posterior.

## The pull request process

### Fixing typos

Typos and other language errors in the documentation can be fixed
directly in the GitHub web interface: click on the edit (pen) button of
the source file and GitHub guides you through forking the repository and
creating a [pull
request](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/proposing-changes-to-your-work-with-pull-requests/creating-a-pull-request).
The documentation is in US English. Help pages are written by hand in
`man/*.Rd` (no roxygen): edit the `.Rd` file, not the R code.

### Beyond typos

> \[!NOTE\] With the exception of simple typos, please do not open a
> pull request without an existing issue that it relates to. Link the
> pull request to the issue by writing `Closes #<number>` in its
> description.

- If you want to help but have nothing specific in mind, look at the
  issues labeled [help
  wanted](https://github.com/furrer-lab/mcmcabn/labels/help%20wanted) or
  [good first
  issue](https://github.com/furrer-lab/mcmcabn/labels/good%20first%20issue).
- If you have a specific contribution in mind, check whether an issue
  exists. If yes, comment on it; if no, open a [new
  issue](https://github.com/furrer-lab/mcmcabn/issues/new) describing
  the change. For inspiration on how to write a good issue see the
  [tidyteam code review
  principles](https://code-review.tidyverse.org/issues/).

Then fork the repository, create a branch, commit your changes and open
a pull request against `main`.

## Development

### Setup

`mcmcabn` depends on `abn`, which is installed from
[furrer-lab/abn](https://github.com/furrer-lab/abn) (see the README).
`abn` needs the Bioconductor packages `graph` and `Rgraphviz`, the
[INLA](https://www.r-inla.org/download) package and the system library
JAGS.

> \[!IMPORTANT\] Without INLA,
> [`abn::buildScoreCache()`](https://r-bayesian-networks.org/reference/buildScoreCache.html)
> fails and the tests in `tests/testthat/test.R` that build a score
> cache are *skipped*, not failed. Install INLA before running the
> tests.

### Conventions

- Adjacency matrices follow `abn`: `dag[child, parent] == 1`.
- Internal functions are in camelCase; exported functions and arguments
  keep their names.
- Scores are reported on `abn`’s scale: `mlik` as is, `bic`, `aic` and
  `mdl` as the score itself (smaller is better).
- A move of the sampler must use identical rules forward and backward:
  use the shared helpers in `R/mcmcabn-utiles.R` (`mc3Neighbors()`,
  `localCandidates()`, `localLogWeights()`, …).
- Lines have at most 100 characters.

### Documenting a change

Each change is documented in `dev/` as *issue -\> why -\> change -\>
checks*:

- `dev/BugFixes.md`: bugs (numbered entries),
- `dev/Improvements.md`: everything else (new output, warnings,
  usability, infrastructure),
- `dev/Design.md`: design decisions.

User-visible changes are also listed in `NEWS.md`. One change per commit
is preferred.

### Testing

Build and check from a clean copy of the repository (building in the
working tree drops the tarball into it):

``` sh
d=$(mktemp -d) && git archive HEAD | tar x -C "$d" && cd "$d"
R CMD build . && R CMD check mcmcabn_*.tar.gz
```

To run only the tests, install the package and run them like
`R CMD check` does: `cd tests && Rscript testthat.R`.

For changes of the sampler (`R/mcmc.R`, `R/mcmc-heated.R`, `R/mc3.R`,
`R/REV.R`, `R/MBR.R`), passing tests are not enough: the asia posterior
is close to a point mass. Check the sample against the exact posterior
of a small problem (total variation distance, compared with an i.i.d.
sample of the same size), as in the validation vignette.

### The validation vignette

The validation vignette is static: its source
`vignettes/src/mcmcabn-validation.Rmd` is rendered by hand (about 6
minutes) and the PDF `vignettes/mcmcabn-validation.pdf` is shipped.
Re-render it after changes of the sampler with the commands in the
header of the Rmd, and compact the PDF with
`tools::compactPDF(..., gs_quality = "ebook")`.

### Website

The [pkgdown site](https://furrer-lab.github.io/mcmcabn/) is built by
`.github/workflows/pkgdown.yaml` on pushes to `main` that change files
shown on the site, and deployed to the branch `gh-pages`. Do not commit
`docs/`.

## Versions and releases

`mcmcabn` uses [semantic versioning](https://semver.org/)
`MAJOR.MINOR.PATCH`. A release:

1.  Update the version in `DESCRIPTION` and in `inst/CITATION` (two
    places), and the heading of `NEWS.md`.
2.  Build and check from a clean copy (see above).
3.  Commit, create an annotated tag `vX.Y.Z` and push `main` and the
    tag.
4.  Create a GitHub release from the tag with the `NEWS.md` section of
    the version.

## Use of generative AI

Parts of `mcmcabn` were developed with the assistance of generative AI
(see the README, section “Development”). If you use such tools for a
contribution, please say so in the pull request; you remain responsible
for the change, and it is reviewed like any other.

## Code of conduct

Please be respectful and constructive in issues and pull requests.
