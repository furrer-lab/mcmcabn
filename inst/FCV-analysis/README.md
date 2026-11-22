# Overview

This directory contains the necesary code to reproduce the results from the article: "Kratzer G, Lewis FI, Willi B, Meli ML, Boretti FS, Hofmann-Lehmann R, Torgerson P, Furrer R and Hartnack S (2020) Bayesian Network Modeling Applied to Feline Calicivirus Infection Among Cats in  Switzerland. Front. Vet. Sci. 7:73. doi: 10.3389/fvets.2020.00073".

Note that the data are stored in the `abn` R package. 

## Files in the directory

* `README.md` this file
* `FCV-analysis.R` the R code.

Author: Gilles Kratzer
Contact: gilles.kratzer@math.uzh.ch

## Note (mcmcabn 1.0.0)

The script is kept as it was written for the article (mcmcabn 0.x, abn 2.x) and is not
maintained. It does not run with current versions of the software: several functions and
arguments of abn and mcmcabn have been renamed or removed since, and the results of mcmcabn
1.0.0 differ from those of 0.x (see `NEWS.md`). Only the very first line of the script, a
`warning()` stating this, has been added; nothing else has been changed or adapted. The file is
for archiving purposes.
