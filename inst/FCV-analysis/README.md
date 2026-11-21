# Overview

This directory contains the necesary code to reproduce the results from the article: "Kratzer G, Lewis FI, Willi B, Meli ML, Boretti FS, Hofmann-Lehmann R, Torgerson P, Furrer R and Hartnack S (2020) Bayesian Network Modeling Applied to Feline Calicivirus Infection Among Cats in  Switzerland. Front. Vet. Sci. 7:73. doi: 10.3389/fvets.2020.00073".

Note that the data are stored in the `abn` R package. 

The article used mcmcabn 0.x. The script is kept as an archive: its calls are updated to abn >= 3.0 and mcmcabn 1.0.0, but it has not been rerun with these versions (it runs for more than 40 hours), and its results differ from the article (see the note at the top of the script).

## Files in the directory

* `README.md` this file
* `FCV-analysis.R` the R code.

Author: Gilles Kratzer
Contact: gilles.kratzer@math.uzh.ch
