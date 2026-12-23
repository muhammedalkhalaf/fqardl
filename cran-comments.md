## fqardl 1.1.2

CRAN version: 1.1.1 (2026-11-10).

### Changes

* fqardl(), fnardl(), mtnardl(): a transformed term in the formula, such as log(y), is now an error. Up to 1.1.1 log(y) ~ log(x) was estimated as y ~ x without a message, so users obtained wrong results.
* Missing values inside the sample are now an error in these functions and in the Fourier unit root tests; up to 1.1.1 observations that are not consecutive were joined. Missing values at the ends of the sample are dropped with a warning.
* fourier_unit_root_analysis(): the printed note on Fourier terms follows the F test only.
* fnardl(), mtnardl(): clear error for a regressor that never rises or never falls.
* README and NEWS corrected.

### Test environments

* Local: R 4.5.3 on Linux (x86_64).

### R CMD check results

R CMD check --as-cran --no-manual on R 4.5.3 (Linux): 0 errors, 1 WARNING, 1 NOTE. Both come from the build machine and are to be replaced by the win-builder result before submission.
