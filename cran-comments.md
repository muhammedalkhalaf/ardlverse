## ardlverse 2.1.3

CRAN version: 2.1.1.

* `ardl_diagnostics()` on a `panel_ardl()` fit tested the residuals of all panels as one time series; the tests are now computed within panels.
* `panel_ardl(trend = TRUE)` had no effect; a linear trend now enters the model.
* Formulas with transformed terms such as `log(y) ~ log(x)` were read as `y ~ x` by five functions; they now stop with an error.
* `pnardl(effect = "time")` and `"twoways"` had no effect and now stop.
* Gaps in time, repeated periods, missing values and panels that are not used are reported.
* Changes of version 2.1.2, which was not submitted to CRAN: checks in `hausman_test()` and its documentation.

## Test environments

* Linux (x86_64), R 4.5.3, `R CMD check --as-cran`

## R CMD check results

0 errors, 0 warnings, 1 note: the build machine has no access to some of the URLs in the package.
