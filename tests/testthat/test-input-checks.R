pd <- generate_panel_data(n_groups = 6, n_time = 30)
td <- generate_ts_data(n = 100)

test_that("transformed terms stop in every function", {
  expect_error(panel_ardl(log(gdp) ~ log(trade), pd, "country", "year"), "transformed terms")
  expect_error(pnardl(gdp ~ log(trade), pd, "country", "year"), "transformed terms")
  expect_error(rardl(log(gdp) ~ trade, td), "transformed terms")
  expect_error(fourier_ardl(gdp ~ log(trade), td), "transformed terms")
  expect_error(qnardl(gdp ~ I(trade^2), td), "transformed terms")
  expect_error(panel_ardl(gdp ~ nothere, pd, "country", "year"), "not found")
})

test_that("missing values stop in the time series functions", {
  td$trade[50] <- NA
  expect_error(rardl(gdp ~ trade, td), "missing values")
  expect_error(fourier_ardl(gdp ~ trade, td), "missing values")
  expect_error(qnardl(gdp ~ trade, td), "missing values")
})

test_that("panel_ardl reports gaps, missing values and repeated periods", {
  f <- function(d, ...) panel_ardl(gdp ~ trade, d, "country", "year",
                                   estimator = "mg", ...)
  expect_no_warning(f(pd))
  expect_no_warning(f(pd[!(pd$country == 2 & pd$year < 1975), ]))
  expect_warning(f(pd[-15, ]), "gaps in 'year' in panel\\(s\\) 1:")
  expect_warning(f(pd[pd$year != 1980, ]), "between 1979 and 1981")
  expect_error(f(rbind(pd, pd[5, ])), "repeated periods .*1 1974")
  pd$trade[c(10, 40)] <- NA
  expect_warning(f(pd), "2 row\\(s\\) with missing values")
})

test_that("panel_ardl counts and names the panels used", {
  d <- pd[!(pd$country == 3 & pd$year > 1974), ]
  for (e in c("pmg", "mg", "dfe")) {
    expect_warning(fit <- panel_ardl(gdp ~ trade, d, "country", "year", estimator = e),
                   "1 of 6 panels .*: 3$")
    expect_equal(fit$ngroups, 5L)
    expect_equal(fit$groups, c(1, 2, 4, 5, 6))
    ref <- panel_ardl(gdp ~ trade, pd[pd$country != 3, ], "country", "year", estimator = e)
    expect_equal(fit$long_run, ref$long_run)
    expect_equal(fit$long_run_se, ref$long_run_se)
  }
})

test_that("arguments without effect are reported, digits is effective", {
  expect_warning(panel_ardl(gdp ~ trade, pd, "country", "year", cluster = TRUE), "only with")
  expect_warning(panel_ardl(gdp ~ trade, pd, "country", "year", ec = FALSE), "no effect")
  expect_no_warning(fit <- panel_ardl(gdp ~ trade, pd, "country", "year",
                                      estimator = "dfe", cluster = TRUE))
  out <- function(...) paste(capture.output(summary(fit, ...)), collapse = "\n")
  b <- fit$long_run[["trade"]]
  expect_match(out(), sprintf("%.7f", b), fixed = TRUE)
  expect_match(out(digits = 3), sprintf(" %.3f ", b), fixed = TRUE)
  expect_no_match(out(digits = 3), sprintf("%.4f", b), fixed = TRUE)
  expect_warning(rardl(gdp ~ trade, td, window = 90, parallel = TRUE), "ignored")
})

test_that("pnardl checks its input", {
  f <- function(d, ...) pnardl(gdp ~ trade, d, "country", "year", estimator = "mg", ...)
  expect_error(f(pd, effect = "twoways"), "not implemented")
  expect_error(f(pd, effect = "time"), "not implemented")
  expect_error(f(rbind(pd, pd[5, ])), "repeated periods")
  expect_warning(f(pd[-15, ]), "gaps in 'year'")
  d <- pd; d$trade[15] <- NA
  expect_error(f(d), "missing values inside a panel .*1 1984")
  d <- pd; d$trade[c(1, 30)] <- NA
  expect_message(a <- f(d), "2 row")
  expect_equal(a$long_run, f(pd[-c(1, 30), ])$long_run)
})
