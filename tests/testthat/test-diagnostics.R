# Tests for diagnostic functions

test_that("ardl_diagnostics works with fourier_ardl", {
  skip_on_cran()
  
  data <- generate_ts_data(n = 80, seed = 123)
  
  model <- fourier_ardl(
    gdp ~ investment,
    data = data,
    p = 1, q = 1,
    k = 1
  )
  
  diag <- ardl_diagnostics(model)
  
  expect_s3_class(diag, "ardl_diagnostics")
  expect_true(!is.null(diag$serial_corr))
  expect_true(!is.null(diag$hetero_bp))
  expect_true(!is.null(diag$arch))
  expect_true(!is.null(diag$normality))
  expect_true(!is.null(diag$cusum))
  expect_true(!is.null(diag$cusumsq))
})

test_that("ardl_diagnostics works with boot_ardl", {
  skip_on_cran()
  
  data <- generate_ts_data(n = 80, seed = 456)
  
  model <- boot_ardl(
    gdp ~ investment,
    data = data,
    p = 1, q = 1,
    nboot = 50
  )
  
  diag <- ardl_diagnostics(model)
  
  expect_s3_class(diag, "ardl_diagnostics")
  expect_true(!is.null(diag$residuals))
})

test_that("CUSUM test returns correct structure", {
  resid <- rnorm(100)
  
  cusum <- ardlverse:::.cusum_test(resid)
  
  expect_true(!is.null(cusum$cusum))
  expect_true(!is.null(cusum$upper_bound))
  expect_true(!is.null(cusum$lower_bound))
  expect_true(is.logical(cusum$crosses_bounds))
})

test_that("Jarque-Bera test works", {
  # Normal residuals
  resid_normal <- rnorm(100)
  jb_normal <- ardlverse:::.jarque_bera_test(resid_normal)
  
  expect_true(jb_normal$statistic >= 0)
  expect_true(jb_normal$p.value >= 0 && jb_normal$p.value <= 1)
  
  # Non-normal residuals (uniform)
  resid_uniform <- runif(100)
  jb_uniform <- ardlverse:::.jarque_bera_test(resid_uniform)
  
  # Uniform should have lower p-value (more likely to reject normality)
  # This is a probabilistic test, so we don't make strict assertions
  expect_true(!is.null(jb_uniform$skewness))
  expect_true(!is.null(jb_uniform$kurtosis))
})

# Panel models ---------------------------------------------------------------

panel_fit <- function(estimator = "mg", n_groups = 5, n_time = 30) {
  data <- generate_panel_data(n_groups = n_groups, n_time = n_time, seed = 123)
  panel_ardl(gdp ~ inflation + investment, data = data, id = "country",
             time = "year", p = 1, q = 1, estimator = estimator)
}

test_that("panel_ardl keeps the panel of each residual and its regressors", {
  for (est in c("pmg", "mg", "dfe")) {
    m <- panel_fit(est)
    expect_length(m$group_ids, m$nobs)
    expect_equal(as.vector(table(m$group_ids)), rep(29, 5))
    expect_equal(nrow(m$design), m$nobs)
    expect_equal(as.vector(tapply(m$residuals, m$group_ids, sum)), rep(0, 5),
                 tolerance = 1e-8)
  }
})

test_that("panel tests equal a hand computation on lm() fits by country", {
  data <- generate_panel_data(n_groups = 5, n_time = 30, seed = 123)
  d <- ardl_diagnostics(panel_fit("mg"), lags = 2, arch_lags = 2)

  hand <- vapply(as.character(d$by_panel$panel), function(g) {
    x <- data[data$country == g, ]
    x <- x[order(x$year), ]
    n <- nrow(x)
    z <- data.frame(dy = diff(x$gdp), ly = x$gdp[-n],
                    inf = x$inflation[-1], inv = x$investment[-1],
                    dinf = diff(x$inflation), dinv = diff(x$investment))
    fit <- lm(dy ~ ., data = z)
    e <- residuals(fit)
    bg <- lmtest::bgtest(fit, order = 2, type = "F")
    c(bg = unname(bg$p.value),
      lb = Box.test(e, 2, "Ljung-Box")$statistic[[1]],
      sw = shapiro.test(e)$p.value)
  }, numeric(3))

  expect_equal(d$by_panel$serial_corr, unname(hand["bg", ]), tolerance = 1e-8)
  expect_equal(d$serial_corr$statistic,
               sum(qchisq(hand["bg", ], 2, lower.tail = FALSE)),
               tolerance = 1e-8)
  expect_equal(d$serial_corr$parameter, 10)
  expect_equal(d$ljung_box$statistic, sum(hand["lb", ]), tolerance = 1e-8)
  expect_equal(d$shapiro$statistic, -2 * sum(log(hand["sw", ])),
               tolerance = 1e-8)
})

test_that("panel tests do not depend on the order or the scale of the panels", {
  m <- panel_fit("mg")
  d <- ardl_diagnostics(m)

  r <- m
  o <- order(-match(m$group_ids, unique(m$group_ids)), seq_along(m$group_ids))
  r$residuals <- m$residuals[o]
  r$fitted    <- m$fitted[o]
  r$group_ids <- m$group_ids[o]
  r$design    <- m$design[o, ]
  s <- m
  s$residuals <- m$residuals * match(m$group_ids, unique(m$group_ids))^3

  for (test in c("serial_corr", "ljung_box", "arch", "normality", "shapiro")) {
    expect_equal(ardl_diagnostics(r)[[test]]$statistic, d[[test]]$statistic)
    expect_equal(ardl_diagnostics(s)[[test]]$statistic, d[[test]]$statistic)
  }
})

test_that("panels too short for a test are left out with a warning", {
  m <- panel_fit("mg", n_time = 12)
  expect_warning(d <- ardl_diagnostics(m, lags = 5, arch_lags = 5),
                 "too short for: serial_corr, arch")
  expect_true(is.na(d$serial_corr$p.value))
  expect_output(summary(d), "Number of panels")
  m$group_ids <- NULL
  expect_error(ardl_diagnostics(m), "Estimate the model again")
})

test_that("the bridge critical value matches the constant used for one series", {
  expect_equal(ardlverse:::.sup_bridge_crit(0.05), 1.358, tolerance = 1e-3)
})

test_that("panel diagnostics print and plot", {
  d <- ardl_diagnostics(panel_fit("pmg"))
  expect_output(summary(d), "combined across panels")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit(grDevices::dev.off())
  expect_length(suppressMessages(plot(d)), 4)
})
