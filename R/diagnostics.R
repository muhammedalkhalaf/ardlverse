#' @title ARDL Model Diagnostics
#' @description Comprehensive diagnostic tests for ARDL models
#'
#' @details
#' This function performs a battery of diagnostic tests commonly used to
#' assess the validity of ARDL models:
#'
#' \itemize{
#'   \item \strong{Serial Correlation}: Breusch-Godfrey LM test
#'   \item \strong{Heteroskedasticity}: Breusch-Pagan and ARCH tests
#'   \item \strong{Normality}: Jarque-Bera test on residuals
#'   \item \strong{Functional Form}: RESET test
#'   \item \strong{Stability}: CUSUM and CUSUMSQ tests
#' }
#'
#' \strong{Panel models.} For a \code{panel_ardl} fit every test is computed
#' panel by panel, so no lag and no cumulative sum crosses from one panel into
#' the next, and each panel has its own residual variance. The panel results are
#' then combined under independence across panels:
#' \itemize{
#'   \item Breusch-Godfrey and ARCH: F version of the auxiliary regression in
#'     each panel (the Breusch-Godfrey regression includes the regressors of the
#'     panel's equation); each p-value is converted to a chi-squared value with
#'     \code{lags} (or \code{arch_lags}) degrees of freedom and the values are
#'     summed.
#'   \item Ljung-Box, Breusch-Pagan and Jarque-Bera: sum of the panel
#'     statistics, with the sum of their degrees of freedom.
#'   \item Shapiro-Wilk: Fisher's combination, -2 times the sum of the log
#'     p-values, chi-squared with two degrees of freedom per panel.
#'   \item CUSUM and CUSUMSQ: each panel's path is divided by the square root of
#'     its length; the bound uses the level 1 - 0.95^(1/N) in each of the N
#'     panels, so that the level over all panels is 5\%.
#' }
#' The combination is a package choice. The p-values of the single panels are in
#' \code{by_panel}. The tests assume no cross-sectional dependence. Panels that
#' are too short for a test are left out of it, with a warning. The approximations
#' are poor when a panel has few observations relative to its regressors and
#' \code{lags}; choose a small \code{lags} there.
#'
#' @param model An estimated model object (panel_ardl, boot_ardl, qnardl, or fourier_ardl)
#' @param lags Integer. Number of lags for serial correlation tests (default: 4)
#' @param arch_lags Integer. Number of lags for ARCH test (default: 4)
#'
#' @return An object of class "ardl_diagnostics" containing all test results. For
#'   a \code{panel_ardl} fit also \code{group_ids}, \code{npanels} and
#'   \code{by_panel}, a data frame with the number of observations and the
#'   p-values of each panel (\code{NA} where a panel is too short for a test).
#'
#' @examples
#' \donttest{
#' # Estimate model
#' model <- fourier_ardl(gdp ~ investment, data = macro_data, p = 2, q = 2)
#'
#' # Run diagnostics
#' diag <- ardl_diagnostics(model)
#' summary(diag)
#' plot(diag)
#' }
#'
#' @export
#' @importFrom stats residuals fitted lm pchisq pf shapiro.test Box.test qchisq embed
#'   uniroot setNames ave sd
#' @importFrom lmtest bgtest bptest resettest
ardl_diagnostics <- function(model, lags = 4, arch_lags = 4) {
  
  # Panel models: panel-by-panel tests
  if (inherits(model, "panel_ardl")) {
    return(.panel_diagnostics(model, lags, arch_lags))
  }

  # Extract residuals and model
  if (inherits(model, "boot_ardl")) {
    resid <- residuals(model$model)
    fitted_vals <- fitted(model$model)
    lm_model <- model$model
  } else if (inherits(model, "fourier_ardl")) {
    resid <- model$residuals
    fitted_vals <- model$fitted
    lm_model <- model$model
  } else if (inherits(model, "qnardl")) {
    # Use median quantile results
    tau_50 <- which.min(abs(model$tau - 0.5))
    resid <- model$results_by_tau[[tau_50]]$residuals
    fitted_vals <- model$results_by_tau[[tau_50]]$fitted
    lm_model <- model$results_by_tau[[tau_50]]$model
  } else {
    stop("Model must be of class panel_ardl, boot_ardl, qnardl, or fourier_ardl")
  }
  
  n <- length(resid)
  results <- list()
  
  # 1. Serial Correlation Test (Breusch-Godfrey)
  if (!is.null(lm_model)) {
    results$serial_corr <- tryCatch({
      lmtest::bgtest(lm_model, order = lags)
    }, error = function(e) {
      .manual_bg_test(resid, lags)
    })
  } else {
    results$serial_corr <- .manual_bg_test(resid, lags)
  }
  
  # 2. Ljung-Box Test
  results$ljung_box <- Box.test(resid, lag = lags, type = "Ljung-Box")
  
  # 3. Heteroskedasticity Test (Breusch-Pagan)
  if (!is.null(lm_model)) {
    results$hetero_bp <- tryCatch({
      lmtest::bptest(lm_model)
    }, error = function(e) {
      .manual_bp_test(resid, fitted_vals)
    })
  } else {
    results$hetero_bp <- .manual_bp_test(resid, fitted_vals)
  }
  
  # 4. ARCH Test
  results$arch <- .arch_test(resid, arch_lags)
  
  # 5. Normality Test (Jarque-Bera)
  results$normality <- .jarque_bera_test(resid)
  
  # 6. Shapiro-Wilk Test (for smaller samples)
  if (n <= 5000) {
    results$shapiro <- shapiro.test(resid)
  }
  
  # 7. RESET Test (Functional Form)
  if (!is.null(lm_model)) {
    results$reset <- tryCatch({
      lmtest::resettest(lm_model, power = 2:3)
    }, error = function(e) NULL)
  }
  
  # 8. CUSUM Statistics
  results$cusum <- .cusum_test(resid)
  
  # 9. CUSUM of Squares
  results$cusumsq <- .cusumsq_test(resid)
  
  # Store residuals for plotting
  results$residuals <- resid
  results$fitted <- fitted_vals
  results$nobs <- n
  
  class(results) <- c("ardl_diagnostics", "list")
  return(results)
}


# -----------------------------------------------------------------------------
# Panel models: every test within panels, then combined across panels
# -----------------------------------------------------------------------------
.panel_diagnostics <- function(model, lags, arch_lags) {

  if (is.null(model$group_ids) || is.null(model$design)) {
    stop("This panel_ardl fit has no panel identifiers (it was made by an ",
         "earlier version of the package). Estimate the model again.")
  }

  ids    <- unique(model$group_ids)
  rows   <- split(seq_along(model$residuals),
                  factor(match(model$group_ids, ids), levels = seq_along(ids)))
  resid  <- unname(model$residuals)
  fitted_vals <- unname(model$fitted)

  tests <- lapply(rows, function(i) {
    .one_panel_tests(resid[i], fitted_vals[i], model$design[i, , drop = FALSE],
                     lags, arch_lags)
  })
  pick <- function(test, what) {
    vapply(tests, function(x) x[[test]][[what]], numeric(1), USE.NAMES = FALSE)
  }
  test_names <- c("serial_corr", "ljung_box", "hetero_bp", "arch",
                  "normality", "shapiro")

  results <- lapply(setNames(test_names, test_names), function(test) {
    stat <- pick(test, "statistic")
    df   <- pick(test, "df")
    used <- !is.na(stat)
    out <- list(
      statistic = if (any(used)) sum(stat[used]) else NA_real_,
      parameter = if (any(used)) sum(df[used]) else NA_real_,
      p.value   = NA_real_,
      npanels   = sum(used)
    )
    out$p.value <- pchisq(out$statistic, out$parameter, lower.tail = FALSE)
    out
  })
  results$serial_corr$method <-
    "Breusch-Godfrey test by panel (F version), combined across panels"
  results$ljung_box$method <- "Ljung-Box test by panel, sum of the statistics"
  results$hetero_bp$method <- "Breusch-Pagan test by panel, sum of the statistics"
  results$arch$method <-
    "ARCH-LM test by panel (F version), combined across panels"
  results$normality$method <- "Jarque-Bera test by panel, sum of the statistics"
  results$shapiro$method <- "Shapiro-Wilk test by panel, Fisher's combination"

  # Skewness and kurtosis of the residuals standardised within panels
  z <- unlist(lapply(rows, function(i) {
    e <- resid[i] - mean(resid[i])
    e / sqrt(mean(e^2))
  }), use.names = FALSE)
  results$normality$skewness <- mean(z^3)
  results$normality$kurtosis <- mean(z^4)

  short <- vapply(results, function(x) x$npanels < length(ids), logical(1))
  if (any(short)) {
    warning("Some panels are too short for: ",
            paste(names(short)[short], collapse = ", "),
            ". They are left out of these tests; use smaller 'lags' or ",
            "'arch_lags'.", call. = FALSE)
  }

  # CUSUM and CUSUMSQ: path of each panel over sqrt(T_i), common bound
  crit <- .sup_bridge_crit(1 - 0.95^(1 / length(ids)))
  cus  <- lapply(rows, function(i) .cusum_test(resid[i])$cusum / sqrt(length(i)))
  csq  <- lapply(rows, function(i) {
    x <- .cusumsq_test(resid[i])
    list(path = x$cusumsq, expected = x$expected,
         bound = (x$upper_bound - x$expected) * crit / 1.358)
  })
  out_c <- vapply(cus, function(x) any(abs(x) > crit), logical(1))
  out_s <- vapply(csq, function(x) any(abs(x$path - x$expected) > x$bound),
                  logical(1))
  cus   <- unlist(cus, use.names = FALSE)
  csq   <- do.call(rbind, lapply(csq, as.data.frame))

  results$cusum <- list(
    cusum = cus,
    upper_bound = rep(crit, length(cus)),
    lower_bound = rep(-crit, length(cus)),
    crosses_bounds = any(out_c),
    panels_crossing = ids[out_c],
    method = "CUSUM Test for Parameter Stability, by panel"
  )
  results$cusumsq <- list(
    cusumsq = csq$path,
    expected = csq$expected,
    upper_bound = csq$expected + csq$bound,
    lower_bound = csq$expected - csq$bound,
    crosses_bounds = any(out_s),
    panels_crossing = ids[out_s],
    method = "CUSUM of Squares Test, by panel"
  )

  results$by_panel <- data.frame(
    panel = ids,
    nobs = lengths(rows, use.names = FALSE),
    lapply(setNames(test_names, test_names), pick, what = "p.value"),
    cusum_crosses = unname(out_c),
    cusumsq_crosses = unname(out_s)
  )

  results$residuals <- unlist(lapply(rows, function(i) resid[i]),
                              use.names = FALSE)
  results$fitted    <- unlist(lapply(rows, function(i) fitted_vals[i]),
                              use.names = FALSE)
  results$group_ids <- rep(ids, lengths(rows))
  results$npanels   <- length(ids)
  results$nobs      <- length(resid)

  class(results) <- c("ardl_diagnostics", "list")
  results
}


# Tests for the residuals of one panel. Each returns a chi-squared statistic
# (exact transform of the p-value for the F and Shapiro-Wilk tests), its degrees
# of freedom and the p-value, or NA when the panel is too short.
.one_panel_tests <- function(e, fit, X, lags, arch_lags) {

  n <- length(e)
  none <- list(statistic = NA_real_, df = NA_real_, p.value = NA_real_)
  chi <- function(stat, df) {
    list(statistic = stat, df = df,
         p.value = pchisq(stat, df, lower.tail = FALSE))
  }
  from_log_p <- function(log_p, df) {
    list(statistic = qchisq(log_p, df, lower.tail = FALSE, log.p = TRUE),
         df = df, p.value = exp(log_p))
  }
  # F test of adding the columns L to the regression of y on Z
  add_f <- function(y, Z, L) {
    df2 <- length(y) - qr(cbind(Z, L))$rank
    if (df2 < 1) return(none)
    ssr0 <- sum(qr.resid(qr(Z), y)^2)
    ssr1 <- sum(qr.resid(qr(cbind(Z, L)), y)^2)
    f <- ((ssr0 - ssr1) / ncol(L)) / (ssr1 / df2)
    from_log_p(pf(f, ncol(L), df2, lower.tail = FALSE, log.p = TRUE), ncol(L))
  }
  # Lags 1..k inside the panel; pre-sample values are set to zero, as in
  # lmtest::bgtest()
  lag_mat <- function(x, k) {
    vapply(seq_len(k), function(l) c(numeric(l), x[seq_len(n - l)]), numeric(n))
  }

  out <- list(serial_corr = none, ljung_box = none, hetero_bp = none,
              arch = none, normality = none, shapiro = none)

  e2 <- e^2
  if (n > lags) {
    out$serial_corr <- add_f(e, X, lag_mat(e, lags))
    out$ljung_box <- chi(unname(Box.test(e, lag = lags,
                                         type = "Ljung-Box")$statistic), lags)
  }
  bp <- .manual_bp_test(e, fit)
  out$hetero_bp <- chi(bp$statistic, 1)
  if (n > 2 * arch_lags + 1) {
    E <- embed(e2 / mean(e2), arch_lags + 1)
    out$arch <- add_f(E[, 1], matrix(1, nrow(E), 1), E[, -1, drop = FALSE])
  }
  out$normality <- chi(.jarque_bera_test(e)$statistic, 2)
  if (n >= 3 && n <= 5000) {
    out$shapiro <- from_log_p(log(shapiro.test(e)$p.value), 2)
  }
  out
}


# Critical value c with P(sup |B(r)| > c) = alpha for a Brownian bridge B
# (1.358 for alpha = 0.05)
.sup_bridge_crit <- function(alpha) {
  j <- seq_len(100)
  tail_p <- function(x) 2 * sum((-1)^(j + 1) * exp(-2 * j^2 * x^2)) - alpha
  uniroot(tail_p, c(0.5, 10), tol = 1e-10)$root
}


#' @title Manual Breusch-Godfrey Test
#' @keywords internal
.manual_bg_test <- function(resid, lags) {
  
  n <- length(resid)
  
  # Create lagged residuals
  resid_lags <- sapply(1:lags, function(l) {
    c(rep(NA, l), resid[1:(n-l)])
  })
  
  # Auxiliary regression
  df <- data.frame(resid = resid, resid_lags)
  df <- na.omit(df)
  
  aux_model <- lm(resid ~ ., data = df)
  r_sq <- summary(aux_model)$r.squared
  
  # LM statistic
  LM <- (n - lags) * r_sq
  p_value <- 1 - pchisq(LM, df = lags)
  
  list(
    statistic = LM,
    parameter = lags,
    p.value = p_value,
    method = "Breusch-Godfrey LM Test"
  )
}


#' @title Manual Breusch-Pagan Test
#' @keywords internal
.manual_bp_test <- function(resid, fitted) {
  
  n <- length(resid)
  resid_sq <- resid^2
  
  # Regression of squared residuals on fitted values
  aux_model <- lm(resid_sq ~ fitted)
  
  # Test statistic
  RSS <- sum((resid_sq - fitted(aux_model))^2)
  TSS <- sum((resid_sq - mean(resid_sq))^2)
  r_sq <- 1 - RSS/TSS
  
  LM <- n * r_sq
  p_value <- 1 - pchisq(LM, df = 1)
  
  list(
    statistic = LM,
    parameter = 1,
    p.value = p_value,
    method = "Breusch-Pagan Test"
  )
}


#' @title ARCH Test
#' @keywords internal
.arch_test <- function(resid, lags) {
  
  n <- length(resid)
  resid_sq <- resid^2
  
  # Create lagged squared residuals
  resid_sq_lags <- sapply(1:lags, function(l) {
    c(rep(NA, l), resid_sq[1:(n-l)])
  })
  
  df <- data.frame(resid_sq = resid_sq, resid_sq_lags)
  df <- na.omit(df)
  
  aux_model <- lm(resid_sq ~ ., data = df)
  r_sq <- summary(aux_model)$r.squared
  
  # LM statistic
  LM <- (n - lags) * r_sq
  p_value <- 1 - pchisq(LM, df = lags)
  
  list(
    statistic = LM,
    parameter = lags,
    p.value = p_value,
    method = "ARCH-LM Test"
  )
}


#' @title Jarque-Bera Test
#' @keywords internal
.jarque_bera_test <- function(resid) {
  
  n <- length(resid)
  m <- mean(resid)
  s <- sd(resid)
  
  # Standardized residuals
  z <- (resid - m) / s
  
  # Skewness and Kurtosis
  skewness <- mean(z^3)
  kurtosis <- mean(z^4)
  
  # Jarque-Bera statistic
  JB <- n * (skewness^2 / 6 + (kurtosis - 3)^2 / 24)
  p_value <- 1 - pchisq(JB, df = 2)
  
  list(
    statistic = JB,
    parameter = 2,
    p.value = p_value,
    skewness = skewness,
    kurtosis = kurtosis,
    method = "Jarque-Bera Normality Test"
  )
}


#' @title CUSUM Test
#' @keywords internal
.cusum_test <- function(resid) {
  
  n <- length(resid)
  sigma <- sd(resid)
  
  # Cumulative sum of standardized OLS residuals
  cusum <- cumsum(resid) / sigma

  # CUSUM test with OLS residuals (Ploberger and Kraemer, 1992,
  # Econometrica 60(2), 271-285, doi:10.2307/2951597): cusum / sqrt(n)
  # converges to a Brownian bridge when the model has an intercept, and the
  # 5% critical value of sup |B(r)| is 1.358, a constant boundary.
  bound <- rep(1.358 * sqrt(n), n)
  
  # Check if CUSUM crosses bounds
  crosses <- any(abs(cusum) > bound)
  
  list(
    cusum = cusum,
    upper_bound = bound,
    lower_bound = -bound,
    crosses_bounds = crosses,
    method = "CUSUM Test for Parameter Stability"
  )
}


#' @title CUSUM of Squares Test
#' @keywords internal
.cusumsq_test <- function(resid) {
  
  n <- length(resid)
  resid_sq <- resid^2
  
  # Cumulative sum of squares
  cusumsq <- cumsum(resid_sq) / sum(resid_sq)
  
  # Expected value under null: t/n
  expected <- (1:n) / n
  
  # 5% bounds from the Brownian bridge limit of sqrt(n) (cusumsq - t/n),
  # scaled by sqrt(Var(e^2)) / sigma^2 (Deng and Perron, 2008, Econometric
  # Theory 24(3), 809-822, doi:10.1017/S026646660808033X); under normality
  # the scale is sqrt(2).
  s2 <- mean(resid_sq)
  scale <- sqrt(mean((resid_sq - s2)^2)) / s2
  bound <- 1.358 * scale / sqrt(n)
  
  upper <- expected + bound
  lower <- expected - bound
  
  # Check if CUSUMSQ crosses bounds
  crosses <- any(cusumsq > upper | cusumsq < lower)
  
  list(
    cusumsq = cusumsq,
    expected = expected,
    upper_bound = upper,
    lower_bound = lower,
    crosses_bounds = crosses,
    method = "CUSUM of Squares Test"
  )
}


#' @title Summary method for ardl_diagnostics
#' @export
summary.ardl_diagnostics <- function(object, ...) {
  
  cat("\n")
  cat("====================================================================\n")
  cat("              ARDL Model Diagnostic Tests\n")
  cat("====================================================================\n\n")
  
  cat("Number of observations:", object$nobs, "\n")
  panel <- !is.null(object$npanels)
  if (panel) {
    cat("Number of panels:      ", object$npanels, "\n")
    cat("Tests are computed within panels and combined across panels.\n")
  }
  lag_label <- if (panel) "  df:       " else "  Lags:     "
  cat("\n")
  
  # Serial Correlation
  cat("--------------------------------------------------------------------\n")
  cat("  SERIAL CORRELATION\n")
  cat("--------------------------------------------------------------------\n")
  
  if (!is.null(object$serial_corr)) {
    cat("Breusch-Godfrey LM Test:\n")
    cat("  Statistic:", round(object$serial_corr$statistic, 4), "\n")
    cat(lag_label, object$serial_corr$parameter, "\n")
    cat("  p-value:  ", format.pval(object$serial_corr$p.value, digits = 4), 
        .signif_stars(object$serial_corr$p.value), "\n")
  }
  
  cat("\nLjung-Box Test:\n")
  cat("  Statistic:", round(object$ljung_box$statistic, 4), "\n")
  cat("  p-value:  ", format.pval(object$ljung_box$p.value, digits = 4),
      .signif_stars(object$ljung_box$p.value), "\n")
  cat("\n")
  
  # Heteroskedasticity
  cat("--------------------------------------------------------------------\n")
  cat("  HETEROSKEDASTICITY\n")
  cat("--------------------------------------------------------------------\n")
  
  if (!is.null(object$hetero_bp)) {
    cat("Breusch-Pagan Test:\n")
    cat("  Statistic:", round(object$hetero_bp$statistic, 4), "\n")
    cat("  p-value:  ", format.pval(object$hetero_bp$p.value, digits = 4),
        .signif_stars(object$hetero_bp$p.value), "\n")
  }
  
  cat("\nARCH-LM Test:\n")
  cat("  Statistic:", round(object$arch$statistic, 4), "\n")
  cat(lag_label, object$arch$parameter, "\n")
  cat("  p-value:  ", format.pval(object$arch$p.value, digits = 4),
      .signif_stars(object$arch$p.value), "\n")
  cat("\n")
  
  # Normality
  cat("--------------------------------------------------------------------\n")
  cat("  NORMALITY\n")
  cat("--------------------------------------------------------------------\n")
  
  cat("Jarque-Bera Test:\n")
  cat("  Statistic:", round(object$normality$statistic, 4), "\n")
  cat("  Skewness: ", round(object$normality$skewness, 4), "\n")
  cat("  Kurtosis: ", round(object$normality$kurtosis, 4), "\n")
  cat("  p-value:  ", format.pval(object$normality$p.value, digits = 4),
      .signif_stars(object$normality$p.value), "\n")
  
  if (!is.null(object$shapiro)) {
    cat("\nShapiro-Wilk Test:\n")
    cat("  Statistic:", round(object$shapiro$statistic, 4), "\n")
    cat("  p-value:  ", format.pval(object$shapiro$p.value, digits = 4),
        .signif_stars(object$shapiro$p.value), "\n")
  }
  cat("\n")
  
  # Functional Form
  if (!is.null(object$reset)) {
    cat("--------------------------------------------------------------------\n")
    cat("  FUNCTIONAL FORM\n")
    cat("--------------------------------------------------------------------\n")
    cat("RESET Test:\n")
    cat("  Statistic:", round(object$reset$statistic, 4), "\n")
    cat("  p-value:  ", format.pval(object$reset$p.value, digits = 4),
        .signif_stars(object$reset$p.value), "\n")
    cat("\n")
  }
  
  # Stability
  cat("--------------------------------------------------------------------\n")
  cat("  PARAMETER STABILITY\n")
  cat("--------------------------------------------------------------------\n")
  
  cat("CUSUM Test:\n")
  cat("  Crosses bounds:", ifelse(object$cusum$crosses_bounds, "YES ***", "NO"), "\n")
  
  cat("\nCUSUM of Squares Test:\n")
  cat("  Crosses bounds:", ifelse(object$cusumsq$crosses_bounds, "YES ***", "NO"), "\n")
  if (panel) {
    cat("\nPanels crossing: CUSUM ", length(object$cusum$panels_crossing),
        ", CUSUMSQ ", length(object$cusumsq$panels_crossing), " of ",
        object$npanels, "\nResults of each panel: $by_panel\n", sep = "")
  }
  
  cat("\n")
  cat("--------------------------------------------------------------------\n")
  cat("  SUMMARY\n")
  cat("--------------------------------------------------------------------\n")
  
  # Summary assessment
  issues <- c()
  
  if (!is.null(object$serial_corr) && isTRUE(object$serial_corr$p.value < 0.05)) {
    issues <- c(issues, "Serial correlation detected")
  }
  if (!is.null(object$hetero_bp) && isTRUE(object$hetero_bp$p.value < 0.05)) {
    issues <- c(issues, "Heteroskedasticity detected")
  }
  if (isTRUE(object$arch$p.value < 0.05)) {
    issues <- c(issues, "ARCH effects detected")
  }
  if (isTRUE(object$normality$p.value < 0.05)) {
    issues <- c(issues, "Non-normal residuals")
  }
  if (object$cusum$crosses_bounds || object$cusumsq$crosses_bounds) {
    issues <- c(issues, "Parameter instability detected")
  }
  
  if (length(issues) == 0) {
    cat("All diagnostic tests passed at 5% significance level.\n")
    cat("Model appears to be well-specified.\n")
  } else {
    cat("Potential issues detected:\n")
    for (issue in issues) {
      cat("  -", issue, "\n")
    }
  }
  
  cat("====================================================================\n")
  cat("Signif. codes: 0 '***' 0.01 '**' 0.05 '*' 0.1 '.' (reject null)\n")
  
  invisible(object)
}


#' @title Significance Stars Helper
#' @keywords internal
.signif_stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.01) return(" ***")
  if (p < 0.05) return(" **")
  if (p < 0.1) return(" *")
  return("")
}


#' @title Plot Diagnostics
#' @export
plot.ardl_diagnostics <- function(x, which = 1:4, ...) {
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' required for plotting")
  }
  
  plots <- list()
  n <- length(x$residuals)
  t <- 1:n
  # Panel models: one line per panel, against the observation number in the panel
  panel <- !is.null(x$group_ids)
  grp <- if (panel) match(x$group_ids, unique(x$group_ids)) else rep(1, n)
  if (panel) t <- ave(t, grp, FUN = seq_along)
  
  # 1. Residuals vs Time
  if (1 %in% which) {
    df1 <- data.frame(t = t, residuals = x$residuals, grp = grp)
    
    plots[[1]] <- ggplot2::ggplot(df1, ggplot2::aes(x = t, y = residuals, group = grp)) +
      ggplot2::geom_line(color = "steelblue") +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
      ggplot2::labs(title = "Residuals over Time", x = "Time", y = "Residuals") +
      ggplot2::theme_minimal()
  }
  
  # 2. Residuals vs Fitted
  if (2 %in% which) {
    df2 <- data.frame(fitted = x$fitted, residuals = x$residuals)
    
    plots[[2]] <- ggplot2::ggplot(df2, ggplot2::aes(x = fitted, y = residuals)) +
      ggplot2::geom_point(alpha = 0.6, color = "steelblue") +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
      ggplot2::geom_smooth(method = "loess", se = FALSE, color = "orange") +
      ggplot2::labs(title = "Residuals vs Fitted", x = "Fitted Values", y = "Residuals") +
      ggplot2::theme_minimal()
  }
  
  # 3. Q-Q Plot
  if (3 %in% which) {
    # Panel models: residuals standardised within panels
    df3 <- data.frame(residuals = if (panel) {
      ave(x$residuals, grp, FUN = function(e) (e - mean(e)) / sd(e))
    } else {
      x$residuals
    })
    
    plots[[3]] <- ggplot2::ggplot(df3, ggplot2::aes(sample = residuals)) +
      ggplot2::stat_qq(color = "steelblue") +
      ggplot2::stat_qq_line(color = "red") +
      ggplot2::labs(title = "Normal Q-Q Plot", x = "Theoretical Quantiles", y = "Sample Quantiles") +
      ggplot2::theme_minimal()
  }
  
  # 4. CUSUM Plot
  if (4 %in% which) {
    df4 <- data.frame(
      t = t,
      grp = grp,
      cusum = x$cusum$cusum,
      upper = x$cusum$upper_bound,
      lower = x$cusum$lower_bound
    )
    
    plots[[4]] <- ggplot2::ggplot(df4, ggplot2::aes(x = t, group = grp)) +
      ggplot2::geom_line(ggplot2::aes(y = cusum), color = "steelblue", linewidth = 1) +
      ggplot2::geom_line(ggplot2::aes(y = upper), color = "red", linetype = "dashed") +
      ggplot2::geom_line(ggplot2::aes(y = lower), color = "red", linetype = "dashed") +
      ggplot2::labs(title = "CUSUM Test", x = "Time", y = "CUSUM") +
      ggplot2::theme_minimal()
  }
  
  # Arrange plots
  if (requireNamespace("gridExtra", quietly = TRUE) && length(plots) > 1) {
    gridExtra::grid.arrange(grobs = plots, ncol = 2)
  } else {
    for (p in plots) {
      print(p)
    }
  }
  
  invisible(plots)
}
