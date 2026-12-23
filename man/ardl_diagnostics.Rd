\name{ardl_diagnostics}
\alias{ardl_diagnostics}
\alias{summary.ardl_diagnostics}
\alias{plot.ardl_diagnostics}
\title{ARDL Model Diagnostics}
\description{
Comprehensive diagnostic tests for ARDL models.
}
\usage{
ardl_diagnostics(model, lags = 4, arch_lags = 4)

\method{summary}{ardl_diagnostics}(object, ...)

\method{plot}{ardl_diagnostics}(x, which = 1:4, ...)
}
\arguments{
  \item{model}{An estimated model object (panel_ardl, boot_ardl, qnardl, or fourier_ardl)}
  \item{lags}{Integer. Number of lags for serial correlation tests (default: 4)}
  \item{arch_lags}{Integer. Number of lags for ARCH test (default: 4)}
  \item{object, x}{An object of class "ardl_diagnostics"}
  \item{which}{Integer vector. Which plots to display (1:4)}
  \item{...}{Additional arguments}
}
\details{
This function performs a battery of diagnostic tests:
\itemize{
  \item \strong{Serial Correlation}: Breusch-Godfrey LM test and Ljung-Box test

  \item \strong{Heteroskedasticity}: Breusch-Pagan and ARCH tests
  \item \strong{Normality}: Jarque-Bera and Shapiro-Wilk tests
  \item \strong{Functional Form}: RESET test
  \item \strong{Stability}: CUSUM and CUSUMSQ tests
}

\strong{Panel models.} For a \code{panel_ardl} fit every test is computed
panel by panel, so no lag and no cumulative sum crosses from one panel into
the next, and each panel has its own residual variance. The panel results are
then combined under independence across panels:
\itemize{
  \item Breusch-Godfrey and ARCH: F version of the auxiliary regression in
    each panel (the Breusch-Godfrey regression includes the regressors of the
    panel's equation); each p-value is converted to a chi-squared value with
    \code{lags} (or \code{arch_lags}) degrees of freedom and the values are
    summed.
  \item Ljung-Box, Breusch-Pagan and Jarque-Bera: sum of the panel
    statistics, with the sum of their degrees of freedom.
  \item Shapiro-Wilk: Fisher's combination, -2 times the sum of the log
    p-values, chi-squared with two degrees of freedom per panel.
  \item CUSUM and CUSUMSQ: each panel's path is divided by the square root of
    its length; the bound uses the level 1 - 0.95^(1/N) in each of the N
    panels, so that the level over all panels is 5\%.
}
The combination is a package choice. The p-values of the single panels are in
\code{by_panel}. The tests assume no cross-sectional dependence. Panels that
are too short for a test are left out of it, with a warning. The approximations
are poor when a panel has few observations relative to its regressors and
\code{lags}; choose a small \code{lags} there.
}
\value{
An object of class "ardl_diagnostics" containing:
\item{serial_corr}{Breusch-Godfrey test results}
\item{ljung_box}{Ljung-Box test results}
\item{hetero_bp}{Breusch-Pagan test results}
\item{arch}{ARCH-LM test results}
\item{normality}{Jarque-Bera test results}
\item{shapiro}{Shapiro-Wilk test results}
\item{reset}{RESET test results}
\item{cusum}{CUSUM test results}
\item{cusumsq}{CUSUM of squares test results}
\item{residuals}{Model residuals}
For a \code{panel_ardl} fit also:
\item{group_ids}{Panel identifier of each residual}
\item{npanels}{Number of panels}
\item{by_panel}{Data frame with the number of observations and the p-values of
  each panel (\code{NA} where a panel is too short for a test)}
}
\examples{
\donttest{
# Estimate a model
data <- generate_ts_data(n = 100)
model <- fourier_ardl(gdp ~ investment, data = data)

# Run diagnostics
diag <- ardl_diagnostics(model)
summary(diag)
plot(diag)
}
}
\seealso{
\code{\link{fourier_ardl}}, \code{\link{boot_ardl}}
}
\keyword{regression}
\keyword{ts}
