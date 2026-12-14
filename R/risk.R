# Portfolio Value at Risk / Expected Shortfall from the fitted
# AR-GARCH-copula model, plus bootstrap confidence intervals.

#' VaR and ES (as positive loss numbers, in return percent) from a sample
#' of portfolio returns
var_es <- function(portfolio_returns, levels = c(0.95, 0.99)) {
  do.call(rbind, lapply(levels, function(level) {
    q <- quantile(portfolio_returns, probs = 1 - level, names = FALSE)
    data.frame(level = level, VaR = -q,
               ES = -mean(portfolio_returns[portfolio_returns <= q]))
  }))
}

#' Simulate next-day joint returns from the fitted model
#'
#' Draws copula uniforms, maps them through each asset's fitted scaled-t
#' marginal for standardised residuals, then rescales by the GARCH
#' one-step-ahead volatility forecast and adds the AR mean forecast.
simulate_next_day <- function(n_sim, copula_fit, marginals, garch_fits,
                              mean_forecasts) {
  u <- simulate_copula(n_sim, copula_fit$family, copula_fit$rho,
                       nu = if (is.finite(copula_fit$nu)) copula_fit$nu else 8)
  z1 <- qpit_t(u[, 1L], marginals[[1L]]$student_t)
  z2 <- qpit_t(u[, 2L], marginals[[2L]]$student_t)
  cbind(
    asset1 = mean_forecasts[1L] + sqrt(garch_fits[[1L]]$sigma2_forecast) * z1,
    asset2 = mean_forecasts[2L] + sqrt(garch_fits[[2L]]$sigma2_forecast) * z2
  )
}

#' Bootstrap confidence intervals for VaR/ES of a return sample
#'
#' Nonparametric bootstrap over the supplied returns. Applied to simulated
#' next-day returns this measures Monte Carlo uncertainty; applied to
#' historical portfolio returns it measures sampling uncertainty of the
#' historical (unconditional) estimator. The caller labels which.
bootstrap_var_es <- function(portfolio_returns, levels = c(0.95, 0.99),
                             B = 2000L, seed = 20261214L) {
  set.seed(seed)
  n <- length(portfolio_returns)
  stats <- replicate(B, {
    idx <- sample.int(n, n, replace = TRUE)
    ve <- var_es(portfolio_returns[idx], levels)
    c(ve$VaR, ve$ES)
  })
  point <- var_es(portfolio_returns, levels)
  ci <- apply(stats, 1L, quantile, probs = c(0.025, 0.975), names = FALSE)
  data.frame(level = rep(levels, 2L),
             measure = rep(c("VaR", "ES"), each = length(levels)),
             estimate = c(point$VaR, point$ES),
             ci_lower = ci[1L, ], ci_upper = ci[2L, ])
}
