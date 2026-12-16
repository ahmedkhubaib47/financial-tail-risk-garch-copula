# Stress-period subsample analysis: realised volatility, dependence and
# tail behaviour in named windows (2020 COVID crash, 2022 bear market)
# against full-sample estimates, and the concentration of backtest VaR
# exceptions in those windows.
#
# Definitions, chosen to be transparent about what is re-estimated and
# what is held fixed:
#   * Realised volatility: sample standard deviation of daily
#     percentage log returns in the window, annualised by sqrt(252).
#   * Return correlation: Pearson correlation of raw returns in the
#     window (mixes volatility and dependence).
#   * Standardised-residual correlation: Pearson correlation of the
#     full-sample GARCH-filtered residuals restricted to the window
#     (dependence after volatility filtering; the filter itself is the
#     full-sample fit, so this is a diagnostic, not a re-estimation).
#   * Empirical tail dependence chi(u) = P(U2 > u | U1 > u) on
#     full-sample parametric PIT values restricted to the window, at
#     u = 0.95 and 0.975, plus the joint lower-tail rate
#     P(U1 < 0.05, U2 < 0.05). chi(u) at finite u is a diagnostic; the
#     limiting tail-dependence coefficient is only identified through
#     a model such as the t copula.
#   * Subsample t-copula fit on within-window empirical PIT values.
#     Windows hold roughly 250 observations, so rho is informative but
#     nu (and hence implied tail dependence) is imprecisely estimated;
#     the analysis script reports it with that caveat.

#' Empirical upper-tail dependence diagnostic chi(u)
empirical_chi <- function(u, v, level = 0.95) {
  exceed <- u > level
  if (sum(exceed) == 0L) return(NA_real_)
  mean(v[exceed] > level)
}

#' Summary statistics for one subsample window
#'
#' @param idx logical/index vector selecting the window, applied to
#'   returns (data.frame date, asset1, asset2), standardised residuals
#'   z (n x 2, aligned with returns) and PIT values u (n x 2, aligned).
subsample_stats <- function(returns, z, u, idx, weights = c(0.5, 0.5)) {
  r1 <- returns$asset1[idx]; r2 <- returns$asset2[idx]
  port <- weights[1L] * r1 + weights[2L] * r2
  z1 <- z[idx, 1L]; z2 <- z[idx, 2L]
  u1 <- u[idx, 1L]; u2 <- u[idx, 2L]
  # Subsample t copula on within-window empirical PIT.
  cop <- tryCatch(
    fit_t_copula(pit_empirical(z1), pit_empirical(z2)),
    error = function(e) NULL)
  worst <- which.min(port)
  list(
    n = length(port),
    start = min(returns$date[idx]), end = max(returns$date[idx]),
    ann_vol_1 = sd(r1) * sqrt(252), ann_vol_2 = sd(r2) * sqrt(252),
    ann_vol_port = sd(port) * sqrt(252),
    daily_sd_port = sd(port),
    mean_port = mean(port),
    cum_return_port = sum(port),
    cor_returns = cor(r1, r2),
    cor_std_resid = cor(z1, z2),
    chi_95 = empirical_chi(u1, u2, 0.95),
    chi_975 = empirical_chi(u1, u2, 0.975),
    joint_lower_5pct = mean(u1 < 0.05 & u2 < 0.05),
    copula_rho = if (is.null(cop)) NA_real_ else cop$rho,
    copula_nu = if (is.null(cop)) NA_real_ else cop$nu,
    copula_tail_dep = if (is.null(cop)) NA_real_ else cop$tail_dep_lower,
    worst_day = returns$date[idx][worst],
    worst_port_return = port[worst]
  )
}

#' Backtest exception rates inside vs outside named windows
#'
#' @param forecasts data.frame from rolling_var_backtest() with
#'   exception_95 / exception_99 columns.
#' @param windows named list of c(start, end) Date pairs (inclusive).
exception_rates_by_window <- function(forecasts, windows) {
  rows <- lapply(names(windows), function(name) {
    w <- windows[[name]]
    inside <- forecasts$date >= w[1L] & forecasts$date <= w[2L]
    data.frame(
      window = name,
      n_inside = sum(inside),
      exceptions_95 = sum(forecasts$exception_95[inside]),
      rate_95 = mean(forecasts$exception_95[inside]),
      exceptions_99 = sum(forecasts$exception_99[inside]),
      rate_99 = mean(forecasts$exception_99[inside]),
      stringsAsFactors = FALSE
    )
  })
  outside <- Reduce(`&`, lapply(windows, function(w) {
    forecasts$date < w[1L] | forecasts$date > w[2L]
  }))
  rows[[length(rows) + 1L]] <- data.frame(
    window = "All other backtest days",
    n_inside = sum(outside),
    exceptions_95 = sum(forecasts$exception_95[outside]),
    rate_95 = mean(forecasts$exception_95[outside]),
    exceptions_99 = sum(forecasts$exception_99[outside]),
    rate_99 = mean(forecasts$exception_99[outside]),
    stringsAsFactors = FALSE
  )
  do.call(rbind, rows)
}
