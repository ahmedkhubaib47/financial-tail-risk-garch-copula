# Multi-horizon (e.g. 10-day) portfolio VaR/ES by direct path
# simulation of the AR-GARCH-copula model, contrasted with the
# square-root-of-time scaling rule.
#
# Why the two differ, in general:
#   * Square-root-of-time is exact only for i.i.d. normal returns with
#     constant volatility (and zero drift adjustment). 
#   * GARCH volatility mean-reverts (or, at persistence near 1, barely
#     does): if current volatility is above its unconditional level,
#     later days in the horizon are expected to be calmer than day 1,
#     so direct simulation gives less than sqrt(h) x 1-day VaR; the
#     reverse holds when current volatility is unusually low.
#   * Fat-tailed innovations aggregate towards normality (central limit
#     effect), so the 99% quantile grows more slowly than sqrt(h)
#     relative to a fat-tailed 1-day VaR; tail dependence between the
#     assets similarly dilutes over the horizon unless dependence is
#     itself persistent.
#   * Drift compounds linearly in h while volatility grows like
#     sqrt(h); scaling a VaR that already nets off one day of drift
#     misstates this, usually by a small amount at 10 days.
#   * Log returns are additive over time, so the h-day portfolio log
#     return here is the sum of daily simulated portfolio log returns
#     (weights rebalanced daily to 50/50). This is the standard
#     convention for this comparison; a buy-and-hold portfolio would
#     need simple returns and drifting weights.
#
# Path simulation is vectorised across paths: each step draws copula
# uniforms for all paths at once, maps them through the scaled-t
# marginals, applies each asset's AR mean (using simulated lags) and
# GARCH volatility recursion.

#' Assemble a path-simulation model from fitted components
#'
#' @param history last observed returns per asset (list of two numeric
#'   vectors, chronological), used to initialise AR lags.
make_path_model <- function(ar_fits, garch_fits, marginals, copula_fit,
                            history) {
  assets <- lapply(1:2, function(j) {
    list(coef = ar_fits[[j]]$coefficients,
         omega = garch_fits[[j]]$omega,
         alpha = garch_fits[[j]]$alpha,
         beta = garch_fits[[j]]$beta,
         sigma2_start = garch_fits[[j]]$sigma2_forecast,
         marginal = marginals[[j]]$student_t,
         history = history[[j]])
  })
  list(assets = assets,
       copula = list(family = copula_fit$family, rho = copula_fit$rho,
                     nu = copula_fit$nu))
}

#' Simulate cumulative portfolio log returns over a horizon
#'
#' @return matrix with one row per path and one column per horizon day:
#'   entry [i, h] is the cumulative h-day portfolio log return (%) of
#'   path i. Column 1 is the one-day return, so 1-day and h-day VaR
#'   from the same paths are directly comparable.
simulate_portfolio_paths <- function(n_paths, horizon, model,
                                     weights = c(0.5, 0.5),
                                     seed = 20261215L) {
  stopifnot(n_paths >= 1000L, horizon >= 1L,
            abs(sum(weights) - 1) < 1e-8)
  set.seed(seed)
  # Per-asset state: lag matrix (most recent return in column 1) and
  # next-day conditional variance for every path.
  state <- lapply(model$assets, function(asset) {
    p <- length(asset$coef) - 1L
    lags <- NULL
    if (p > 0L) {
      recent <- tail(asset$history, p)
      stopifnot(length(recent) == p)
      lags <- matrix(rep(rev(recent), each = n_paths), nrow = n_paths)
    }
    list(lags = lags, sigma2 = rep(asset$sigma2_start, n_paths))
  })

  cumulative <- matrix(NA_real_, n_paths, horizon)
  running <- numeric(n_paths)
  for (h in seq_len(horizon)) {
    u <- simulate_copula(n_paths, model$copula$family, model$copula$rho,
                         nu = if (is.finite(model$copula$nu)) {
                           model$copula$nu
                         } else {
                           8
                         })
    port_return <- numeric(n_paths)
    for (j in 1:2) {
      asset <- model$assets[[j]]
      st <- state[[j]]
      z <- qpit_t(u[, j], asset$marginal)
      mu <- rep(asset$coef[1L], n_paths)
      p <- length(asset$coef) - 1L
      if (p > 0L) mu <- mu + as.numeric(st$lags %*% asset$coef[-1L])
      eps <- sqrt(st$sigma2) * z
      r <- mu + eps
      port_return <- port_return + weights[j] * r
      # Update state for the next step.
      st$sigma2 <- asset$omega + asset$alpha * eps^2 +
        asset$beta * st$sigma2
      if (p > 0L) {
        st$lags <- if (p == 1L) matrix(r, ncol = 1L)
                   else cbind(r, st$lags[, seq_len(p - 1L), drop = FALSE])
      }
      state[[j]] <- st
    }
    running <- running + port_return
    cumulative[, h] <- running
  }
  colnames(cumulative) <- paste0("day_", seq_len(horizon))
  cumulative
}

#' VaR/ES at selected horizons from simulated cumulative returns
horizon_var_es <- function(cumulative, horizons = c(1L, 2L, 5L, 10L, 20L),
                           levels = c(0.95, 0.99)) {
  horizons <- horizons[horizons <= ncol(cumulative)]
  do.call(rbind, lapply(horizons, function(h) {
    ve <- var_es(cumulative[, h], levels)
    data.frame(horizon = h, ve)
  }))
}

#' Square-root-of-time scaled VaR/ES from one-day figures
#'
#' The Basel-style rule of thumb: VaR_h = sqrt(h) * VaR_1. Reported
#' only as the benchmark the direct simulation is compared against;
#' see the file header for why it is not exact under GARCH dynamics
#' and fat-tailed, tail-dependent innovations.
sqrt_time_scale <- function(one_day, horizons) {
  do.call(rbind, lapply(horizons, function(h) {
    data.frame(horizon = h, level = one_day$level,
               VaR = sqrt(h) * one_day$VaR,
               ES = sqrt(h) * one_day$ES)
  }))
}
