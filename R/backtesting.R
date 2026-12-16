# Out-of-sample VaR backtesting: rolling one-day-ahead forecasts from the
# AR-GARCH-copula model, plus the standard exception-based tests
# (Kupiec unconditional coverage, Christoffersen independence and
# conditional coverage, Basel traffic-light zones).
#
# Forecast scheme (documented, deliberately not a full daily refit):
#   * Expanding estimation window, starting with `initial_window` returns.
#   * All parameters (AR order/coefficients, GARCH(1,1)-t, scaled-t
#     marginals, copula family chosen by AIC) are re-estimated every
#     `refit_every` trading days (default 20, roughly monthly).
#   * Between refits parameters are held fixed, but the conditional mean
#     and GARCH volatility forecasts are updated daily with realised
#     returns, so the VaR forecast still reacts to volatility clustering
#     within each block.
#   * VaR at each date is the empirical quantile of `n_sim` simulated
#     next-day portfolio returns. Common random numbers (the same base
#     normal/chi-square draws at every refit) keep Monte Carlo noise from
#     masquerading as day-to-day VaR movement.

#' Kupiec (1995) unconditional-coverage likelihood-ratio test
#'
#' @param n number of forecasts, x number of exceptions,
#'   p nominal exception probability (e.g. 0.01 for 99% VaR).
kupiec_test <- function(n, x, p) {
  stopifnot(n > 0, x >= 0, x <= n, p > 0, p < 1)
  phat <- x / n
  # 0 * log(0) terms are 0 by continuity.
  ll_null <- (n - x) * log(1 - p) + if (x > 0) x * log(p) else 0
  ll_alt <- (if (x < n) (n - x) * log(1 - phat) else 0) +
    if (x > 0) x * log(phat) else 0
  lr <- -2 * (ll_null - ll_alt)
  list(n = n, exceptions = x, p = p, expected = n * p,
       observed_rate = phat, statistic = lr,
       p_value = pchisq(lr, df = 1, lower.tail = FALSE))
}

#' Christoffersen (1998) independence test from an exception indicator
#'
#' Tests whether exceptions cluster (first-order Markov alternative)
#' against independence. Returns NA statistics if there are no
#' exceptions or no non-exceptions to transition from.
christoffersen_independence <- function(exceptions) {
  exceptions <- as.integer(exceptions)
  stopifnot(length(exceptions) >= 2, all(exceptions %in% c(0L, 1L)))
  prev <- exceptions[-length(exceptions)]
  curr <- exceptions[-1L]
  n00 <- sum(prev == 0L & curr == 0L)
  n01 <- sum(prev == 0L & curr == 1L)
  n10 <- sum(prev == 1L & curr == 0L)
  n11 <- sum(prev == 1L & curr == 1L)
  out <- list(n00 = n00, n01 = n01, n10 = n10, n11 = n11,
              statistic = NA_real_, p_value = NA_real_)
  if ((n00 + n01) == 0 || (n10 + n11) == 0) return(out)
  pi01 <- n01 / (n00 + n01)
  pi11 <- n11 / (n10 + n11)
  pi <- (n01 + n11) / (n00 + n01 + n10 + n11)
  term <- function(count, prob) if (count > 0) count * log(prob) else 0
  ll_null <- term(n00 + n10, 1 - pi) + term(n01 + n11, pi)
  ll_alt <- term(n00, 1 - pi01) + term(n01, pi01) +
    term(n10, 1 - pi11) + term(n11, pi11)
  out$pi01 <- pi01
  out$pi11 <- pi11
  out$statistic <- -2 * (ll_null - ll_alt)
  out$p_value <- pchisq(out$statistic, df = 1, lower.tail = FALSE)
  out
}

#' Christoffersen conditional-coverage test (Kupiec + independence, df = 2)
christoffersen_cc <- function(exceptions, p) {
  kup <- kupiec_test(length(exceptions), sum(exceptions), p)
  ind <- christoffersen_independence(exceptions)
  lr <- kup$statistic + ind$statistic
  list(kupiec = kup, independence = ind, statistic = lr,
       p_value = if (is.finite(lr)) pchisq(lr, df = 2, lower.tail = FALSE)
                 else NA_real_)
}

#' Basel traffic-light zone for a VaR backtest
#'
#' The Basel framework defines green/yellow/red zones for 250 forecasts
#' at 99% (green 0-4 exceptions, yellow 5-9, red 10+). Those cut-offs
#' correspond to cumulative binomial probabilities of roughly 95% and
#' 99.99%; this function applies the same cumulative-probability rule at
#' any sample size and level, which reproduces the Basel table exactly
#' at n = 250, p = 0.01.
traffic_light <- function(n, x, p = 0.01) {
  cum_prob <- pbinom(x, size = n, prob = p)
  zone <- if (cum_prob < 0.95) "green" else if (cum_prob < 0.9999) "yellow"
          else "red"
  list(zone = zone, cumulative_probability = cum_prob, n = n,
       exceptions = x, p = p)
}

#' Fit the full AR-GARCH-marginal-copula model on one estimation window
#'
#' Mirrors scripts/run_analysis.R exactly (AR order by AIC, GARCH
#' innovation distribution by AIC, scaled-t marginals, copula family by
#' AIC) so the backtest evaluates the same model whose in-sample fit is
#' reported in results/summary.md.
fit_portfolio_model <- function(asset1, asset2, start = NULL) {
  ar_fits <- list(select_ar(asset1, p_max = 5L),
                  select_ar(asset2, p_max = 5L))
  # Both innovation distributions are fitted (AIC selection, as in the
  # main analysis); `start` optionally warm-starts each from a previous
  # fit of the same distribution, for rolling-refit speed.
  garch_by_dist <- lapply(seq_len(2L), function(j) {
    list(
      norm = fit_garch11(ar_fits[[j]]$residuals, "norm",
                         start = if (is.null(start)) NULL
                                 else start[[j]]$norm),
      t = fit_garch11(ar_fits[[j]]$residuals, "t",
                      start = if (is.null(start)) NULL
                              else start[[j]]$t)
    )
  })
  garch_fits <- lapply(garch_by_dist, function(g) {
    if (g$t$aic < g$norm$aic) g$t else g$norm
  })
  n_common <- min(length(garch_fits[[1L]]$std_resid),
                  length(garch_fits[[2L]]$std_resid))
  z1 <- tail(garch_fits[[1L]]$std_resid, n_common)
  z2 <- tail(garch_fits[[2L]]$std_resid, n_common)
  marginals <- list(fit_marginal(z1), fit_marginal(z2))
  u1 <- pit_t(z1, marginals[[1L]]$student_t)
  u2 <- pit_t(z2, marginals[[2L]]$student_t)
  cop_gauss <- fit_gaussian_copula(u1, u2)
  cop_t <- fit_t_copula(u1, u2)
  copula_fit <- if (cop_t$aic < cop_gauss$aic) cop_t else cop_gauss
  list(ar_fits = ar_fits, garch_fits = garch_fits,
       garch_by_dist = garch_by_dist, marginals = marginals,
       copula_fit = copula_fit)
}

# Standardised-residual draws from a fitted copula + marginals, using
# pre-drawn base variates (common random numbers across refits).
.copula_z_draws <- function(base, copula_fit, marginals) {
  rho <- copula_fit$rho
  x1 <- base$e1
  x2 <- rho * base$e1 + sqrt(1 - rho^2) * base$e2
  if (copula_fit$family == "student_t") {
    nu <- copula_fit$nu
    w <- sqrt(qchisq(base$u_chi, df = nu) / nu)
    u <- cbind(pt(x1 / w, df = nu), pt(x2 / w, df = nu))
  } else {
    u <- cbind(pnorm(x1), pnorm(x2))
  }
  cbind(qpit_t(u[, 1L], marginals[[1L]]$student_t),
        qpit_t(u[, 2L], marginals[[2L]]$student_t))
}

#' Rolling one-day-ahead VaR forecasts and exceptions
#'
#' @param returns data.frame(date, asset1, asset2) of percentage log
#'   returns in chronological order.
#' @return list(forecasts = data.frame with one row per forecast day,
#'   refits = data.frame logging each re-estimation).
rolling_var_backtest <- function(returns, initial_window = 750L,
                                 refit_every = 20L,
                                 levels = c(0.95, 0.99),
                                 weights = c(0.5, 0.5),
                                 n_sim = 50000L, seed = 20261215L) {
  n <- nrow(returns)
  stopifnot(initial_window >= 250L, initial_window < n,
            identical(levels, c(0.95, 0.99)),
            abs(sum(weights) - 1) < 1e-8)
  r <- cbind(returns$asset1, returns$asset2)

  set.seed(seed)
  base <- list(e1 = rnorm(n_sim), e2 = rnorm(n_sim),
               u_chi = runif(n_sim))

  forecast_idx <- (initial_window + 1L):n
  out <- data.frame(
    date = returns$date[forecast_idx],
    asset1_return = r[forecast_idx, 1L],
    asset2_return = r[forecast_idx, 2L],
    portfolio_return = as.numeric(r[forecast_idx, , drop = FALSE] %*% weights),
    sigma1 = NA_real_, sigma2 = NA_real_,
    var_95 = NA_real_, var_99 = NA_real_,
    es_95 = NA_real_, es_99 = NA_real_,
    refit_id = NA_integer_
  )
  refit_rows <- list()
  model <- NULL
  z_draws <- NULL
  sigma2_next <- c(NA_real_, NA_real_)
  refit_id <- 0L

  for (i in seq_along(forecast_idx)) {
    t <- forecast_idx[i]
    # Refit at the start of each block, using data up to day t - 1 only.
    if ((i - 1L) %% refit_every == 0L) {
      refit_id <- refit_id + 1L
      window <- seq_len(t - 1L)
      model <- fit_portfolio_model(
        r[window, 1L], r[window, 2L],
        start = if (is.null(model)) NULL else model$garch_by_dist)
      z_draws <- .copula_z_draws(base, model$copula_fit, model$marginals)
      sigma2_next <- vapply(model$garch_fits,
                            function(g) g$sigma2_forecast, numeric(1))
      refit_rows[[refit_id]] <- data.frame(
        refit_id = refit_id,
        estimation_end = returns$date[t - 1L],
        window_size = t - 1L,
        ar_order_1 = model$ar_fits[[1L]]$order,
        ar_order_2 = model$ar_fits[[2L]]$order,
        persistence_1 = model$garch_fits[[1L]]$alpha +
          model$garch_fits[[1L]]$beta,
        persistence_2 = model$garch_fits[[2L]]$alpha +
          model$garch_fits[[2L]]$beta,
        copula = model$copula_fit$family,
        copula_rho = model$copula_fit$rho,
        copula_nu = model$copula_fit$nu
      )
    }

    # Conditional mean forecasts from AR coefficients and realised lags.
    mu <- numeric(2L)
    for (j in 1:2) {
      coef <- model$ar_fits[[j]]$coefficients
      mu[j] <- coef[1L]
      p <- length(coef) - 1L
      if (p > 0L) mu[j] <- mu[j] + sum(coef[-1L] * r[t - seq_len(p), j])
    }
    sigma <- sqrt(sigma2_next)
    port_draws <- sum(weights * mu) +
      weights[1L] * sigma[1L] * z_draws[, 1L] +
      weights[2L] * sigma[2L] * z_draws[, 2L]
    sorted <- sort(port_draws)
    # Empirical quantiles/ES from the sorted draws (type-7 equivalent
    # index is immaterial at n_sim = 50,000).
    q_at <- function(level) {
      k <- max(1L, floor((1 - level) * n_sim))
      c(var = -sorted[k], es = -mean(sorted[seq_len(k)]))
    }
    v95 <- q_at(levels[1L]); v99 <- q_at(levels[2L])
    out$sigma1[i] <- sigma[1L]; out$sigma2[i] <- sigma[2L]
    out$var_95[i] <- v95[["var"]]; out$es_95[i] <- v95[["es"]]
    out$var_99[i] <- v99[["var"]]; out$es_99[i] <- v99[["es"]]
    out$refit_id[i] <- refit_id

    # Daily volatility updating with today's realised residuals.
    eps <- r[t, ] - mu
    for (j in 1:2) {
      g <- model$garch_fits[[j]]
      sigma2_next[j] <- g$omega + g$alpha * eps[j]^2 +
        g$beta * sigma2_next[j]
    }
  }

  out$exception_95 <- out$portfolio_return < -out$var_95
  out$exception_99 <- out$portfolio_return < -out$var_99
  list(forecasts = out,
       refits = do.call(rbind, refit_rows),
       initial_window = initial_window, refit_every = refit_every,
       n_sim = n_sim)
}

#' Exception clustering summary for one VaR level
exception_clustering <- function(dates, exceptions) {
  idx <- which(exceptions)
  if (length(idx) == 0L) {
    return(list(count = 0L, max_run = 0L, within_5_days = 0L,
                mean_gap = NA_real_, dates = dates[idx]))
  }
  runs <- rle(exceptions)
  gaps <- diff(idx)
  list(count = length(idx),
       max_run = max(runs$lengths[runs$values]),
       # Exceptions arriving within a trading week of the previous one.
       within_5_days = sum(gaps <= 5L),
       mean_gap = if (length(gaps)) mean(gaps) else NA_real_,
       dates = dates[idx])
}
