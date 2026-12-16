# AR mean filtering and GARCH(1,1) estimation by maximum likelihood.
#
# The GARCH estimator is implemented directly (no rugarch dependency) so that
# every step of the likelihood is visible and testable. Two innovation
# distributions are supported: normal, and Student-t standardised to unit
# variance. Estimation is a two-step procedure used throughout the project:
# an AR(p) model is selected by AIC for the conditional mean, then a
# GARCH(1,1) model is fitted to the AR residuals.

#' Select AR order by AIC on a common estimation sample
#'
#' Fits AR(0)..AR(p_max) by OLS on the same observations (so AIC values are
#' comparable) and returns the selected order, coefficients, residuals over
#' the full sample, and the one-step-ahead mean forecast.
select_ar <- function(x, p_max = 5L) {
  n <- length(x)
  stopifnot(n > p_max + 20L)
  # Common sample: observations p_max+1..n for every candidate order.
  y <- x[(p_max + 1L):n]
  lag_mat <- sapply(seq_len(p_max), function(k) x[(p_max + 1L - k):(n - k)])
  colnames(lag_mat) <- paste0("lag", seq_len(p_max))
  n_eff <- length(y)

  aic <- numeric(p_max + 1L)
  fits <- vector("list", p_max + 1L)
  for (p in 0:p_max) {
    X <- if (p == 0L) matrix(1, n_eff, 1L) else cbind(1, lag_mat[, seq_len(p), drop = FALSE])
    fit <- lm.fit(X, y)
    rss <- sum(fit$residuals^2)
    aic[p + 1L] <- n_eff * log(rss / n_eff) + 2 * (p + 2L)  # coefs + variance
    fits[[p + 1L]] <- fit
  }
  p_best <- which.min(aic) - 1L
  coef_best <- fits[[p_best + 1L]]$coefficients
  names(coef_best) <- c("intercept", if (p_best > 0L) paste0("ar", seq_len(p_best)))

  # Residuals over the full sample (first p_best use available lags only via
  # the intercept; they are dropped by callers that need a clean series).
  fitted <- rep(coef_best[1L], n)
  if (p_best > 0L) {
    for (k in seq_len(p_best)) {
      fitted[(k + 1L):n] <- fitted[(k + 1L):n] + coef_best[k + 1L] * x[1L:(n - k)]
    }
  }
  resid <- x - fitted
  if (p_best > 0L) resid[seq_len(p_best)] <- NA_real_

  # One-step-ahead conditional mean forecast.
  mean_forecast <- coef_best[1L]
  if (p_best > 0L) {
    mean_forecast <- mean_forecast +
      sum(coef_best[-1L] * x[n:(n - p_best + 1L)])
  }

  list(order = p_best, coefficients = coef_best, aic = aic,
       residuals = resid, mean_forecast = unname(mean_forecast))
}

#' GARCH(1,1) conditional variance recursion
#'
#' sigma2[t] = omega + alpha * eps[t-1]^2 + beta * sigma2[t-1], with
#' sigma2[1] = sigma2_init. Evaluated with stats::filter()'s recursive
#' (C-implemented) filter, which computes exactly this linear recursion;
#' a test in tests/test_extended.R checks it against the explicit loop.
#' This matters for speed: the rolling VaR backtest refits the model
#' roughly monthly over seven years of forecasts.
garch11_variance <- function(eps, omega, alpha, beta, sigma2_init = var(eps)) {
  n <- length(eps)
  if (n == 1L) return(sigma2_init)
  x <- c(sigma2_init, omega + alpha * eps[-n]^2)
  as.numeric(stats::filter(x, filter = beta, method = "recursive",
                           init = 0))
}

# Negative log-likelihood on an unconstrained parameterisation.
# theta = (log omega, logit persistence share, logit alpha share, log(nu-2))
# persistence = alpha + beta is constrained below 0.999 for stationarity.
garch11_nll <- function(theta, eps, dist) {
  omega <- exp(theta[1L])
  persistence <- 0.999 * plogis(theta[2L])
  alpha <- persistence * plogis(theta[3L])
  beta <- persistence - alpha
  sigma2 <- garch11_variance(eps, omega, alpha, beta)
  if (any(!is.finite(sigma2)) || any(sigma2 <= 0)) return(1e10)
  if (dist == "norm") {
    ll <- -0.5 * (log(2 * pi) + log(sigma2) + eps^2 / sigma2)
  } else {
    nu <- 2 + exp(theta[4L])
    ll <- lgamma((nu + 1) / 2) - lgamma(nu / 2) -
      0.5 * log(pi * (nu - 2) * sigma2) -
      ((nu + 1) / 2) * log1p(eps^2 / ((nu - 2) * sigma2))
  }
  -sum(ll)
}

#' Fit GARCH(1,1) by maximum likelihood
#'
#' @param eps zero-mean residual series (e.g. from select_ar()).
#' @param dist "norm" or "t" (Student-t innovations, unit variance).
#' @param start optional warm start, a list with omega/alpha/beta (and
#'   nu for dist = "t"), e.g. the previous fit in a rolling backtest.
#'   The estimator is unchanged; only the optimiser's starting point
#'   moves, which matters when refitting on overlapping windows.
fit_garch11 <- function(eps, dist = c("norm", "t"), start = NULL) {
  dist <- match.arg(dist)
  eps <- eps[is.finite(eps)]
  v <- var(eps)
  if (!is.null(start)) {
    persistence <- min(max(start$alpha + start$beta, 0.01), 0.998)
    alpha_share <- min(max(start$alpha / persistence, 0.001), 0.999)
    theta0 <- c(log(max(start$omega, 1e-8)),
                qlogis(persistence / 0.999), qlogis(alpha_share))
    if (dist == "t") {
      nu0 <- if (is.finite(start$nu)) max(start$nu, 2.1) else 8
      theta0 <- c(theta0, log(nu0 - 2))
    }
  } else {
    # Starting values: persistence 0.95, alpha 0.08, nu 8.
    theta0 <- c(log(0.05 * v), qlogis(0.95 / 0.999), qlogis(0.08 / 0.95))
    if (dist == "t") theta0 <- c(theta0, log(6))
  }
  opt <- optim(theta0, garch11_nll, eps = eps, dist = dist,
               method = "BFGS", control = list(maxit = 500L, reltol = 1e-10))
  theta <- opt$par
  omega <- exp(theta[1L])
  persistence <- 0.999 * plogis(theta[2L])
  alpha <- persistence * plogis(theta[3L])
  beta <- persistence - alpha
  sigma2 <- garch11_variance(eps, omega, alpha, beta)
  k <- length(theta)
  list(dist = dist, omega = omega, alpha = alpha, beta = beta,
       nu = if (dist == "t") 2 + exp(theta[4L]) else Inf,
       loglik = -opt$value, aic = 2 * opt$value + 2 * k,
       sigma = sqrt(sigma2), residuals = eps,
       std_resid = eps / sqrt(sigma2),
       # One-step-ahead variance forecast.
       sigma2_forecast = omega + alpha * eps[length(eps)]^2 +
         beta * sigma2[length(sigma2)],
       convergence = opt$convergence)
}

#' Simulate a GARCH(1,1) series (used for estimator tests and the
#' documented simulation fallback when market data cannot be downloaded)
simulate_garch11 <- function(n, omega, alpha, beta, dist = c("norm", "t"),
                             nu = 8, burn = 500L) {
  dist <- match.arg(dist)
  total <- n + burn
  z <- if (dist == "norm") rnorm(total) else rt(total, df = nu) / sqrt(nu / (nu - 2))
  eps <- numeric(total)
  sigma2 <- omega / max(1 - alpha - beta, 1e-6)
  for (t in seq_len(total)) {
    eps[t] <- sqrt(sigma2) * z[t]
    sigma2 <- omega + alpha * eps[t]^2 + beta * sigma2
  }
  eps[(burn + 1L):total]
}

#' Fit a scaled Student-t (and normal) marginal to standardised residuals
#'
#' Returns MLEs and AIC for both, so the marginal choice for the copula
#' probability integral transform is evidence-based rather than assumed.
fit_marginal <- function(z) {
  z <- z[is.finite(z)]
  n <- length(z)
  # Normal: closed-form MLE.
  mu_n <- mean(z); sd_n <- sqrt(mean((z - mu_n)^2))
  ll_norm <- sum(dnorm(z, mu_n, sd_n, log = TRUE))
  # Scaled Student-t: location mu, scale s, df nu (variance s^2 nu/(nu-2)).
  nll_t <- function(theta) {
    mu <- theta[1L]; s <- exp(theta[2L]); nu <- 2.05 + exp(theta[3L])
    -sum(dt((z - mu) / s, df = nu, log = TRUE) - log(s))
  }
  opt <- optim(c(mu_n, log(sd_n), log(6)), nll_t, method = "BFGS")
  list(
    normal = list(mu = mu_n, sd = sd_n, loglik = ll_norm,
                  aic = -2 * ll_norm + 4),
    student_t = list(mu = opt$par[1L], scale = exp(opt$par[2L]),
                     nu = 2.05 + exp(opt$par[3L]), loglik = -opt$value,
                     aic = 2 * opt$value + 6)
  )
}

#' PIT and inverse PIT under a fitted scaled Student-t marginal
pit_t <- function(z, marginal) {
  pt((z - marginal$mu) / marginal$scale, df = marginal$nu)
}
qpit_t <- function(u, marginal) {
  marginal$mu + marginal$scale * qt(u, df = marginal$nu)
}
