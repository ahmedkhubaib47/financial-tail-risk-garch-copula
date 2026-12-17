# Dynamic Conditional Correlation, DCC(1,1) of Engle (2002), estimated
# in the usual two steps: univariate GARCH filtering first (R/garch.R),
# then correlation dynamics on the standardized residuals here.
#
#   Q_t = (1 - a - b) Qbar + a z_{t-1} z_{t-1}' + b Q_{t-1}
#   R_t = diag(Q_t)^(-1/2) Q_t diag(Q_t)^(-1/2)
#
# with Qbar the sample covariance of the standardized residuals
# (correlation targeting). Estimation maximises the Gaussian
# quasi-likelihood correlation part
#   -0.5 * sum_t [ log|R_t| + z_t' R_t^{-1} z_t - z_t' z_t ]
# over (a, b) with a, b >= 0 and a + b < 1, via optim on a transformed
# parameterization. Implemented directly in base R.
#
# Fit comparisons reported by the analysis script, with comparability
# made explicit:
#   * DCC vs static correlation: same Gaussian quasi-likelihood on the
#     same standardized residuals -- directly comparable.
#   * Static Student-t copula: its log-likelihood is a copula density
#     on PIT uniforms, a different data transformation, so it is NOT
#     comparable to the quasi-likelihood above. For a like-for-like
#     copula comparison, `dcc_gaussian_copula_loglik()` evaluates a
#     Gaussian copula with the DCC correlation path on the same PIT
#     uniforms as the static Gaussian and static t copulas. Note the
#     DCC path is plugged in from the quasi-likelihood step, not
#     re-estimated to maximize that copula density.

#' DCC(1,1) filter: correlation path and Gaussian quasi-log-likelihood
#'
#' @param z n x 2 matrix of standardized residuals.
#' @return list(rho = length-n correlation path, loglik = correlation
#'   part of the Gaussian quasi-log-likelihood).
dcc_filter <- function(z, a, b, qbar = cov(z)) {
  stopifnot(ncol(z) == 2L, a >= 0, b >= 0, a + b < 1)
  n <- nrow(z)
  z1 <- z[, 1L]; z2 <- z[, 2L]
  q11 <- qbar[1L, 1L]; q12 <- qbar[1L, 2L]; q22 <- qbar[2L, 2L]
  intercept <- 1 - a - b
  rho <- numeric(n)
  loglik <- 0
  for (t in seq_len(n)) {
    if (t > 1L) {
      q11 <- intercept * qbar[1L, 1L] + a * z1[t - 1L]^2 + b * q11
      q12 <- intercept * qbar[1L, 2L] + a * z1[t - 1L] * z2[t - 1L] + b * q12
      q22 <- intercept * qbar[2L, 2L] + a * z2[t - 1L]^2 + b * q22
    }
    r <- q12 / sqrt(q11 * q22)
    r <- max(min(r, 0.9999), -0.9999)
    rho[t] <- r
    # log|R| + z'R^{-1}z - z'z for the 2x2 case.
    loglik <- loglik - 0.5 * (log(1 - r^2) +
      (z1[t]^2 - 2 * r * z1[t] * z2[t] + z2[t]^2) / (1 - r^2) -
      z1[t]^2 - z2[t]^2)
  }
  list(rho = rho, loglik = loglik)
}

#' Fit DCC(1,1) by Gaussian quasi-maximum likelihood
fit_dcc <- function(z) {
  qbar <- cov(z)
  nll <- function(theta) {
    total <- 0.999 * plogis(theta[1L])       # a + b
    a <- total * plogis(theta[2L])
    b <- total - a
    val <- -dcc_filter(z, a, b, qbar)$loglik
    if (is.finite(val)) val else 1e10
  }
  # Starting values a = 0.04, b = 0.92.
  theta0 <- c(qlogis(0.96 / 0.999), qlogis(0.04 / 0.96))
  opt <- optim(theta0, nll, method = "BFGS",
               control = list(maxit = 300L, reltol = 1e-10))
  total <- 0.999 * plogis(opt$par[1L])
  a <- total * plogis(opt$par[2L])
  b <- total - a
  filtered <- dcc_filter(z, a, b, qbar)
  list(a = a, b = b, persistence = a + b, qbar = qbar,
       rho = filtered$rho, loglik = filtered$loglik,
       aic = 2 * opt$value + 4, convergence = opt$convergence)
}

#' Static-correlation benchmark on the same quasi-likelihood scale
#'
#' Constant correlation equal to the sample correlation of the
#' standardized residuals (the a = b = 0 special case, with Qbar
#' normalized). One estimated parameter.
static_correlation_fit <- function(z) {
  rho <- cor(z[, 1L], z[, 2L])
  # Reuse the DCC filter with a = b = 0 and unit-diagonal Qbar so the
  # likelihood definition is identical by construction.
  qbar <- matrix(c(1, rho, rho, 1), 2L, 2L)
  filtered <- dcc_filter(z, 0, 0, qbar)
  list(rho = rho, loglik = filtered$loglik,
       aic = -2 * filtered$loglik + 2)
}

#' Gaussian-copula log-density on PIT uniforms with a DCC rho path
#'
#' Like-for-like with fit_gaussian_copula() / fit_t_copula() logliks:
#' all three are copula densities evaluated on the same (u, v).
dcc_gaussian_copula_loglik <- function(u, v, rho_path) {
  stopifnot(length(u) == length(rho_path), length(v) == length(rho_path))
  sum(dgaussian_copula(u, v, rho_path))
}

#' Simulate standardized residuals from a known DCC(1,1) (test data)
simulate_dcc <- function(n, a, b, rho_bar, burn = 500L) {
  total <- n + burn
  qbar <- matrix(c(1, rho_bar, rho_bar, 1), 2L, 2L)
  q <- qbar
  z <- matrix(NA_real_, total, 2L)
  rho <- numeric(total)
  for (t in seq_len(total)) {
    r <- q[1L, 2L] / sqrt(q[1L, 1L] * q[2L, 2L])
    rho[t] <- r
    e <- rnorm(2L)
    z[t, ] <- c(e[1L], r * e[1L] + sqrt(1 - r^2) * e[2L])
    q <- (1 - a - b) * qbar + a * tcrossprod(z[t, ]) + b * q
  }
  keep <- (burn + 1L):total
  list(z = z[keep, , drop = FALSE], rho = rho[keep])
}

#' Conditional VaR series under a correlation specification
#'
#' For each row of `mu`/`sigma` (conditional mean and volatility
#' forecasts for the two assets), simulates the one-day portfolio
#' return distribution and returns VaR at `levels`. Dependence is
#' either a Student-t copula with fixed (rho, nu), a Gaussian copula
#' with fixed rho, or a Gaussian copula with a time-varying rho path
#' (the DCC case). Marginals are the fitted scaled-t distributions in
#' all cases, so differences isolate the dependence specification.
#' Common random numbers are used across rows and specifications when
#' the same seed is supplied.
conditional_var_series <- function(mu, sigma, marginals,
                                   weights = c(0.5, 0.5),
                                   family = c("student_t", "gaussian"),
                                   rho, nu = 8,
                                   levels = c(0.95, 0.99),
                                   n_sim = 50000L, seed = 20261215L) {
  family <- match.arg(family)
  n <- nrow(mu)
  stopifnot(nrow(sigma) == n, length(rho) %in% c(1L, n))
  set.seed(seed)
  e1 <- rnorm(n_sim); e2 <- rnorm(n_sim); u_chi <- runif(n_sim)

  # Standardized-residual draws. z1 does not depend on rho; z2 does
  # unless rho is scalar, in which case both are fixed vectors.
  if (family == "student_t") {
    stopifnot(length(rho) == 1L)
    w <- sqrt(qchisq(u_chi, df = nu) / nu)
    z1 <- qpit_t(pt(e1 / w, df = nu), marginals[[1L]]$student_t)
    x2 <- rho * e1 + sqrt(1 - rho^2) * e2
    z2_fixed <- qpit_t(pt(x2 / w, df = nu), marginals[[2L]]$student_t)
  } else {
    z1 <- qpit_t(pnorm(e1), marginals[[1L]]$student_t)
    z2_fixed <- if (length(rho) == 1L) {
      qpit_t(pnorm(rho * e1 + sqrt(1 - rho^2) * e2),
             marginals[[2L]]$student_t)
    } else {
      NULL
    }
  }

  var_out <- matrix(NA_real_, n, length(levels),
                    dimnames = list(NULL, paste0("var_", 100 * levels)))
  chunk <- 25L
  for (start in seq(1L, n, by = chunk)) {
    rows <- start:min(n, start + chunk - 1L)
    if (!is.null(z2_fixed)) {
      # port[i, s] = mu_p[i] + w1 sigma1[i] z1[s] + w2 sigma2[i] z2[s]
      port <- as.numeric(mu[rows, , drop = FALSE] %*% weights) +
        outer(weights[1L] * sigma[rows, 1L], z1) +
        outer(weights[2L] * sigma[rows, 2L], z2_fixed)
    } else {
      rho_rows <- rho[rows]
      x2 <- outer(rho_rows, e1) +
        outer(sqrt(1 - rho_rows^2), e2)
      z2 <- qpit_t(pnorm(x2), marginals[[2L]]$student_t)
      port <- as.numeric(mu[rows, , drop = FALSE] %*% weights) +
        outer(weights[1L] * sigma[rows, 1L], z1) +
        (weights[2L] * sigma[rows, 2L]) * z2
    }
    for (k in seq_along(levels)) {
      var_out[rows, k] <- -apply(
        port, 1L, quantile, probs = 1 - levels[k], names = FALSE)
    }
  }
  var_out
}
