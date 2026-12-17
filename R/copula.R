# Bivariate Gaussian and Student-t copulas: MLE on PIT-transformed
# standardized residuals, simulation, and tail-dependence coefficients.
# Implemented directly in base R (no copula package dependency).

clip_u <- function(u, eps = 1e-10) pmin(pmax(u, eps), 1 - eps)

#' Empirical probability integral transform (rank-based, in (0,1))
pit_empirical <- function(z) rank(z, ties.method = "average") / (length(z) + 1)

#' Gaussian copula log-density
dgaussian_copula <- function(u, v, rho, log = TRUE) {
  u <- clip_u(u); v <- clip_u(v)
  z1 <- qnorm(u); z2 <- qnorm(v)
  ll <- -0.5 * log(1 - rho^2) -
    (rho^2 * (z1^2 + z2^2) - 2 * rho * z1 * z2) / (2 * (1 - rho^2))
  if (log) ll else exp(ll)
}

#' Student-t copula log-density
dt_copula <- function(u, v, rho, nu, log = TRUE) {
  u <- clip_u(u); v <- clip_u(v)
  x1 <- qt(u, df = nu); x2 <- qt(v, df = nu)
  ll <- lgamma((nu + 2) / 2) + lgamma(nu / 2) - 2 * lgamma((nu + 1) / 2) -
    0.5 * log(1 - rho^2) -
    ((nu + 2) / 2) * log1p((x1^2 + x2^2 - 2 * rho * x1 * x2) /
                             (nu * (1 - rho^2))) +
    ((nu + 1) / 2) * (log1p(x1^2 / nu) + log1p(x2^2 / nu))
  if (log) ll else exp(ll)
}

#' Fit Gaussian copula by MLE (rho on a tanh scale)
fit_gaussian_copula <- function(u, v) {
  nll <- function(theta) -sum(dgaussian_copula(u, v, tanh(theta)))
  opt <- optim(atanh(max(min(cor(qnorm(clip_u(u)), qnorm(clip_u(v))), 0.99), -0.99)),
               nll, method = "BFGS")
  rho <- tanh(opt$par)
  list(family = "gaussian", rho = rho, nu = Inf, loglik = -opt$value,
       aic = 2 * opt$value + 2, tail_dep_lower = 0, tail_dep_upper = 0)
}

#' Fit Student-t copula by MLE (rho, nu)
fit_t_copula <- function(u, v) {
  nll <- function(theta) {
    rho <- tanh(theta[1L]); nu <- 2.05 + exp(theta[2L])
    val <- -sum(dt_copula(u, v, rho, nu))
    if (is.finite(val)) val else 1e10
  }
  rho0 <- max(min(cor(qnorm(clip_u(u)), qnorm(clip_u(v))), 0.99), -0.99)
  opt <- optim(c(atanh(rho0), log(6)), nll, method = "BFGS",
               control = list(maxit = 500L))
  rho <- tanh(opt$par[1L]); nu <- 2.05 + exp(opt$par[2L])
  # Symmetric tail dependence of the t copula.
  lambda <- 2 * pt(-sqrt((nu + 1) * (1 - rho) / (1 + rho)), df = nu + 1)
  list(family = "student_t", rho = rho, nu = nu, loglik = -opt$value,
       aic = 2 * opt$value + 4, tail_dep_lower = lambda,
       tail_dep_upper = lambda)
}

#' Simulate from a fitted (or specified) Gaussian / Student-t copula
simulate_copula <- function(n, family = c("gaussian", "student_t"),
                            rho, nu = 8) {
  family <- match.arg(family)
  z1 <- rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n)
  if (family == "gaussian") {
    cbind(u = pnorm(z1), v = pnorm(z2))
  } else {
    # Common chi-square mixing variable induces tail dependence.
    w <- sqrt(rchisq(n, df = nu) / nu)
    cbind(u = pt(z1 / w, df = nu), v = pt(z2 / w, df = nu))
  }
}
