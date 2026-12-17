#!/usr/bin/env Rscript
# Estimator tests: parameter recovery on simulated data with known truth.
# Run from the repository root:  Rscript tests/test_garch_copula.R
# Exits with a non-zero status if any check fails.

source(file.path("R", "garch.R"))
source(file.path("R", "copula.R"))
source(file.path("R", "risk.R"))

failures <- 0L
check <- function(name, condition) {
  cat(sprintf("[%s] %s\n", if (isTRUE(condition)) "PASS" else "FAIL", name))
  if (!isTRUE(condition)) failures <<- failures + 1L
}
near <- function(estimate, truth, tol) abs(estimate - truth) < tol

set.seed(42L)

# --- GARCH(1,1) recovery, normal innovations -------------------------------
eps <- simulate_garch11(6000L, omega = 0.05, alpha = 0.08, beta = 0.90,
                        dist = "norm")
fit <- fit_garch11(eps, "norm")
cat(sprintf("GARCH-norm recovery: omega=%.4f alpha=%.4f beta=%.4f\n",
            fit$omega, fit$alpha, fit$beta))
check("GARCH omega recovered", near(fit$omega, 0.05, 0.04))
check("GARCH alpha recovered", near(fit$alpha, 0.08, 0.05))
check("GARCH beta recovered", near(fit$beta, 0.90, 0.07))
check("GARCH persistence < 1", fit$alpha + fit$beta < 1)
check("standardized residuals have unit variance",
      near(var(fit$std_resid), 1, 0.08))

# --- GARCH(1,1) recovery, Student-t innovations ----------------------------
eps_t <- simulate_garch11(6000L, omega = 0.04, alpha = 0.10, beta = 0.85,
                          dist = "t", nu = 6)
fit_t <- fit_garch11(eps_t, "t")
fit_t_as_norm <- fit_garch11(eps_t, "norm")
cat(sprintf("GARCH-t recovery: alpha=%.4f beta=%.4f nu=%.2f\n",
            fit_t$alpha, fit_t$beta, fit_t$nu))
check("GARCH-t alpha recovered", near(fit_t$alpha, 0.10, 0.06))
check("GARCH-t beta recovered", near(fit_t$beta, 0.85, 0.08))
check("GARCH-t nu recovered", near(fit_t$nu, 6, 2.5))
check("t innovations preferred by AIC on t data", fit_t$aic < fit_t_as_norm$aic)

# --- AR order selection ------------------------------------------------------
set.seed(7L)
x <- as.numeric(arima.sim(list(ar = c(0.45, -0.25)), n = 3000L))
ar_fit <- select_ar(x, p_max = 5L)
cat(sprintf("AR selection: chose AR(%d) for true AR(2)\n", ar_fit$order))
check("AR(2) selected for AR(2) data", ar_fit$order == 2L)
check("AR coefficients recovered",
      near(ar_fit$coefficients[["ar1"]], 0.45, 0.08) &&
        near(ar_fit$coefficients[["ar2"]], -0.25, 0.08))

# --- Gaussian copula recovery ------------------------------------------------
u <- simulate_copula(8000L, "gaussian", rho = 0.6)
fit_g <- fit_gaussian_copula(u[, 1L], u[, 2L])
cat(sprintf("Gaussian copula recovery: rho=%.4f (true 0.60)\n", fit_g$rho))
check("Gaussian copula rho recovered", near(fit_g$rho, 0.6, 0.04))

# --- Student-t copula recovery ----------------------------------------------
u_t <- simulate_copula(12000L, "student_t", rho = 0.5, nu = 5)
fit_tc <- fit_t_copula(u_t[, 1L], u_t[, 2L])
fit_gc_on_t <- fit_gaussian_copula(u_t[, 1L], u_t[, 2L])
cat(sprintf("t copula recovery: rho=%.4f nu=%.2f (true 0.50, 5)\n",
            fit_tc$rho, fit_tc$nu))
check("t copula rho recovered", near(fit_tc$rho, 0.5, 0.05))
check("t copula nu recovered", near(fit_tc$nu, 5, 2))
check("t copula preferred by AIC on t data", fit_tc$aic < fit_gc_on_t$aic)
check("t copula tail dependence positive", fit_tc$tail_dep_lower > 0.05)

# --- Marginal fit + PIT -------------------------------------------------------
set.seed(11L)
z <- rt(8000L, df = 6) / sqrt(6 / 4)
marg <- fit_marginal(z)
cat(sprintf("Marginal recovery: t df=%.2f (true 6)\n", marg$student_t$nu))
check("scaled-t marginal df recovered", near(marg$student_t$nu, 6, 2))
check("scaled-t marginal preferred by AIC",
      marg$student_t$aic < marg$normal$aic)
u_pit <- pit_t(z, marg$student_t)
check("PIT approximately uniform (mean)",
      near(mean(u_pit), 0.5, 0.02))
check("PIT approximately uniform (variance)",
      near(var(u_pit), 1 / 12, 0.01))

# --- VaR/ES sanity ------------------------------------------------------------
set.seed(3L)
r <- rnorm(50000L, mean = 0, sd = 2)
ve <- var_es(r)
check("VaR increases with level", ve$VaR[2L] > ve$VaR[1L])
check("ES exceeds VaR", all(ve$ES > ve$VaR))
check("normal VaR99 close to theory",
      near(ve$VaR[2L], 2 * qnorm(0.99), 0.15))

cat(sprintf("\n%d failure(s)\n", failures))
if (failures > 0L) quit(status = 1L)
