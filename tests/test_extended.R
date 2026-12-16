#!/usr/bin/env Rscript
# Tests for the extended modules: VaR backtesting statistics, DCC(1,1),
# multi-horizon path simulation, and stress-period diagnostics.
# Run from the repository root:  Rscript tests/test_extended.R
# Exits with a non-zero status if any check fails.
#
# Kupiec/Christoffersen expectations below are hand-computed from the
# likelihood-ratio formulas (worked values in the comments), not copied
# from the implementation's output.

source(file.path("R", "garch.R"))
source(file.path("R", "copula.R"))
source(file.path("R", "risk.R"))
source(file.path("R", "backtesting.R"))
source(file.path("R", "dcc.R"))
source(file.path("R", "multi_horizon.R"))
source(file.path("R", "stress.R"))

failures <- 0L
check <- function(name, condition) {
  cat(sprintf("[%s] %s\n", if (isTRUE(condition)) "PASS" else "FAIL", name))
  if (!isTRUE(condition)) failures <<- failures + 1L
}
near <- function(estimate, truth, tol) abs(estimate - truth) < tol

# --- GARCH variance recursion matches the explicit loop ---------------------
set.seed(1L)
eps_test <- rnorm(500L, sd = 2)
sigma2_fast <- garch11_variance(eps_test, omega = 0.1, alpha = 0.08,
                                beta = 0.9)
sigma2_loop <- numeric(500L)
sigma2_loop[1L] <- var(eps_test)
for (t in 2:500) {
  sigma2_loop[t] <- 0.1 + 0.08 * eps_test[t - 1L]^2 + 0.9 * sigma2_loop[t - 1L]
}
check("GARCH variance recursion (filter) matches explicit loop",
      max(abs(sigma2_fast - sigma2_loop)) < 1e-10)

# --- Kupiec unconditional coverage, hand-computed ---------------------------
# n = 250, x = 10, p = 0.01, phat = 0.04:
#   LR = -2 [ 240 log(0.99) + 10 log(0.01)
#             - 240 log(0.96) - 10 log(0.04) ] = 12.9555
#   p-value = P(chi2_1 > 12.9555) = 0.000319
kup <- kupiec_test(250L, 10L, 0.01)
check("Kupiec LR matches hand computation", near(kup$statistic, 12.9555, 1e-3))
check("Kupiec p-value matches hand computation",
      near(kup$p_value, 0.000319, 1e-5))
check("Kupiec expected exceptions", near(kup$expected, 2.5, 1e-12))
# Observed rate exactly nominal -> LR = 0.
check("Kupiec LR is zero at nominal rate",
      near(kupiec_test(100L, 5L, 0.05)$statistic, 0, 1e-10))
# n = 250, x = 2, p = 0.01: LR = 0.10844 (hand-computed as above).
check("Kupiec LR, few exceptions",
      near(kupiec_test(250L, 2L, 0.01)$statistic, 0.10844, 1e-4))
# No exceptions: LR = -2 * 250 * log(0.99) = 5.0252.
check("Kupiec LR, zero exceptions",
      near(kupiec_test(250L, 0L, 0.01)$statistic, -2 * 250 * log(0.99), 1e-9))

# --- Christoffersen independence, hand-computed -----------------------------
# Transition counts n00 = 240, n01 = 5, n10 = 5, n11 = 0 (250 transitions):
#   pi = 5/250 = 0.02, pi01 = 5/245, pi11 = 0
#   LR_ind = -2 [ 245 log(0.98) + 5 log(0.02)
#                 - 240 log(240/245) - 5 log(5/245) - 5 log(1) ]
#          = 0.20410,  p = P(chi2_1 > 0.20410) = 0.65143
exc <- integer(251L)
exc[c(10L, 60L, 110L, 160L, 210L)] <- 1L  # isolated exceptions, no two adjacent
# Rebuild a sequence with exactly the counts above: 5 isolated exceptions
# in 251 days give n01 = 5, n10 = 5, n11 = 0, n00 = 240.
ind <- christoffersen_independence(exc)
check("Christoffersen transition counts",
      ind$n00 == 240L && ind$n01 == 5L && ind$n10 == 5L && ind$n11 == 0L)
check("Christoffersen LR_ind matches hand computation",
      near(ind$statistic, 0.20410, 1e-4))
check("Christoffersen LR_ind p-value matches hand computation",
      near(ind$p_value, 0.65143, 1e-4))
# Clustered exceptions must produce a much larger statistic: a block of
# 5 consecutive exceptions (n11 = 4) in the same length series.
exc_clustered <- integer(251L)
exc_clustered[100:104] <- 1L
ind_c <- christoffersen_independence(exc_clustered)
check("clustered exceptions raise LR_ind sharply",
      ind_c$n11 == 4L && ind_c$statistic > 10 * ind$statistic)
# Conditional coverage = Kupiec + independence on 2 df.
cc <- christoffersen_cc(exc, p = 0.01)
check("conditional coverage statistic is the sum",
      near(cc$statistic, cc$kupiec$statistic + ind$statistic, 1e-10))
check("conditional coverage p-value on 2 df",
      near(cc$p_value, pchisq(cc$statistic, 2, lower.tail = FALSE), 1e-12))

# --- Basel traffic light reproduces the published table ---------------------
# 250 forecasts at 99%: green 0-4, yellow 5-9, red 10+.
check("traffic light green at 4/250",
      traffic_light(250L, 4L, 0.01)$zone == "green")
check("traffic light yellow at 5/250",
      traffic_light(250L, 5L, 0.01)$zone == "yellow")
check("traffic light yellow at 9/250",
      traffic_light(250L, 9L, 0.01)$zone == "yellow")
check("traffic light red at 10/250",
      traffic_light(250L, 10L, 0.01)$zone == "red")

# --- Exception clustering summary -------------------------------------------
dates <- as.Date("2020-01-01") + 0:99
exc2 <- logical(100L); exc2[c(10L, 11L, 12L, 50L, 53L)] <- TRUE
cl <- exception_clustering(dates, exc2)
check("clustering count and max run", cl$count == 5L && cl$max_run == 3L)
check("clustering within-5-days count", cl$within_5_days == 3L)

# --- DCC(1,1) parameter recovery on simulated data --------------------------
set.seed(20261215L)
sim <- simulate_dcc(5000L, a = 0.05, b = 0.90, rho_bar = 0.5)
fit <- fit_dcc(sim$z)
cat(sprintf("DCC recovery: a=%.4f b=%.4f (true 0.05, 0.90), mean rho=%.3f\n",
            fit$a, fit$b, mean(fit$rho)))
check("DCC a recovered", near(fit$a, 0.05, 0.04))
check("DCC b recovered", near(fit$b, 0.90, 0.10))
check("DCC persistence below 1", fit$a + fit$b < 1)
check("DCC mean correlation near truth", near(mean(fit$rho), 0.5, 0.07))
check("DCC correlation path tracks simulated path",
      cor(fit$rho, sim$rho) > 0.7)
static_fit <- static_correlation_fit(sim$z)
check("DCC beats static correlation on DCC data (same likelihood)",
      fit$loglik > static_fit$loglik + 10)
check("static rho recovered", near(static_fit$rho, 0.5, 0.05))
# On constant-correlation data the DCC gain should be small.
set.seed(99L)
z_const <- cbind(rnorm(4000L), numeric(4000L))
z_const[, 2L] <- 0.5 * z_const[, 1L] + sqrt(0.75) * rnorm(4000L)
fit_const <- fit_dcc(z_const)
gain <- fit_const$loglik - static_correlation_fit(z_const)$loglik
cat(sprintf("DCC loglik gain on constant-correlation data: %.2f\n", gain))
check("little DCC gain when correlation is truly constant", gain < 6)

# --- Multi-horizon simulation sanity ----------------------------------------
# Constant-volatility, near-normal marginals, Gaussian copula: the
# 10-day VaR should match square-root-of-time scaling of the 1-day VaR,
# and both should match the analytic normal value.
# Portfolio sd = sqrt(0.25*4 + 0.25*1 + 2*0.25*0.5*2*1) = sqrt(1.75).
normal_marginal <- list(mu = 0, scale = 1, nu = 10000)
const_model <- list(
  assets = list(
    list(coef = c(intercept = 0), omega = 4, alpha = 0, beta = 0,
         sigma2_start = 4, marginal = normal_marginal, history = 0),
    list(coef = c(intercept = 0), omega = 1, alpha = 0, beta = 0,
         sigma2_start = 1, marginal = normal_marginal, history = 0)
  ),
  copula = list(family = "gaussian", rho = 0.5, nu = Inf)
)
paths <- simulate_portfolio_paths(60000L, 10L, const_model, seed = 7L)
ve_h <- horizon_var_es(paths, horizons = c(1L, 10L), levels = 0.99)
theory_1d <- qnorm(0.99) * sqrt(1.75)
cat(sprintf("Constant-vol VaR99: 1d=%.3f (theory %.3f), 10d=%.3f (sqrt10 x theory %.3f)\n",
            ve_h$VaR[1L], theory_1d, ve_h$VaR[2L], sqrt(10) * theory_1d))
check("simulated 1-day VaR99 matches normal theory",
      near(ve_h$VaR[1L], theory_1d, 0.12))
check("simulated 10-day VaR99 matches sqrt-of-time under constant vol",
      near(ve_h$VaR[2L], sqrt(10) * theory_1d, 0.35))
check("cumulative returns are path sums (variance grows ~linearly)",
      near(var(paths[, 10L]) / var(paths[, 1L]), 10, 1.2))

# Mean-reverting volatility starting far above its unconditional level:
# direct 10-day VaR must fall well short of sqrt(10) x 1-day VaR.
hot_model <- const_model
for (j in 1:2) {
  hot_model$assets[[j]]$omega <- 0.1
  hot_model$assets[[j]]$alpha <- 0.05
  hot_model$assets[[j]]$beta <- 0.50
  hot_model$assets[[j]]$sigma2_start <- 16
}
paths_hot <- simulate_portfolio_paths(60000L, 10L, hot_model, seed = 7L)
ve_hot <- horizon_var_es(paths_hot, horizons = c(1L, 10L), levels = 0.99)
cat(sprintf("Mean-reverting vol VaR99: 1d=%.3f, 10d=%.3f, ratio=%.2f (sqrt10=%.2f)\n",
            ve_hot$VaR[1L], ve_hot$VaR[2L],
            ve_hot$VaR[2L] / ve_hot$VaR[1L], sqrt(10)))
check("mean reversion pulls 10-day VaR below sqrt-of-time scaling",
      ve_hot$VaR[2L] / ve_hot$VaR[1L] < 2.5)

# --- Stress diagnostics -------------------------------------------------------
u_same <- (1:1000) / 1001
check("chi(u) = 1 under comonotonicity",
      near(empirical_chi(u_same, u_same, 0.95), 1, 1e-12))
set.seed(5L)
u_ind <- runif(20000L); v_ind <- runif(20000L)
check("chi(0.95) near 0.05 under independence",
      near(empirical_chi(u_ind, v_ind, 0.95), 0.05, 0.02))

cat(sprintf("\n%d failure(s)\n", failures))
if (failures > 0L) quit(status = 1L)
