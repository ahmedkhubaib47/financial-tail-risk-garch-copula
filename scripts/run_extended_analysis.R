#!/usr/bin/env Rscript
# Extended tail-risk analysis, building on scripts/run_analysis.R:
#   1. Out-of-sample VaR backtesting (rolling one-day-ahead forecasts,
#      Kupiec / Christoffersen tests, Basel traffic-light zones)
#   2. Dynamic Conditional Correlation, DCC(1,1), vs static correlation
#      and the static Student-t copula, including implied VaR paths
#   3. Multi-horizon (10-day) VaR: direct path simulation vs
#      square-root-of-time scaling
#   4. Stress-period subsamples: 2020 (COVID crash) and 2022 (bear
#      market) vs full-sample estimates
#
# Usage (from the repository root):
#   Rscript scripts/run_extended_analysis.R
# Outputs: results/extended_summary.md, figures in results/ (PNG + SVG),
# results/backtest_daily.csv, results/dcc_correlation_path.csv.
# Data and provenance handling are identical to run_analysis.R: Yahoo
# Finance adjusted close for SPXL/JPM cached in data/raw/, with the
# documented simulation fallback labeled as simulated if the download
# is unavailable. The full-sample model fitted here is the same model
# as in run_analysis.R (fit_portfolio_model mirrors it exactly).

t_start <- proc.time()[["elapsed"]]
set.seed(20261215L)
source(file.path("R", "garch.R"))
source(file.path("R", "copula.R"))
source(file.path("R", "data.R"))
source(file.path("R", "risk.R"))
source(file.path("R", "backtesting.R"))
source(file.path("R", "dcc.R"))
source(file.path("R", "multi_horizon.R"))
source(file.path("R", "stress.R"))

dir.create("results", showWarnings = FALSE)
symbols <- c("SPXL", "JPM")
labels <- c("SPXL (asset 1)", "JPM (asset 2)")
weights <- c(0.5, 0.5)

loaded <- load_daily_prices(symbols)
if (!is.null(loaded)) {
  returns <- log_returns_pct(loaded$prices)
  provenance <- sprintf(
    "Historical market data: %s, %s to %s (%d daily returns).",
    loaded$source, min(returns$date), max(returns$date), nrow(returns))
  simulated <- FALSE
} else {
  returns <- simulate_fallback_returns()
  provenance <- paste(
    "SIMULATED data (download unavailable): bivariate AR(1)-GARCH(1,1)-t",
    "returns joined by a Student-t copula, documented parameters in",
    "R/data.R. Results describe the simulation, not SPXL/JPM market history.")
  simulated <- TRUE
}
cat(provenance, "\n")
r <- cbind(returns$asset1, returns$asset2)
n <- nrow(returns)

# ---- Full-sample model (same specification as run_analysis.R) -----------
model <- fit_portfolio_model(returns$asset1, returns$asset2)
ar_fits <- model$ar_fits
garch_fits <- model$garch_fits
marginals <- model$marginals
copula_fit <- model$copula_fit

n_common <- min(length(garch_fits[[1L]]$std_resid),
                length(garch_fits[[2L]]$std_resid))
common_idx <- (n - n_common + 1L):n
dates_common <- returns$date[common_idx]
returns_common <- returns[common_idx, ]
z <- cbind(tail(garch_fits[[1L]]$std_resid, n_common),
           tail(garch_fits[[2L]]$std_resid, n_common))
u_par <- cbind(pit_t(z[, 1L], marginals[[1L]]$student_t),
               pit_t(z[, 2L], marginals[[2L]]$student_t))
cop_gauss <- fit_gaussian_copula(u_par[, 1L], u_par[, 2L])
cop_t <- fit_t_copula(u_par[, 1L], u_par[, 2L])

# In-sample conditional mean/volatility series on the common sample,
# for the DCC implied-VaR comparison.
mu_series <- matrix(NA_real_, n_common, 2L)
sigma_series <- matrix(NA_real_, n_common, 2L)
for (j in 1:2) {
  coef <- ar_fits[[j]]$coefficients
  p <- length(coef) - 1L
  mu_j <- rep(coef[1L], n_common)
  if (p > 0L) {
    for (k in seq_len(p)) {
      mu_j <- mu_j + coef[k + 1L] * r[common_idx - k, j]
    }
  }
  mu_series[, j] <- mu_j
  sigma_series[, j] <- tail(garch_fits[[j]]$sigma, n_common)
}

plot_both <- function(filename, width, height, draw) {
  png(file.path("results", paste0(filename, ".png")),
      width = width, height = height, res = 130)
  draw(); dev.off()
  svg(file.path("results", paste0(filename, ".svg")),
      width = width / 130, height = height / 130)
  draw(); dev.off()
}
shade_windows <- function() {
  for (w in list(c(as.Date("2020-01-01"), as.Date("2020-12-31")),
                 c(as.Date("2022-01-01"), as.Date("2022-12-31")))) {
    rect(w[1L], par("usr")[3L], w[2L], par("usr")[4L],
         col = rgb(0.85, 0.3, 0.2, 0.10), border = NA)
  }
}

# ==========================================================================
# 1. VaR backtesting
# ==========================================================================
cat("Running rolling VaR backtest...\n")
t_bt <- proc.time()[["elapsed"]]
bt <- rolling_var_backtest(returns, initial_window = 750L,
                           refit_every = 20L, weights = weights,
                           n_sim = 50000L)
bt_seconds <- proc.time()[["elapsed"]] - t_bt
fc <- bt$forecasts
cat(sprintf("Backtest: %d forecasts, %d refits, %.1f s\n",
            nrow(fc), nrow(bt$refits), bt_seconds))

bt_tests <- lapply(c(0.95, 0.99), function(level) {
  exc <- if (level == 0.95) fc$exception_95 else fc$exception_99
  list(level = level, cc = christoffersen_cc(exc, p = 1 - level),
       traffic = traffic_light(length(exc), sum(exc), p = 1 - level),
       clustering = exception_clustering(fc$date, exc))
})
names(bt_tests) <- c("95", "99")

exc_by_year <- do.call(rbind, lapply(
  split(fc, format(fc$date, "%Y")), function(d) {
    data.frame(year = format(d$date[1L], "%Y"), n = nrow(d),
               exc_95 = sum(d$exception_95),
               rate_95 = mean(d$exception_95),
               exc_99 = sum(d$exception_99),
               rate_99 = mean(d$exception_99))
  }))
rownames(exc_by_year) <- NULL

write.csv(fc, file.path("results", "backtest_daily.csv"),
          row.names = FALSE)

plot_both("backtest_var_exceptions", 1150, 750, function() {
  par(mfrow = c(2L, 1L), mar = c(3, 4, 2, 1))
  plot(fc$date, fc$portfolio_return, type = "l", col = "gray55",
       xlab = "", ylab = "Portfolio return (%)",
       main = "One-day-ahead VaR forecasts vs realized 50/50 portfolio return")
  shade_windows()
  lines(fc$date, -fc$var_95, col = "darkorange", lwd = 1.2)
  lines(fc$date, -fc$var_99, col = "firebrick", lwd = 1.2)
  points(fc$date[fc$exception_99],
         fc$portfolio_return[fc$exception_99],
         pch = 16L, cex = 0.7, col = "firebrick")
  legend("bottomleft",
         legend = c("-VaR 95%", "-VaR 99%", "99% exception",
                    "2020 / 2022 windows"),
         col = c("darkorange", "firebrick", "firebrick",
                 rgb(0.85, 0.3, 0.2, 0.35)),
         lwd = c(1.2, 1.2, NA, 6), pch = c(NA, NA, 16L, NA),
         bty = "n", cex = 0.85)
  plot(fc$date, cumsum(fc$exception_99), type = "l", col = "firebrick",
       lwd = 1.4, xlab = "", ylab = "Cumulative exceptions",
       main = "Cumulative 99% VaR exceptions vs expected under correct coverage")
  shade_windows()
  lines(fc$date, 0.01 * seq_len(nrow(fc)), col = "gray30", lty = 2L)
  legend("topleft", legend = c("Observed", "Expected (1% of forecasts)"),
         col = c("firebrick", "gray30"), lty = c(1L, 2L), bty = "n",
         cex = 0.85)
})

# ==========================================================================
# 2. DCC(1,1) vs static correlation / static t copula
# ==========================================================================
cat("Fitting DCC(1,1)...\n")
dcc <- fit_dcc(z)
static_corr <- static_correlation_fit(z)
# Like-for-like copula-density comparison on the same PIT uniforms.
dcc_cop_ll <- dcc_gaussian_copula_loglik(u_par[, 1L], u_par[, 2L], dcc$rho)
cat(sprintf("DCC: a=%.4f b=%.4f, rho range [%.3f, %.3f]\n",
            dcc$a, dcc$b, min(dcc$rho), max(dcc$rho)))

write.csv(data.frame(date = dates_common, dcc_rho = dcc$rho),
          file.path("results", "dcc_correlation_path.csv"),
          row.names = FALSE)

# Implied conditional VaR paths on a weekly grid (every 5th trading
# day), same marginals/means/volatilities, three dependence specs.
grid <- unique(c(seq(1L, n_common, by = 5L), n_common))
grid_dates <- dates_common[grid]
var_static_t <- conditional_var_series(
  mu_series[grid, , drop = FALSE], sigma_series[grid, , drop = FALSE],
  marginals, weights, family = "student_t",
  rho = cop_t$rho, nu = cop_t$nu)
var_static_g <- conditional_var_series(
  mu_series[grid, , drop = FALSE], sigma_series[grid, , drop = FALSE],
  marginals, weights, family = "gaussian", rho = cop_gauss$rho)
var_dcc <- conditional_var_series(
  mu_series[grid, , drop = FALSE], sigma_series[grid, , drop = FALSE],
  marginals, weights, family = "gaussian", rho = dcc$rho[grid])

var_diff_99 <- var_dcc[, "var_99"] - var_static_t[, "var_99"]
var_diff_95 <- var_dcc[, "var_95"] - var_static_t[, "var_95"]
in_window <- function(dates, year) format(dates, "%Y") == year

plot_both("dcc_correlation_path", 1150, 600, function() {
  par(mar = c(3, 4, 2, 1))
  plot(dates_common, dcc$rho, type = "l", col = "steelblue", lwd = 1.3,
       xlab = "", ylab = "Conditional correlation",
       main = "DCC(1,1) conditional correlation of standardized residuals",
       ylim = range(c(dcc$rho, static_corr$rho, cop_t$rho)) +
         c(-0.03, 0.03))
  shade_windows()
  abline(h = static_corr$rho, col = "gray30", lty = 2L)
  abline(h = cop_t$rho, col = "darkorange", lty = 3L, lwd = 1.4)
  legend("bottomleft",
         legend = c(sprintf("DCC(1,1), a=%.3f, b=%.3f", dcc$a, dcc$b),
                    sprintf("Static correlation (%.3f)", static_corr$rho),
                    sprintf("Static t-copula rho (%.3f)", cop_t$rho),
                    "2020 / 2022 windows"),
         col = c("steelblue", "gray30", "darkorange",
                 rgb(0.85, 0.3, 0.2, 0.35)),
         lty = c(1L, 2L, 3L, 1L), lwd = c(1.3, 1, 1.4, 6),
         bty = "n", cex = 0.85)
})

plot_both("dcc_var_difference", 1150, 750, function() {
  par(mfrow = c(2L, 1L), mar = c(3, 4, 2, 1))
  plot(grid_dates, var_static_t[, "var_99"], type = "l",
       col = "darkorange", lwd = 1.3, xlab = "",
       ylab = "VaR 99% (%)",
       main = "Conditional 99% VaR: static t copula vs DCC correlation (weekly grid)",
       ylim = range(c(var_static_t[, "var_99"], var_dcc[, "var_99"])))
  shade_windows()
  lines(grid_dates, var_dcc[, "var_99"], col = "steelblue", lwd = 1.3)
  legend("topleft", legend = c("Static t copula", "DCC(1,1) Gaussian"),
         col = c("darkorange", "steelblue"), lwd = 1.3, bty = "n",
         cex = 0.85)
  plot(grid_dates, var_diff_99, type = "l", col = "steelblue", lwd = 1.2,
       xlab = "", ylab = "Difference (pp)",
       main = "VaR 99% difference: DCC minus static t copula")
  shade_windows()
  abline(h = 0, col = "gray30", lty = 2L)
})

# ==========================================================================
# 3. Multi-horizon VaR: path simulation vs square-root-of-time
# ==========================================================================
cat("Simulating multi-horizon paths...\n")
path_model <- make_path_model(
  ar_fits, garch_fits, marginals, copula_fit,
  history = list(returns$asset1, returns$asset2))
n_paths <- 200000L
horizons <- c(1L, 2L, 5L, 10L, 20L)
paths <- simulate_portfolio_paths(n_paths, max(horizons), path_model,
                                  weights = weights)
ve_sim <- horizon_var_es(paths, horizons)
ve_sqrt <- sqrt_time_scale(ve_sim[ve_sim$horizon == 1L, ], horizons)
ve_compare <- merge(ve_sim, ve_sqrt, by = c("horizon", "level"),
                    suffixes = c("_sim", "_sqrt"))
ve_compare <- ve_compare[order(ve_compare$horizon, ve_compare$level), ]
ve_compare$var_ratio <- ve_compare$VaR_sim / ve_compare$VaR_sqrt
ve_compare$es_ratio <- ve_compare$ES_sim / ve_compare$ES_sqrt

# Current vs unconditional volatility, for interpreting the comparison.
uncond_vol <- vapply(garch_fits, function(g) {
  if (g$alpha + g$beta < 0.99) sqrt(g$omega / (1 - g$alpha - g$beta))
  else NA_real_
}, numeric(1))
current_vol <- vapply(garch_fits,
                      function(g) sqrt(g$sigma2_forecast), numeric(1))

plot_both("multi_horizon_var", 1000, 650, function() {
  par(mar = c(4, 4, 2, 1))
  d99 <- ve_compare[ve_compare$level == 0.99, ]
  d95 <- ve_compare[ve_compare$level == 0.95, ]
  plot(d99$horizon, d99$VaR_sim, type = "b", pch = 16L,
       col = "firebrick", lwd = 1.6,
       xlab = "Horizon (trading days)", ylab = "VaR (%)",
       main = "Multi-horizon VaR: path simulation vs square-root-of-time",
       ylim = c(0, max(d99$VaR_sim, d99$VaR_sqrt) * 1.05))
  lines(d99$horizon, d99$VaR_sqrt, type = "b", pch = 1L,
        col = "firebrick", lty = 2L)
  lines(d95$horizon, d95$VaR_sim, type = "b", pch = 16L,
        col = "darkorange", lwd = 1.6)
  lines(d95$horizon, d95$VaR_sqrt, type = "b", pch = 1L,
        col = "darkorange", lty = 2L)
  legend("topleft",
         legend = c("VaR 99% simulated", "VaR 99% sqrt-of-time",
                    "VaR 95% simulated", "VaR 95% sqrt-of-time"),
         col = c("firebrick", "firebrick", "darkorange", "darkorange"),
         lty = c(1L, 2L, 1L, 2L), pch = c(16L, 1L, 16L, 1L),
         bty = "n", cex = 0.85)
})

# ==========================================================================
# 4. Stress-period subsamples
# ==========================================================================
cat("Computing stress-period subsamples...\n")
windows <- list(
  "2020 (COVID crash)" = c(as.Date("2020-01-01"), as.Date("2020-12-31")),
  "2022 (bear market)" = c(as.Date("2022-01-01"), as.Date("2022-12-31"))
)
stress <- list()
stress[["Full sample"]] <- subsample_stats(
  returns_common, z, u_par, rep(TRUE, n_common), weights)
for (nm in names(windows)) {
  w <- windows[[nm]]
  stress[[nm]] <- subsample_stats(
    returns_common, z, u_par,
    returns_common$date >= w[1L] & returns_common$date <= w[2L], weights)
}
exc_rates <- exception_rates_by_window(fc, windows)

# Rolling 63-day realized volatility and return correlation (figure).
roll_n <- 63L
port_all <- as.numeric(r %*% weights)
roll_vol <- roll_cor <- rep(NA_real_, n)
for (t in roll_n:n) {
  idx <- (t - roll_n + 1L):t
  roll_vol[t] <- sd(port_all[idx]) * sqrt(252)
  roll_cor[t] <- cor(r[idx, 1L], r[idx, 2L])
}
plot_both("stress_rolling_vol_correlation", 1150, 750, function() {
  par(mfrow = c(2L, 1L), mar = c(3, 4, 2, 1))
  plot(returns$date, roll_vol, type = "l", col = "firebrick", lwd = 1.3,
       xlab = "", ylab = "Annualized vol (%)",
       main = "Rolling 63-day realized volatility, 50/50 portfolio")
  shade_windows()
  plot(returns$date, roll_cor, type = "l", col = "steelblue", lwd = 1.3,
       xlab = "", ylab = "Correlation",
       main = "Rolling 63-day return correlation, SPXL vs JPM")
  shade_windows()
  abline(h = stress[["Full sample"]]$cor_returns, col = "gray30",
         lty = 2L)
})

# ==========================================================================
# Summary document
# ==========================================================================
fmt <- function(x, d = 3L) formatC(x, format = "f", digits = d)
pct <- function(x, d = 2L) sprintf("%.*f%%", d, 100 * x)
total_seconds <- proc.time()[["elapsed"]] - t_start

bt_row <- function(level) {
  b <- bt_tests[[as.character(100 * level)]]
  sprintf(paste0("| %.0f%% | %d | %.1f | %s | %.2f | %.3f | %.2f | %.3f ",
                 "| %.2f | %.3f | %s |"),
          100 * level, b$cc$kupiec$exceptions, b$cc$kupiec$expected,
          pct(b$cc$kupiec$observed_rate),
          b$cc$kupiec$statistic, b$cc$kupiec$p_value,
          b$cc$independence$statistic, b$cc$independence$p_value,
          b$cc$statistic, b$cc$p_value, b$traffic$zone)
}

year_rows <- apply(exc_by_year, 1L, function(row) {
  sprintf("| %s | %s | %s | %s | %s | %s |", row[["year"]], row[["n"]],
          row[["exc_95"]], pct(as.numeric(row[["rate_95"]])),
          row[["exc_99"]], pct(as.numeric(row[["rate_99"]])))
})

copula_counts <- table(bt$refits$copula)
copula_labels <- c(gaussian = "Gaussian copula",
                   student_t = "Student-t copula")
copula_mix <- paste(sprintf("%s selected in %d of %d refits",
                            copula_labels[names(copula_counts)],
                            as.integer(copula_counts), nrow(bt$refits)),
                    collapse = "; ")

horizon_rows <- apply(ve_compare, 1L, function(row) {
  sprintf("| %s | %.0f%% | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |",
          row[["horizon"]], 100 * as.numeric(row[["level"]]),
          as.numeric(row[["VaR_sim"]]), as.numeric(row[["VaR_sqrt"]]),
          as.numeric(row[["var_ratio"]]),
          as.numeric(row[["ES_sim"]]), as.numeric(row[["ES_sqrt"]]),
          as.numeric(row[["es_ratio"]]))
})

stress_row <- function(nm) {
  s <- stress[[nm]]
  sprintf(paste0("| %s | %d | %.1f | %.1f | %.1f | %.3f | %.3f | %.3f ",
                 "| %.3f | %s | %.3f | %s | %s |"),
          nm, s$n, s$ann_vol_1, s$ann_vol_2, s$ann_vol_port,
          s$cor_returns, s$cor_std_resid, s$chi_95,
          s$joint_lower_5pct,
          if (is.finite(s$copula_rho)) fmt(s$copula_rho) else "-",
          s$copula_tail_dep,
          if (is.finite(s$copula_nu)) fmt(s$copula_nu, 2L) else "-",
          sprintf("%.2f%% on %s", s$worst_port_return, s$worst_day))
}

exc_rate_rows <- apply(exc_rates, 1L, function(row) {
  sprintf("| %s | %s | %s | %s | %s | %s |", row[["window"]],
          row[["n_inside"]], row[["exceptions_95"]],
          pct(as.numeric(row[["rate_95"]])),
          row[["exceptions_99"]],
          pct(as.numeric(row[["rate_99"]])))
})

cl99 <- bt_tests[["99"]]$clustering
cl95 <- bt_tests[["95"]]$clustering
rho_max_i <- which.max(dcc$rho)
rho_min_i <- which.min(dcc$rho)
d10 <- ve_compare[ve_compare$horizon == 10L, ]

summary_lines <- c(
  "# Extended results summary",
  "",
  sprintf("**Data provenance:** %s", provenance),
  "",
  paste("Returns are percentage log returns. Portfolio weights are 50/50",
        "(rebalanced daily). All figures below are computed from the",
        "historical sample above except where a simulation is stated;",
        "simulated quantities are labeled as such."),
  "",
  "## 1. Out-of-sample VaR backtesting",
  "",
  sprintf(paste0("Scheme: expanding estimation window starting with %d ",
                 "returns; full re-estimation (AR order, GARCH(1,1), ",
                 "marginals, copula family by AIC) every %d trading ",
                 "days (%d refits; %s); conditional mean and GARCH ",
                 "volatility updated daily between refits. Each VaR ",
                 "forecast is the empirical quantile of %s simulated ",
                 "next-day portfolio returns (common random numbers ",
                 "across refits). Forecasts run %s to %s (%d days). ",
                 "Daily forecasts and exceptions: ",
                 "`results/backtest_daily.csv`."),
          bt$initial_window, bt$refit_every, nrow(bt$refits), copula_mix,
          format(bt$n_sim, big.mark = ","), min(fc$date), max(fc$date),
          nrow(fc)),
  "",
  paste0("| Level | Exceptions | Expected | Observed rate | Kupiec LR | p ",
         "| Christoffersen LR_ind | p | Conditional coverage LR | p ",
         "| Traffic light |"),
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
  bt_row(0.95),
  bt_row(0.99),
  "",
  sprintf(paste0("Traffic-light zones use the Basel cumulative-binomial ",
                 "rule (green < 95%%, yellow < 99.99%%), which reproduces ",
                 "the published Basel table at 250 forecasts / 99%%; ",
                 "applied here at %d forecasts. At 95%% the zone is ",
                 "reported on the same rule for reference — Basel ",
                 "zones are formally defined only for 99%% VaR."),
          nrow(fc)),
  "",
  sprintf(paste0("Exception clustering: at 99%%, %d exceptions, longest ",
                 "run %d days, %d arriving within 5 trading days of ",
                 "the previous exception, mean gap %s trading days ",
                 "(expected gap under independence: 100). At 95%%, %d ",
                 "exceptions, longest run %d, %d within 5 days of the ",
                 "previous, mean gap %s (expected 20). Transition ",
                 "counts at 99%%: n00=%d, n01=%d, n10=%d, n11=%d."),
          cl99$count, cl99$max_run, cl99$within_5_days,
          if (is.finite(cl99$mean_gap)) fmt(cl99$mean_gap, 1L) else "-",
          cl95$count, cl95$max_run, cl95$within_5_days,
          if (is.finite(cl95$mean_gap)) fmt(cl95$mean_gap, 1L) else "-",
          bt_tests[["99"]]$cc$independence$n00,
          bt_tests[["99"]]$cc$independence$n01,
          bt_tests[["99"]]$cc$independence$n10,
          bt_tests[["99"]]$cc$independence$n11),
  "",
  "Exceptions by calendar year (first and last years are partial):",
  "",
  "| Year | Forecasts | Exc. 95% | Rate | Exc. 99% | Rate |",
  "|---|---:|---:|---:|---:|---:|",
  year_rows,
  "",
  paste0("Figure: `results/backtest_var_exceptions.png` (forecasts vs ",
         "realized returns; cumulative 99% exceptions vs expected)."),
  "",
  "## 2. Dynamic conditional correlation",
  "",
  sprintf(paste0("DCC(1,1) on full-sample standardized residuals ",
                 "(%d observations, %s to %s; historical data, ",
                 "full-sample GARCH filter): a = %.4f, b = %.4f, ",
                 "a + b = %.4f. The implied correlation path ranges ",
                 "from %.3f (%s) to %.3f (%s), mean %.3f, sd %.3f. ",
                 "Path saved to `results/dcc_correlation_path.csv`; ",
                 "figure `results/dcc_correlation_path.png`."),
          n_common, min(dates_common), max(dates_common),
          dcc$a, dcc$b, dcc$persistence,
          min(dcc$rho), dates_common[rho_min_i],
          max(dcc$rho), dates_common[rho_max_i],
          mean(dcc$rho), sd(dcc$rho)),
  "",
  "Fit comparison — read the comparability notes before the numbers:",
  "",
  paste0("| Model | Parameters | Log-likelihood | AIC | Basis |"),
  "|---|---:|---:|---:|---|",
  sprintf("| Static correlation | 1 | %.2f | %.1f | Gaussian quasi-likelihood on standardized residuals |",
          static_corr$loglik, static_corr$aic),
  sprintf("| DCC(1,1) | 2 | %.2f | %.1f | Same quasi-likelihood, same residuals — comparable to the row above |",
          dcc$loglik, dcc$aic),
  sprintf("| Static Gaussian copula | 1 | %.2f | %.1f | Copula density on PIT uniforms |",
          cop_gauss$loglik, cop_gauss$aic),
  sprintf("| Gaussian copula, DCC rho path (plug-in) | 2 | %.2f | %.1f | Copula density on the same PIT uniforms — comparable to the copula rows |",
          dcc_cop_ll, -2 * dcc_cop_ll + 4),
  sprintf("| Static Student-t copula | 2 | %.2f | %.1f | Copula density on the same PIT uniforms |",
          cop_t$loglik, cop_t$aic),
  "",
  paste0("The quasi-likelihood rows and the copula-density rows are on ",
         "different data transformations and must not be compared ",
         "across blocks. Within blocks: DCC vs static correlation ",
         "tests whether correlation dynamics exist at all; the copula ",
         "block compares dynamic-but-Gaussian dependence against ",
         "static-but-tail-dependent (t) dependence on equal footing. ",
         "The DCC rho path in the copula block is plugged in from the ",
         "quasi-likelihood step, not re-estimated on the uniforms."),
  "",
  sprintf(paste0("Implied conditional VaR (weekly grid, %d dates; same ",
                 "marginals, means and volatilities throughout, so only ",
                 "dependence differs; simulated, 50,000 draws per date, ",
                 "common random numbers): mean VaR99 is %.3f%% under ",
                 "the static t copula, %.3f%% under the static Gaussian ",
                 "copula and %.3f%% under DCC. The DCC-minus-static-t ",
                 "VaR99 difference averages %+.3f pp (mean absolute ",
                 "difference %.3f pp, range [%+.3f, %+.3f] pp); in 2020 ",
                 "it averages %+.3f pp and in 2022 %+.3f pp. At 95%% ",
                 "the mean difference is %+.3f pp. Figure: ",
                 "`results/dcc_var_difference.png`."),
          length(grid),
          mean(var_static_t[, "var_99"]), mean(var_static_g[, "var_99"]),
          mean(var_dcc[, "var_99"]),
          mean(var_diff_99), mean(abs(var_diff_99)),
          min(var_diff_99), max(var_diff_99),
          mean(var_diff_99[in_window(grid_dates, "2020")]),
          mean(var_diff_99[in_window(grid_dates, "2022")]),
          mean(var_diff_95)),
  ""
)
summary_lines <- c(summary_lines,
  "## 3. Multi-horizon VaR: path simulation vs square-root-of-time",
  "",
  sprintf(paste0("Direct simulation: %s paths of the fitted AR-GARCH-",
                 "copula model from the end-of-sample state (%s), ",
                 "cumulative log returns, daily rebalancing to 50/50. ",
                 "Square-root-of-time: sqrt(h) x the simulated 1-day ",
                 "figure from the same paths. Both columns are ",
                 "simulated quantities conditional on the fitted model ",
                 "and current volatility (SPXL %.2f%%, JPM %.2f%% ",
                 "one-step-ahead). Figure: ",
                 "`results/multi_horizon_var.png`."),
          format(n_paths, big.mark = ","), max(returns$date),
          current_vol[1L], current_vol[2L]),
  "",
  "| Horizon (days) | Level | VaR sim. | VaR sqrt-time | Ratio | ES sim. | ES sqrt-time | Ratio |",
  "|---:|---:|---:|---:|---:|---:|---:|---:|",
  horizon_rows,
  "",
  sprintf(paste0("At 10 days the simulated VaR is %.3f x the ",
                 "square-root-of-time figure at 95%% and %.3f x at ",
                 "99%%. Square-root-of-time is exact only for i.i.d. ",
                 "normal returns at constant volatility. Here three ",
                 "forces pull the simulated figure away from it: ",
                 "(i) volatility dynamics -- GARCH persistence is %.3f ",
                 "(SPXL) and %.3f (JPM), so conditional variance ",
                 "mean-reverts only slowly over 10 days%s; ",
                 "(ii) fat-tailed, tail-dependent innovations ",
                 "aggregate towards normality, so extreme quantiles ",
                 "grow more slowly than sqrt(h) relative to the ",
                 "fat-tailed 1-day VaR; (iii) drift compounds linearly ",
                 "while volatility grows like sqrt(h), and scaling a ",
                 "VaR that already nets off one day of drift ",
                 "overstates that offset at longer horizons. The ",
                 "net direction is an empirical outcome of the fitted ",
                 "parameters and current volatility state, not a ",
                 "general rule: starting from unusually low volatility ",
                 "the same model can produce simulated 10-day VaR ",
                 "above the scaled figure."),
          d10$var_ratio[d10$level == 0.95],
          d10$var_ratio[d10$level == 0.99],
          garch_fits[[1L]]$alpha + garch_fits[[1L]]$beta,
          garch_fits[[2L]]$alpha + garch_fits[[2L]]$beta,
          if (is.finite(uncond_vol[2L])) {
            sprintf(paste0(" (JPM unconditional vol %.2f%% vs current ",
                           "%.2f%%; SPXL persistence is at the ",
                           "stationarity boundary, so its unconditional ",
                           "variance is not meaningfully identified)"),
                    uncond_vol[2L], current_vol[2L])
          } else {
            ""
          }),
  "",
  "## 4. Stress-period subsamples",
  "",
  paste0("Historical data. Realized volatility is the annualized ",
         "standard deviation of daily returns in the window. ",
         "Standardized-residual correlation and chi(u) use the ",
         "full-sample GARCH filter / PIT restricted to the window ",
         "(diagnostics, not re-estimation). The subsample t copula is ",
         "fitted on within-window empirical PIT; with roughly 250 ",
         "observations its nu -- and hence implied tail dependence -- ",
         "is imprecisely estimated and should be read as indicative. ",
         "chi(0.95) is the empirical P(U2 > 0.95 | U1 > 0.95); under ",
         "independence it equals 0.05. Joint lower-tail rate is ",
         "P(U1 < 0.05, U2 < 0.05); under independence, 0.0025. ",
         "Figure: `results/stress_rolling_vol_correlation.png`."),
  "",
  paste0("| Window | n | Ann. vol SPXL (%) | Ann. vol JPM (%) | ",
         "Ann. vol port. (%) | Cor. returns | Cor. std. resid. | ",
         "chi(0.95) | Joint lower 5% | t-copula rho | Tail dep. | ",
         "t-copula nu | Worst portfolio day |"),
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
  stress_row("Full sample"),
  stress_row("2020 (COVID crash)"),
  stress_row("2022 (bear market)"),
  "",
  "Backtest exception concentration in the same windows:",
  "",
  "| Window | Forecasts | Exc. 95% | Rate | Exc. 99% | Rate |",
  "|---|---:|---:|---:|---:|---:|",
  exc_rate_rows,
  "",
  sprintf(paste0("Full-sample t-copula benchmark for the subsample ",
                 "rows: rho = %.3f, nu = %.2f, tail dependence %.3f ",
                 "(parametric PIT, %d observations)."),
          cop_t$rho, cop_t$nu, cop_t$tail_dep_lower, n_common),
  "",
  "## Limitations of the extended analysis",
  "",
  paste0("- Backtest refits are monthly (every 20 trading days) with ",
         "daily volatility updating, not daily re-estimation; ",
         "parameter staleness within a block is part of what is being ",
         "tested, and a daily-refit backtest could differ slightly."),
  paste0("- The expanding window gives early data permanent weight; a ",
         "rolling window would adapt faster after regime changes but ",
         "estimate tail parameters on less data."),
  paste0("- Exception tests have low power at 99% even with this many ",
         "forecasts (under 20 expected exceptions); non-rejection is ",
         "weak evidence, and the tests say nothing about ES accuracy ",
         "or loss magnitude beyond VaR."),
  paste0("- DCC is estimated by Gaussian quasi-likelihood on ",
         "standardized residuals whose marginals are fat-tailed; the ",
         "copula-block comparison mitigates but does not eliminate ",
         "the resulting specification tension. A DCC-t or copula-DCC ",
         "hybrid is the natural next step."),
  paste0("- Multi-horizon paths hold parameters and copula dependence ",
         "fixed over the horizon and ignore parameter uncertainty; ",
         "SPXL persistence at the 0.999 boundary makes its variance ",
         "path over 10-20 days especially model-dependent."),
  paste0("- Stress windows are calendar years chosen ex post; ",
         "subsample tail-dependence estimates on ~250 observations ",
         "are noisy, and full-sample filtering leaks a small amount ",
         "of future information into the standardized residuals used ",
         "for window diagnostics."),
  "",
  sprintf("Generated %s with %s. Extended script runtime %.1f s (backtest %.1f s).",
          format(Sys.Date(), "%Y-%m-%d"), R.version.string,
          total_seconds, bt_seconds)
)
writeLines(summary_lines, file.path("results", "extended_summary.md"))
cat(paste(summary_lines, collapse = "\n"), "\n")
cat(sprintf("\nExtended analysis finished in %.1f s\n", total_seconds))
