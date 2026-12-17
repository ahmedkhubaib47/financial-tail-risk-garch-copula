#!/usr/bin/env Rscript
# Financial time-series and tail-risk analysis: AR-GARCH filtering,
# copula dependence, and next-day portfolio VaR / Expected Shortfall.
#
# Usage (from the repository root):  Rscript scripts/run_analysis.R
# Outputs: results/summary.md and figures in results/ (PNG + SVG).
# Data: Yahoo Finance adjusted close for SPXL and JPM (cached in data/raw/).
# If the download fails, a documented simulation fallback is used and all
# results are labeled as simulated.

set.seed(20261214L)
source(file.path("R", "garch.R"))
source(file.path("R", "copula.R"))
source(file.path("R", "data.R"))
source(file.path("R", "risk.R"))

dir.create("results", showWarnings = FALSE)
symbols <- c("SPXL", "JPM")
labels <- c("SPXL (asset 1)", "JPM (asset 2)")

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

asset_returns <- list(returns$asset1, returns$asset2)

# ---- AR mean selection + GARCH(1,1) -------------------------------------
ar_fits <- lapply(asset_returns, select_ar, p_max = 5L)
garch_norm <- lapply(ar_fits, function(f) fit_garch11(f$residuals, "norm"))
garch_t <- lapply(ar_fits, function(f) fit_garch11(f$residuals, "t"))
# Innovation distribution chosen per asset by AIC.
garch_fits <- lapply(seq_len(2L), function(j) {
  if (garch_t[[j]]$aic < garch_norm[[j]]$aic) garch_t[[j]] else garch_norm[[j]]
})

# Standardized residuals on a common sample for the copula stage.
z <- cbind(garch_fits[[1L]]$std_resid, garch_fits[[2L]]$std_resid)
# AR residuals may start at different dates if orders differ; align on the
# shorter series by trimming the head of the longer one.
n_common <- min(nrow(z), length(garch_fits[[1L]]$std_resid),
                length(garch_fits[[2L]]$std_resid))
z1 <- tail(garch_fits[[1L]]$std_resid, n_common)
z2 <- tail(garch_fits[[2L]]$std_resid, n_common)

diagnostics <- lapply(list(z1, z2), function(zz) {
  list(
    lb_z = Box.test(zz, lag = 20L, type = "Ljung-Box"),
    lb_z2 = Box.test(zz^2, lag = 20L, type = "Ljung-Box"),
    skewness = mean((zz - mean(zz))^3) / sd(zz)^3,
    kurtosis = mean((zz - mean(zz))^4) / sd(zz)^4
  )
})

# ---- Marginals + copula --------------------------------------------------
marginals <- list(fit_marginal(z1), fit_marginal(z2))
# PIT under fitted scaled-t marginals (parametric) ...
u_par <- cbind(pit_t(z1, marginals[[1L]]$student_t),
               pit_t(z2, marginals[[2L]]$student_t))
# ... and empirical PIT as a robustness check.
u_emp <- cbind(pit_empirical(z1), pit_empirical(z2))

cop_gauss <- fit_gaussian_copula(u_par[, 1L], u_par[, 2L])
cop_t <- fit_t_copula(u_par[, 1L], u_par[, 2L])
cop_gauss_emp <- fit_gaussian_copula(u_emp[, 1L], u_emp[, 2L])
cop_t_emp <- fit_t_copula(u_emp[, 1L], u_emp[, 2L])
copula_fit <- if (cop_t$aic < cop_gauss$aic) cop_t else cop_gauss

# ---- Next-day joint simulation, VaR/ES, bootstrap ------------------------
weights <- c(0.5, 0.5)
n_sim <- 200000L
sim <- simulate_next_day(
  n_sim, copula_fit, marginals, garch_fits,
  mean_forecasts = c(ar_fits[[1L]]$mean_forecast,
                     ar_fits[[2L]]$mean_forecast))
port_sim <- as.numeric(sim %*% weights)
port_hist <- as.numeric(cbind(returns$asset1, returns$asset2) %*% weights)

ve_model <- var_es(port_sim)
ve_hist <- var_es(port_hist)
boot_model <- bootstrap_var_es(port_sim, B = 2000L)
boot_hist <- bootstrap_var_es(port_hist, B = 2000L)

# ---- Figures --------------------------------------------------------------
plot_both <- function(filename, width, height, draw) {
  png(file.path("results", paste0(filename, ".png")),
      width = width, height = height, res = 130)
  draw(); dev.off()
  svg(file.path("results", paste0(filename, ".svg")),
      width = width / 130, height = height / 130)
  draw(); dev.off()
}

plot_both("returns_and_volatility", 1100, 700, function() {
  par(mfrow = c(2L, 1L), mar = c(3, 4, 2, 1))
  for (j in 1:2) {
    r <- asset_returns[[j]]
    sig <- garch_fits[[j]]$sigma
    plot(tail(returns$date, length(r)), r, type = "l", col = "gray40",
         xlab = "", ylab = "Return (%)",
         main = sprintf("%s daily returns and GARCH(1,1) volatility", labels[j]))
    lines(tail(returns$date, length(sig)), 2 * sig, col = "firebrick")
    lines(tail(returns$date, length(sig)), -2 * sig, col = "firebrick")
  }
})

plot_both("acf_standardised_residuals", 1100, 700, function() {
  par(mfrow = c(2L, 2L), mar = c(3, 4, 2, 1))
  for (j in 1:2) {
    zz <- list(z1, z2)[[j]]
    acf(zz, lag.max = 30L, main = sprintf("%s: ACF of standardized residuals", labels[j]))
    acf(zz^2, lag.max = 30L, main = sprintf("%s: ACF of squared std. residuals", labels[j]))
  }
})

plot_both("pit_scatter", 800, 800, function() {
  # Subsample for plotting only (keeps the SVG figure a reasonable
  # size); all estimation uses the full sample.
  set.seed(20261214L)
  idx <- sort(sample.int(nrow(u_par), min(1200L, nrow(u_par))))
  plot(u_par[idx, 1L], u_par[idx, 2L], pch = 16L, cex = 0.45,
       col = rgb(0.1, 0.25, 0.55, 0.45),
       xlab = "PIT, SPXL standardized residuals",
       ylab = "PIT, JPM standardized residuals",
       main = "Copula observations (parametric PIT)",
       sub = sprintf("%d of %d observations plotted",
                     length(idx), nrow(u_par)))
})

plot_both("simulated_portfolio_returns", 1000, 650, function() {
  hist(port_sim, breaks = 120L, col = "steelblue", border = "white",
       xlab = "Simulated next-day portfolio return (%)", main = "",
       xlim = quantile(port_sim, c(0.0005, 0.9995)))
  abline(v = -ve_model$VaR[1L], col = "darkorange", lwd = 2)
  abline(v = -ve_model$VaR[2L], col = "firebrick", lwd = 2)
  legend("topright", legend = c("VaR 95%", "VaR 99%"),
         col = c("darkorange", "firebrick"), lwd = 2, bty = "n")
  title("Model-implied next-day portfolio return distribution (50/50)")
})

# ---- Summary --------------------------------------------------------------
fmt <- function(x, d = 4L) formatC(x, format = "f", digits = d)
garch_row <- function(j) {
  g <- garch_fits[[j]]
  sprintf("| %s | AR(%d) | %s | %.5f | %.4f | %.4f | %.4f | %s | %.1f |",
          labels[j], ar_fits[[j]]$order, g$dist, g$omega, g$alpha, g$beta,
          g$alpha + g$beta,
          if (is.finite(g$nu)) fmt(g$nu, 2L) else "-",
          g$aic)
}
ve_row <- function(ve, boot, level) {
  b_var <- boot[boot$level == level & boot$measure == "VaR", ]
  b_es <- boot[boot$level == level & boot$measure == "ES", ]
  sprintf("| %.0f%% | %.3f | [%.3f, %.3f] | %.3f | [%.3f, %.3f] |",
          100 * level,
          ve$VaR[ve$level == level], b_var$ci_lower, b_var$ci_upper,
          ve$ES[ve$level == level], b_es$ci_lower, b_es$ci_upper)
}

summary_lines <- c(
  "# Results summary",
  "",
  sprintf("**Data provenance:** %s", provenance),
  "",
  "Returns are percentage log returns. Portfolio weights are 50/50.",
  "",
  "## AR-GARCH(1,1) estimates",
  "",
  "| Asset | Mean model | Innovations | omega | alpha | beta | alpha+beta | nu | AIC |",
  "|---|---|---|---:|---:|---:|---:|---:|---:|",
  garch_row(1L), garch_row(2L),
  "",
  sprintf("Normal-innovation AIC for comparison: SPXL %.1f, JPM %.1f.",
          garch_norm[[1L]]$aic, garch_norm[[2L]]$aic),
  sprintf("One-step-ahead volatility forecasts: SPXL %.3f%%, JPM %.3f%%.",
          sqrt(garch_fits[[1L]]$sigma2_forecast),
          sqrt(garch_fits[[2L]]$sigma2_forecast)),
  "",
  "## Standardized-residual diagnostics (Ljung-Box, 20 lags)",
  "",
  "| Asset | LB(z) stat | p | LB(z^2) stat | p | Skewness | Kurtosis |",
  "|---|---:|---:|---:|---:|---:|---:|",
  sprintf("| %s | %.2f | %.3f | %.2f | %.3f | %.3f | %.2f |", labels[1L],
          diagnostics[[1L]]$lb_z$statistic, diagnostics[[1L]]$lb_z$p.value,
          diagnostics[[1L]]$lb_z2$statistic, diagnostics[[1L]]$lb_z2$p.value,
          diagnostics[[1L]]$skewness, diagnostics[[1L]]$kurtosis),
  sprintf("| %s | %.2f | %.3f | %.2f | %.3f | %.3f | %.2f |", labels[2L],
          diagnostics[[2L]]$lb_z$statistic, diagnostics[[2L]]$lb_z$p.value,
          diagnostics[[2L]]$lb_z2$statistic, diagnostics[[2L]]$lb_z2$p.value,
          diagnostics[[2L]]$skewness, diagnostics[[2L]]$kurtosis),
  "",
  "## Marginal fits for standardized residuals",
  "",
  "| Asset | Normal AIC | Scaled-t AIC | t df | t scale |",
  "|---|---:|---:|---:|---:|",
  sprintf("| %s | %.1f | %.1f | %.2f | %.4f |", labels[1L],
          marginals[[1L]]$normal$aic, marginals[[1L]]$student_t$aic,
          marginals[[1L]]$student_t$nu, marginals[[1L]]$student_t$scale),
  sprintf("| %s | %.1f | %.1f | %.2f | %.4f |", labels[2L],
          marginals[[2L]]$normal$aic, marginals[[2L]]$student_t$aic,
          marginals[[2L]]$student_t$nu, marginals[[2L]]$student_t$scale),
  "",
  "## Copula fits (parametric PIT; empirical PIT in parentheses)",
  "",
  "| Copula | rho | nu | Log-likelihood | AIC | Tail dependence |",
  "|---|---:|---:|---:|---:|---:|",
  sprintf("| Gaussian | %.4f (%.4f) | - | %.2f | %.1f (%.1f) | 0 |",
          cop_gauss$rho, cop_gauss_emp$rho, cop_gauss$loglik,
          cop_gauss$aic, cop_gauss_emp$aic),
  sprintf("| Student-t | %.4f (%.4f) | %.2f (%.2f) | %.2f | %.1f (%.1f) | %.4f |",
          cop_t$rho, cop_t_emp$rho, cop_t$nu, cop_t_emp$nu, cop_t$loglik,
          cop_t$aic, cop_t_emp$aic, cop_t$tail_dep_lower),
  "",
  sprintf("Selected copula by AIC: **%s**.",
          if (copula_fit$family == "student_t") "Student-t" else "Gaussian"),
  "",
  "## Next-day portfolio VaR / ES, model-implied (losses in %)",
  "",
  sprintf("From %s simulated joint returns; bootstrap CIs measure Monte Carlo uncertainty.",
          format(n_sim, big.mark = ",")),
  "",
  "| Level | VaR | 95% CI | ES | 95% CI |",
  "|---|---:|---|---:|---|",
  ve_row(ve_model, boot_model, 0.95),
  ve_row(ve_model, boot_model, 0.99),
  "",
  "## Historical (unconditional) portfolio VaR / ES for comparison",
  "",
  "Empirical quantiles of realized 50/50 portfolio returns over the full",
  "sample; bootstrap CIs measure sampling uncertainty. These are not",
  "conditional on current volatility and are not directly comparable to",
  "the next-day model figures.",
  "",
  "| Level | VaR | 95% CI | ES | 95% CI |",
  "|---|---:|---|---:|---|",
  ve_row(ve_hist, boot_hist, 0.95),
  ve_row(ve_hist, boot_hist, 0.99),
  "",
  "## Extended analysis",
  "",
  paste("Out-of-sample VaR backtesting, DCC(1,1) dynamic correlation,",
        "multi-horizon (10-day) VaR and 2020/2022 stress-period",
        "subsamples are in `results/extended_summary.md`, generated by",
        "`scripts/run_extended_analysis.R`."),
  "",
  sprintf("Generated %s with %s.", format(Sys.Date(), "%Y-%m-%d"),
          R.version.string)
)
writeLines(summary_lines, file.path("results", "summary.md"))
cat(paste(summary_lines, collapse = "\n"), "\n")
