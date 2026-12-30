# Financial Time-Series and Tail Risk Modeling

Ahmed Khubaib — MS in Quantitative Risk Analysis and Management, Georgia State University (expected May 2027); BSc (Hons) Management Science, LUMS

## Abstract

This repository reconstructs a financial econometrics study that combines AR-GARCH(1,1) volatility modeling with Gaussian and Student-t copula dependence modeling to estimate joint tail risk for a 50/50 SPXL/JPM portfolio, using daily Yahoo Finance adjusted-close data from 2016-12-16 to 2026-12-14 (2,511 percentage log returns), and extends it with out-of-sample VaR backtesting, dynamic conditional correlation, multi-horizon VaR, and stress-period analysis. Student-t innovations and a Student-t copula (rho = 0.605, nu = 5.16, implied tail dependence 0.263) are selected by AIC over normal and Gaussian alternatives; next-day model VaR/ES for the portfolio are 3.96%/5.95% at 95% and 7.04%/9.51% at 99%, conditional on elevated end-of-sample volatility. In 1,761 rolling out-of-sample forecasts, 99% VaR is approximately calibrated (24 exceptions, 1.36% against 1% nominal; Kupiec p = 0.147) while 95% VaR is rejected (114 exceptions, 6.47% against 5%; Kupiec p = 0.007). DCC(1,1) estimates (a = 0.059, b = 0.925) show strongly time-varying correlation, and direct path simulation puts 10-day VaR99 at 19.73% against 22.19% under square-root-of-time scaling.

Financial econometrics project combining univariate volatility modeling with copula-based dependence modeling to estimate joint tail risk — Value at Risk (VaR) and Expected Shortfall (ES) — for a two-asset portfolio, with out-of-sample VaR backtesting, dynamic conditional correlation (DCC), multi-horizon VaR, and stress-period analysis.

## Research question and contribution

Marginal risk models describe each asset in isolation, but portfolio losses in a crisis are driven by dependence in the tails. Combining GARCH-filtered marginals with a copula captures both volatility clustering and joint extreme movements. The extended analysis then asks the harder questions: would this model's VaR forecasts actually have covered realized losses out of sample, is dependence itself dynamic, what does 10-day risk look like beyond the square-root-of-time rule, and how do the estimates behave in the 2020 and 2022 stress periods?

The contribution is an end-to-end, estimator-level treatment of joint tail risk — AR selection, GARCH maximum likelihood, marginal and copula selection, simulation-based VaR/ES — followed by the validation steps such a model requires in practice: rolling out-of-sample backtesting with coverage and independence tests, a dynamic-correlation alternative, horizon scaling checked by path simulation, and stress-period subsamples. All estimators are implemented in base R and checked by parameter-recovery tests.

## Data

**Historical market data** for the results below: Yahoo Finance adjusted close for SPXL and JPM, daily, 2016-12-16 to 2026-12-14 (2,511 percentage log returns). Downloaded prices are cached under `data/raw/` (git-ignored). If the download is unavailable, the analysis scripts fall back to a documented bivariate AR-GARCH-copula simulation (`R/data.R`) and label every result as simulated. SPXL/JPM are the tickers from the original analysis, subject to confirmation against the original report. Simulated quantities (Monte Carlo VaR/ES, path simulation) are labeled as such wherever they appear; everything else is computed from the historical sample.

**Access and licensing.** Prices are retrieved from Yahoo Finance by `R/data.R` and cached under `data/raw/` (git-ignored); the downloaded price history is not redistributed in this repository and remains subject to Yahoo's terms of use. If the download is unavailable, the scripts fall back to a documented simulation and label every result as simulated; that fallback was not used for the results reported here.

## Methodology

Core model (`scripts/run_analysis.R`):

- Daily percentage log-return construction
- AR order selection by AIC (orders 0–5, common estimation sample) for the conditional mean
- GARCH(1,1) maximum likelihood, implemented directly in base R (`R/garch.R`) — normal and Student-t innovations compared by AIC
- Standardized-residual diagnostics: Ljung-Box tests on residuals and squared residuals, ACF plots, skewness/kurtosis
- Marginal distribution estimation for standardized residuals (normal vs scaled Student-t)
- Gaussian and Student-t copula MLE on probability-integral-transformed residuals, with an empirical-PIT robustness check
- Joint next-day return simulation (200,000 draws) from the selected copula, marginals, GARCH volatility forecasts and AR mean forecasts
- Portfolio (50/50) VaR and Expected Shortfall at 95% and 99%
- Bootstrap confidence intervals (Monte Carlo uncertainty for model figures; sampling uncertainty for historical figures)

Extended analysis (`scripts/run_extended_analysis.R`):

- **VaR backtesting** (`R/backtesting.R`): rolling one-day-ahead VaR forecasts for the 50/50 portfolio at 95% and 99%, 2019-12-11 to 2026-12-14 (1,761 forecasts). Expanding estimation window from 750 returns; full re-estimation (AR order, GARCH, marginals, copula family by AIC) every 20 trading days (89 refits), with conditional mean and GARCH volatility updated daily between refits — a documented approximation to daily refitting. Each forecast is the empirical quantile of 50,000 simulated next-day returns (common random numbers across refits). Kupiec unconditional-coverage, Christoffersen independence and conditional-coverage tests, Basel traffic-light zones, and exception clustering diagnostics.
- **Dynamic conditional correlation** (`R/dcc.R`): Engle's DCC(1,1), own implementation via `optim`, estimated in two steps on the standardized residuals (Gaussian quasi-likelihood, correlation targeting). Compared against static correlation on the same quasi-likelihood, and against the static Student-t copula on a like-for-like copula-density basis (same PIT uniforms; a Gaussian copula carrying the DCC correlation path). Implied conditional VaR paths under each dependence specification on a weekly grid, holding marginals, means and volatilities fixed.
- **Multi-horizon VaR** (`R/multi_horizon.R`): 1/2/5/10/20-day VaR and ES by direct path simulation of the AR-GARCH-copula model (200,000 paths, cumulative log returns, daily rebalancing), contrasted with square-root-of-time scaling of the simulated 1-day figures.
- **Stress-period subsamples** (`R/stress.R`): 2020 (COVID crash) and 2022 (bear market) vs full sample — realized volatility, return and standardized-residual correlation, empirical tail dependence chi(0.95), joint lower-tail rates, subsample t-copula fits, and the concentration of backtest exceptions in those windows.

## Results

Core model, from `results/summary.md` (generated by the analysis script; figures in `results/`):

- **Mean/volatility:** AR(5) selected for both assets. Student-t innovations were preferred to normal innovations by AIC for both (SPXL 11,911.8 vs 12,105.3; JPM 8,862.9 vs 9,127.7). GARCH persistence alpha+beta is 0.999 for SPXL (at the stationarity boundary — expected for a 3x leveraged ETF, and a reason to treat its long-horizon variance forecasts cautiously) and 0.964 for JPM. Innovation df estimates are 5.33 (SPXL) and 4.64 (JPM): heavy tails remain after volatility filtering.
- **Diagnostics:** squared standardized residuals show no remaining ARCH effect (Ljung-Box p = 0.65 SPXL, 0.99 JPM), so the variance equation adequately captures conditional variance. Residual levels still show some autocorrelation (p < 0.01 for both), so the AR mean specification is not fully adequate (see Limitations). Standardized residuals remain fat-tailed (kurtosis 6.4 and 8.0) and SPXL residuals are left-skewed (-1.01).
- **Marginals:** the scaled Student-t is preferred to the normal for both assets (AIC gaps of roughly 224 and 271 points).
- **Copula:** Student-t copula selected over Gaussian (AIC -1,191.2 vs -1,100.5), rho = 0.605, nu = 5.16, implied tail dependence 0.263. The Gaussian copula's zero tail dependence is rejected by the data. Empirical-PIT estimates are nearly identical (rho 0.605, nu 5.32), so the conclusion is not an artifact of the parametric PIT.
- **Next-day model VaR/ES (50/50 portfolio, losses in %):** VaR95 = 3.96%, ES95 = 5.95%, VaR99 = 7.04%, ES99 = 9.51%. These are conditional on end-of-sample volatility forecasts (SPXL 4.65%, JPM 1.73%), which are elevated relative to the full sample.
- **Historical comparison:** unconditional empirical VaR95 = 3.70%, ES95 = 6.03%, VaR99 = 6.95%, ES99 = 10.66%, with wide bootstrap intervals at 99% (ES99 CI [8.41, 13.14]). The model and historical figures answer different questions (conditional next-day vs unconditional full-sample) and are reported side by side rather than blended.

Extended analysis, from `results/extended_summary.md`:

- **Backtesting:** at 99%, 24 exceptions in 1,761 forecasts (1.36% vs 1% nominal; expected 17.6) — Kupiec LR = 2.10 (p = 0.147), Christoffersen independence LR = 0.93 (p = 0.336), conditional coverage LR = 3.03 (p = 0.220), Basel traffic light **green**. At 95% the model is rejected: 114 exceptions (6.47% vs 5% nominal; expected 88.1), Kupiec p = 0.007, independence p = 0.043, conditional coverage p = 0.003, traffic light **yellow** on the same cumulative-binomial rule. In other words, the model is approximately calibrated at the 99% level, but its 95% VaR is systematically too low and its 95% exceptions cluster (39 of 114 arrived within 5 trading days of the previous one; longest run 3 days). The t copula was selected at every one of the 89 refits. Daily forecasts: `results/backtest_daily.csv`; figure `results/backtest_var_exceptions.png`.
- **DCC:** a = 0.059, b = 0.925 (persistence 0.984). The conditional correlation path ranges from 0.029 (2026-06-24) to 0.904 (2018-03-27), mean 0.582, sd 0.162 — dependence is strongly time-varying around the static estimate. On the Gaussian quasi-likelihood, DCC improves substantially on static correlation (log-likelihood 626.9 vs 531.5). On the like-for-like copula-density basis, a Gaussian copula carrying the DCC path (log-likelihood 622.9) also improves on the static t copula (597.6) and static Gaussian copula (551.3): in this sample, dynamic correlation captures more of the dependence structure than static tail dependence does. The two likelihood blocks are on different transformations and are not compared across blocks. Implied VaR99 (weekly grid, dependence only varying) averages 5.17% under DCC vs 5.30% under the static t copula; the difference ranges from -1.20 to +1.48 percentage points, so the choice of dependence model matters most exactly when correlation is moving. Figures: `results/dcc_correlation_path.png`, `results/dcc_var_difference.png`.
- **Multi-horizon VaR (simulated, from end-of-sample state):** 10-day VaR95 = 11.24% and VaR99 = 19.73% by direct path simulation, vs 12.49% and 22.19% by square-root-of-time scaling — ratios of 0.90 and 0.89 (ES ratios 0.90 and 0.89). Square-root-of-time overstates 10-day risk here by roughly 11% at 99%, mainly because fat-tailed, tail-dependent daily innovations aggregate toward normality, so extreme quantiles grow more slowly than sqrt(h) relative to the fat-tailed 1-day VaR; drift compounding linearly while volatility grows like sqrt(h) contributes in the same direction, while near-unit GARCH persistence (0.999 SPXL, 0.964 JPM) limits volatility mean reversion over 10 days. The direction is state-dependent, not a general rule: from unusually low current volatility the same model can put simulated 10-day VaR above the scaled figure. Figure: `results/multi_horizon_var.png`.
- **Stress periods (historical):** annualized portfolio volatility was 76.0% in 2020 and 48.1% in 2022 vs 38.4% full-sample; SPXL realized volatility exceeded 100% annualized in 2020. Return correlation rose to 0.814 in 2020 (full sample 0.702); standardized-residual correlation was 0.632 in 2020 and 0.680 in 2022 vs 0.588 full-sample, so dependence strengthened even after volatility filtering. Empirical chi(0.95) was 0.300 (2020) and 0.375 (2022) vs 0.284 full-sample; subsample t-copula tail dependence was 0.368 in 2020 vs 0.263 full-sample (nu imprecisely estimated on ~250 observations — indicative only). Backtest exceptions concentrated accordingly: 95% exception rates of 8.30% in 2020 and 9.16% in 2022 vs 5.57% on all other backtest days; 99% rates of 1.98% in 2020 and 0.80% in 2022 vs 1.35% elsewhere. The worst portfolio day in the sample was -28.78% on 2020-03-16. Figure: `results/stress_rolling_vol_correlation.png`.

![Daily returns and conditional volatility](results/returns_and_volatility.png)

![Out-of-sample VaR backtest exceptions](results/backtest_var_exceptions.png)

## Repository structure

```
R/garch.R          AR selection, GARCH(1,1) MLE, marginal fits, PIT
R/copula.R         Gaussian / Student-t copula MLE, simulation, tail dependence
R/data.R           Yahoo Finance download + cache, simulation fallback
R/risk.R           VaR/ES, next-day joint simulation, bootstrap CIs
R/backtesting.R    Rolling VaR forecasts, Kupiec/Christoffersen/traffic-light
R/dcc.R            DCC(1,1) estimation, static benchmarks, conditional VaR paths
R/multi_horizon.R  AR-GARCH-copula path simulation, horizon VaR/ES
R/stress.R         Subsample statistics, tail diagnostics, exception rates
scripts/run_analysis.R           Core analysis -> results/summary.md + figures
scripts/run_extended_analysis.R  Extended analysis -> results/extended_summary.md
tests/test_garch_copula.R        Core estimator tests (23 checks)
tests/test_extended.R            Extended-module tests (33 checks)
results/           Generated summaries, figures (PNG + SVG), forecast CSVs
```

## Reproducibility

```sh
Rscript tests/test_garch_copula.R   # core estimator recovery tests (23 checks)
Rscript tests/test_extended.R       # backtesting/DCC/multi-horizon tests (33 checks)
Rscript scripts/run_analysis.R      # core analysis -> results/summary.md + figures
Rscript scripts/run_extended_analysis.R  # extended -> results/extended_summary.md
```

Requires R (results generated with R 4.3.3) and the `jsonlite` package for parsing the Yahoo Finance response. All estimators (AR selection, GARCH MLE, copulas, DCC, VaR/ES, bootstrap, backtest tests) are base R. Random seeds are fixed. Runtime: the core script takes roughly a minute (bootstrap over 200,000 simulated returns); the extended script is dominated by the 89 backtest refits and takes roughly 2–5 minutes depending on the machine. Tests include hand-computed Kupiec/Christoffersen values, DCC parameter recovery on simulated data, and multi-horizon simulation checks against analytic normal benchmarks.

Environment and seeds: results were generated with R 4.3.3; the only package dependency is `jsonlite` for parsing the Yahoo Finance response (see `DESCRIPTION`), and all estimators are base R. Seeds are fixed in the scripts (20261214 for the core analysis, 20261215 for the extended analysis), so rerunning the commands above from the repository root regenerates `results/summary.md`, `results/extended_summary.md`, and the figures, subject to the cached price data in `data/raw/`.

## Status

Reconstructed implementation, built from the documented methodology of the original project and run on historical SPXL/JPM data as described above. The original final report and R code are still being recovered; numbers here are from this reconstruction and have not yet been verified against the originals. Estimators are validated by parameter-recovery tests on simulated data (`tests/`). The extended analyses (backtesting, DCC, multi-horizon, stress periods) are new work built on the reconstructed model, not part of the original project.

## Limitations

- Two-asset scope; dependence estimates are sensitive to the sample period, especially crisis windows.
- SPXL GARCH persistence at the 0.999 boundary makes long-horizon variance forecasts fragile; one-step-ahead figures are more reliable.
- Remaining autocorrelation in standardized-residual levels indicates the AR mean model is incomplete.
- Two-step estimation (AR, then GARCH, then copula) ignores parameter-estimation uncertainty across stages; bootstrap intervals cover simulation/sampling uncertainty only.
- Copula choice materially affects tail estimates and must be justified, not assumed — hence the AIC comparison and empirical-PIT check.
- Backtest refits are monthly (every 20 trading days) with daily volatility updating, not daily re-estimation, and the expanding window gives early data permanent weight. Exception tests have low power at 99% (17.6 expected exceptions) and say nothing about ES accuracy.
- DCC is estimated by Gaussian quasi-likelihood on fat-tailed standardized residuals; a DCC-t or copula-DCC hybrid is the natural next step.
- Multi-horizon paths hold parameters and dependence fixed over the horizon; stress windows are calendar years chosen ex post, and subsample tail-dependence estimates on ~250 observations are noisy.

## Future improvements

- DCC-t / copula-DCC hybrid dependence, and regime-switching correlation
- ES backtesting (e.g. Acerbi–Szekely) alongside the VaR exception tests
- Joint AR-GARCH estimation and skewed innovation distributions
- Rolling-window (rather than expanding) backtest comparison

## References

- Acerbi, C., and Tasche, D. (2002). On the coherence of expected shortfall. *Journal of Banking & Finance*, 26(7), 1487–1503.
- Bollerslev, T. (1986). Generalized autoregressive conditional heteroskedasticity. *Journal of Econometrics*, 31(3), 307–327.
- Christoffersen, P. F. (1998). Evaluating interval forecasts. *International Economic Review*, 39(4), 841–862.
- Engle, R. F. (1982). Autoregressive conditional heteroskedasticity with estimates of the variance of United Kingdom inflation. *Econometrica*, 50(4), 987–1007.
- Engle, R. F. (2002). Dynamic conditional correlation: A simple class of multivariate generalized autoregressive conditional heteroskedasticity models. *Journal of Business & Economic Statistics*, 20(3), 339–350.
- Joe, H. (2014). *Dependence Modeling with Copulas*. CRC Press.
- Kupiec, P. H. (1995). Techniques for verifying the accuracy of risk measurement models. *Journal of Derivatives*, 3(2), 73–84.
- Sklar, A. (1959). Fonctions de répartition à n dimensions et leurs marges. *Publications de l'Institut de Statistique de l'Université de Paris*, 8, 229–231.

## Citation

If you use this work, please cite it as:

> Khubaib, A. (2026). *Financial Time-Series and Tail Risk Modeling* (Version 0.1.0) [Software]. Reconstructed implementation; see the status and limitations sections above for data provenance and scope.

```bibtex
@misc{khubaib2026tailriskgarchcopula,
  author  = {Khubaib, Ahmed},
  title   = {Financial Time-Series and Tail Risk Modeling},
  year    = {2026},
  version = {0.1.0},
  note    = {Reconstructed implementation; see README for data provenance and scope}
}
```

Machine-readable citation metadata are in [`CITATION.cff`](CITATION.cff).

## Author

Ahmed Khubaib — MS in Quantitative Risk Analysis and Management, Georgia State University (expected May 2027); BSc (Hons) Management Science, LUMS

## License

Code: MIT — see `LICENSE`. The Yahoo Finance price history cached under `data/raw/` is not redistributed in this repository and remains subject to Yahoo's terms of use; it is not licensed here.
