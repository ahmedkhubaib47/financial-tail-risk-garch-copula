# Extended results summary

**Data provenance:** Historical market data: Yahoo Finance adjusted close, SPXL and JPM, daily, 2016-12-16 to 2026-12-14 (2511 daily returns).

Returns are percentage log returns. Portfolio weights are 50/50 (rebalanced daily). All figures below are computed from the historical sample above except where a simulation is stated; simulated quantities are labeled as such.

## 1. Out-of-sample VaR backtesting

Scheme: expanding estimation window starting with 750 returns; full re-estimation (AR order, GARCH(1,1), marginals, copula family by AIC) every 20 trading days (89 refits; Student-t copula selected in 89 of 89 refits); conditional mean and GARCH volatility updated daily between refits. Each VaR forecast is the empirical quantile of 50,000 simulated next-day portfolio returns (common random numbers across refits). Forecasts run 2019-12-11 to 2026-12-14 (1761 days). Daily forecasts and exceptions: `results/backtest_daily.csv`.

| Level | Exceptions | Expected | Observed rate | Kupiec LR | p | Christoffersen LR_ind | p | Conditional coverage LR | p | Traffic light |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 95% | 114 | 88.1 | 6.47% | 7.40 | 0.007 | 4.10 | 0.043 | 11.49 | 0.003 | yellow |
| 99% | 24 | 17.6 | 1.36% | 2.10 | 0.147 | 0.93 | 0.336 | 3.03 | 0.220 | green |

Traffic-light zones use the Basel cumulative-binomial rule (green < 95%, yellow < 99.99%), which reproduces the published Basel table at 250 forecasts / 99%; applied here at 1761 forecasts. At 95% the zone is reported on the same rule for reference — Basel zones are formally defined only for 99% VaR.

Exception clustering: at 99%, 24 exceptions, longest run 2 days, 2 arriving within 5 trading days of the previous exception, mean gap 74.3 trading days (expected gap under independence: 100). At 95%, 114 exceptions, longest run 3, 39 within 5 days of the previous, mean gap 15.4 (expected 20). Transition counts at 99%: n00=1713, n01=23, n10=23, n11=1.

Exceptions by calendar year (first and last years are partial):

| Year | Forecasts | Exc. 95% | Rate | Exc. 99% | Rate |
|---|---:|---:|---:|---:|---:|
| 2019 |  14 |  0 | 0.00% | 0 | 0.00% |
| 2020 | 253 | 21 | 8.30% | 5 | 1.98% |
| 2021 | 252 | 15 | 5.95% | 5 | 1.98% |
| 2022 | 251 | 23 | 9.16% | 2 | 0.80% |
| 2023 | 250 | 10 | 4.00% | 0 | 0.00% |
| 2024 | 252 | 15 | 5.95% | 3 | 1.19% |
| 2025 | 250 | 14 | 5.60% | 4 | 1.60% |
| 2026 | 239 | 16 | 6.69% | 5 | 2.09% |

Figure: `results/backtest_var_exceptions.png` (forecasts vs realized returns; cumulative 99% exceptions vs expected).

## 2. Dynamic conditional correlation

DCC(1,1) on full-sample standardized residuals (2506 observations, 2016-12-23 to 2026-12-14; historical data, full-sample GARCH filter): a = 0.0588, b = 0.9254, a + b = 0.9842. The implied correlation path ranges from 0.029 (2026-06-24) to 0.904 (2018-03-27), mean 0.582, sd 0.162. Path saved to `results/dcc_correlation_path.csv`; figure `results/dcc_correlation_path.png`.

Fit comparison — read the comparability notes before the numbers:

| Model | Parameters | Log-likelihood | AIC | Basis |
|---|---:|---:|---:|---|
| Static correlation | 1 | 531.45 | -1060.9 | Gaussian quasi-likelihood on standardized residuals |
| DCC(1,1) | 2 | 626.90 | -1249.8 | Same quasi-likelihood, same residuals — comparable to the row above |
| Static Gaussian copula | 1 | 551.26 | -1100.5 | Copula density on PIT uniforms |
| Gaussian copula, DCC rho path (plug-in) | 2 | 622.85 | -1241.7 | Copula density on the same PIT uniforms — comparable to the copula rows |
| Static Student-t copula | 2 | 597.60 | -1191.2 | Copula density on the same PIT uniforms |

The quasi-likelihood rows and the copula-density rows are on different data transformations and must not be compared across blocks. Within blocks: DCC vs static correlation tests whether correlation dynamics exist at all; the copula block compares dynamic-but-Gaussian dependence against static-but-tail-dependent (t) dependence on equal footing. The DCC rho path in the copula block is plugged in from the quasi-likelihood step, not re-estimated on the uniforms.

Implied conditional VaR (weekly grid, 502 dates; same marginals, means and volatilities throughout, so only dependence differs; simulated, 50,000 draws per date, common random numbers): mean VaR99 is 5.297% under the static t copula, 5.155% under the static Gaussian copula and 5.171% under DCC. The DCC-minus-static-t VaR99 difference averages -0.126 pp (mean absolute difference 0.232 pp, range [-1.202, +1.482] pp); in 2020 it averages -0.030 pp and in 2022 -0.028 pp. At 95% the mean difference is -0.001 pp. Figure: `results/dcc_var_difference.png`.

## 3. Multi-horizon VaR: path simulation vs square-root-of-time

Direct simulation: 200,000 paths of the fitted AR-GARCH-copula model from the end-of-sample state (2026-12-14), cumulative log returns, daily rebalancing to 50/50. Square-root-of-time: sqrt(h) x the simulated 1-day figure from the same paths. Both columns are simulated quantities conditional on the fitted model and current volatility (SPXL 4.65%, JPM 1.73% one-step-ahead). Figure: `results/multi_horizon_var.png`.

| Horizon (days) | Level | VaR sim. | VaR sqrt-time | Ratio | ES sim. | ES sqrt-time | Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 95% | 3.948 | 3.948 | 1.000 | 5.937 | 5.937 | 1.000 |
| 1 | 99% | 7.016 | 7.016 | 1.000 | 9.519 | 9.519 | 1.000 |
| 2 | 95% | 5.254 | 5.584 | 0.941 | 7.819 | 8.397 | 0.931 |
| 2 | 99% | 9.238 | 9.922 | 0.931 | 12.412 | 13.462 | 0.922 |
| 5 | 95% | 8.423 | 8.829 | 0.954 | 12.329 | 13.277 | 0.929 |
| 5 | 99% | 14.438 | 15.689 | 0.920 | 19.213 | 21.285 | 0.903 |
| 10 | 95% | 11.237 | 12.486 | 0.900 | 16.820 | 18.776 | 0.896 |
| 10 | 99% | 19.727 | 22.187 | 0.889 | 26.865 | 30.101 | 0.892 |
| 20 | 95% | 14.451 | 17.658 | 0.818 | 22.639 | 26.553 | 0.853 |
| 20 | 99% | 27.046 | 31.377 | 0.862 | 37.293 | 42.569 | 0.876 |

At 10 days the simulated VaR is 0.900 x the square-root-of-time figure at 95% and 0.889 x at 99%. Square-root-of-time is exact only for i.i.d. normal returns at constant volatility. Here three forces pull the simulated figure away from it: (i) volatility dynamics -- GARCH persistence is 0.999 (SPXL) and 0.964 (JPM), so conditional variance mean-reverts only slowly over 10 days (JPM unconditional vol 1.70% vs current 1.73%; SPXL persistence is at the stationarity boundary, so its unconditional variance is not meaningfully identified); (ii) fat-tailed, tail-dependent innovations aggregate towards normality, so extreme quantiles grow more slowly than sqrt(h) relative to the fat-tailed 1-day VaR; (iii) drift compounds linearly while volatility grows like sqrt(h), and scaling a VaR that already nets off one day of drift overstates that offset at longer horizons. The net direction is an empirical outcome of the fitted parameters and current volatility state, not a general rule: starting from unusually low volatility the same model can produce simulated 10-day VaR above the scaled figure.

## 4. Stress-period subsamples

Historical data. Realized volatility is the annualized standard deviation of daily returns in the window. Standardized-residual correlation and chi(u) use the full-sample GARCH filter / PIT restricted to the window (diagnostics, not re-estimation). The subsample t copula is fitted on within-window empirical PIT; with roughly 250 observations its nu -- and hence implied tail dependence -- is imprecisely estimated and should be read as indicative. chi(0.95) is the empirical P(U2 > 0.95 | U1 > 0.95); under independence it equals 0.05. Joint lower-tail rate is P(U1 < 0.05, U2 < 0.05); under independence, 0.0025. Figure: `results/stress_rolling_vol_correlation.png`.

| Window | n | Ann. vol SPXL (%) | Ann. vol JPM (%) | Ann. vol port. (%) | Cor. returns | Cor. std. resid. | chi(0.95) | Joint lower 5% | t-copula rho | Tail dep. | t-copula nu | Worst portfolio day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Full sample | 2506 | 55.0 | 27.4 | 38.4 | 0.702 | 0.588 | 0.284 | 0.029 | 0.605 | 0.256 | 5.32 | -28.78% on 2020-03-16 |
| 2020 (COVID crash) | 253 | 104.6 | 54.2 | 76.0 | 0.814 | 0.632 | 0.300 | 0.043 | 0.685 | 0.368 | 4.20 | -28.78% on 2020-03-16 |
| 2022 (bear market) | 251 | 72.6 | 29.8 | 48.1 | 0.712 | 0.680 | 0.375 | 0.048 | 0.724 | 0.298 | 6.79 | -8.69% on 2022-09-13 |

Backtest exception concentration in the same windows:

| Window | Forecasts | Exc. 95% | Rate | Exc. 99% | Rate |
|---|---:|---:|---:|---:|---:|
| 2020 (COVID crash) |  253 | 21 | 8.30% |  5 | 1.98% |
| 2022 (bear market) |  251 | 23 | 9.16% |  2 | 0.80% |
| All other backtest days | 1257 | 70 | 5.57% | 17 | 1.35% |

Full-sample t-copula benchmark for the subsample rows: rho = 0.605, nu = 5.16, tail dependence 0.263 (parametric PIT, 2506 observations).

## Limitations of the extended analysis

- Backtest refits are monthly (every 20 trading days) with daily volatility updating, not daily re-estimation; parameter staleness within a block is part of what is being tested, and a daily-refit backtest could differ slightly.
- The expanding window gives early data permanent weight; a rolling window would adapt faster after regime changes but estimate tail parameters on less data.
- Exception tests have low power at 99% even with this many forecasts (under 20 expected exceptions); non-rejection is weak evidence, and the tests say nothing about ES accuracy or loss magnitude beyond VaR.
- DCC is estimated by Gaussian quasi-likelihood on standardized residuals whose marginals are fat-tailed; the copula-block comparison mitigates but does not eliminate the resulting specification tension. A DCC-t or copula-DCC hybrid is the natural next step.
- Multi-horizon paths hold parameters and copula dependence fixed over the horizon and ignore parameter uncertainty; SPXL persistence at the 0.999 boundary makes its variance path over 10-20 days especially model-dependent.
- Stress windows are calendar years chosen ex post; subsample tail-dependence estimates on ~250 observations are noisy, and full-sample filtering leaks a small amount of future information into the standardized residuals used for window diagnostics.

Generated 2026-12-16 with R version 4.3.3 (2024-02-29). Extended script runtime 481.7 s (backtest 252.7 s).
