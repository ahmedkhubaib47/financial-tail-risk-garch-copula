# Results summary

**Data provenance:** Historical market data: Yahoo Finance adjusted close, SPXL and JPM, daily, 2016-12-16 to 2026-12-14 (2511 daily returns).

Returns are percentage log returns. Portfolio weights are 50/50.

## AR-GARCH(1,1) estimates

| Asset | Mean model | Innovations | omega | alpha | beta | alpha+beta | nu | AIC |
|---|---|---|---:|---:|---:|---:|---:|---:|
| SPXL (asset 1) | AR(5) | t | 0.16915 | 0.1586 | 0.8404 | 0.9990 | 5.33 | 11911.8 |
| JPM (asset 2) | AR(5) | t | 0.10464 | 0.0984 | 0.8655 | 0.9640 | 4.64 | 8862.9 |

Normal-innovation AIC for comparison: SPXL 12105.3, JPM 9127.7.
One-step-ahead volatility forecasts: SPXL 4.645%, JPM 1.725%.

## Standardised-residual diagnostics (Ljung-Box, 20 lags)

| Asset | LB(z) stat | p | LB(z^2) stat | p | Skewness | Kurtosis |
|---|---:|---:|---:|---:|---:|---:|
| SPXL (asset 1) | 53.76 | 0.000 | 17.11 | 0.646 | -1.008 | 6.42 |
| JPM (asset 2) | 39.60 | 0.006 | 8.85 | 0.985 | -0.015 | 7.99 |

## Marginal fits for standardised residuals

| Asset | Normal AIC | Scaled-t AIC | t df | t scale |
|---|---:|---:|---:|---:|
| SPXL (asset 1) | 7126.0 | 6902.5 | 5.03 | 0.7786 |
| JPM (asset 2) | 7092.1 | 6821.5 | 4.65 | 0.7528 |

## Copula fits (parametric PIT; empirical PIT in parentheses)

| Copula | rho | nu | Log-likelihood | AIC | Tail dependence |
|---|---:|---:|---:|---:|---:|
| Gaussian | 0.5966 (0.5969) | - | 551.26 | -1100.5 (-1094.6) | 0 |
| Student-t | 0.6049 (0.6049) | 5.16 (5.32) | 597.60 | -1191.2 (-1177.6) | 0.2633 |

Selected copula by AIC: **student_t**.

## Next-day portfolio VaR / ES, model-implied (losses in %)

From 200,000 simulated joint returns; bootstrap CIs measure Monte Carlo uncertainty.

| Level | VaR | 95% CI | ES | 95% CI |
|---|---:|---|---:|---|
| 95% | 3.959 | [3.927, 4.001] | 5.950 | [5.890, 6.012] |
| 99% | 7.037 | [6.913, 7.138] | 9.505 | [9.332, 9.675] |

## Historical (unconditional) portfolio VaR / ES for comparison

Empirical quantiles of realised 50/50 portfolio returns over the full
sample; bootstrap CIs measure sampling uncertainty. These are not
conditional on current volatility and are not directly comparable to
the next-day model figures.

| Level | VaR | 95% CI | ES | 95% CI |
|---|---:|---|---:|---|
| 95% | 3.696 | [3.327, 3.960] | 6.032 | [5.359, 6.768] |
| 99% | 6.946 | [6.314, 7.791] | 10.660 | [8.410, 13.141] |

Generated 2026-12-14 with R version 4.3.3 (2024-02-29).
