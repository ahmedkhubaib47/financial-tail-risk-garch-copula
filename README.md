# Financial Time-Series and Tail Risk Modeling

Financial econometrics project combining univariate volatility modeling with copula-based dependence modeling to estimate joint tail risk — Value at Risk (VaR) and Expected Shortfall (ES) — for a two-asset portfolio.

## Problem

Marginal risk models describe each asset in isolation, but portfolio losses in a crisis are driven by dependence in the tails. Combining GARCH-filtered marginals with a copula captures both volatility clustering and joint extreme movements.

## Data

Daily financial returns (SPXL and JPM in the original analysis, subject to confirmation against the original report). Whether results were obtained using historical or simulated data is disclosed with each result.

## Methodology

- Daily return construction
- AR model selection for the conditional mean
- GARCH(1,1) volatility modeling
- Standardized residual diagnostics and ACF analysis
- Marginal distribution estimation
- Copula dependence modeling
- Joint return simulation
- Value at Risk and Expected Shortfall estimation
- Bootstrap estimation where applicable

## Status

Repository reconstruction in progress. The original final report and R code are being recovered; where original code cannot be recovered, the implementation will be reconstructed from the documented methodology and labeled as a reconstructed implementation. Verified results will be published once checked against the originals.

## Limitations

- Two-asset scope; dependence estimates are sensitive to the sample period, especially crisis windows.
- Copula choice materially affects tail estimates and must be justified, not assumed.

## Future Improvements

- Rolling-window and regime-dependent dependence
- Backtesting of VaR/ES against realized losses
