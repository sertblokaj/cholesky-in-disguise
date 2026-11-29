# 2026-11-14 (r43) - Real-data audit, part 1: Rigobon and Sack (2003) against their own published moments

Scripts: scratchpad r43/ (t3.py, c1.py; outputs t3.txt, c1.txt), packed as r43_code.zip. Builds on r40-r41.
Aim: start removing the third limit of r40 (no published study examined).

**Status: part 1 only.** This round uses the regime covariance matrices that Rigobon and Sack publish in their
Table 3, plus a simulation calibrated to them. It is NOT a re-run on their raw data. Part 2 (centered against
lagged windows on real daily data) needs one data file to be downloaded, which needs your approval (section 6).

## 0. Summary

- **Their headline result is not the artifact.** Three fingerprints of the pure artifact are absent from their
  published regime moments:

  | Fingerprint | Pure artifact (no true heteroskedasticity) | Rigobon-Sack Table 3 |
  |---|---|---|
  | Variance ratio, high against low regime | about 1.5 | 4.7 to 10.3 |
  | Share of dates in the tranquil regime | about 0.71 | 0.90 |
  | Residual correlation across regimes | same sign in all four | changes sign (+0.29 when stocks are volatile, -0.35 when rates are) |
  | Estimated policy response to stocks | negative, about -0.003 to -0.006 | positive, +0.021 |

- **The artifact pulls their coefficient toward zero, so the published number is, if anything, too small.** In a
  simulation calibrated to their regime shares and variance ratios, with a true coefficient of 0.0200:
  - large-sample value 0.0187-0.0193 with centered windows (3-7 percent too small);
  - 0.0174-0.0184 with trailing windows (8-13 percent too small);
  - 0.0200-0.0204 with lagged windows (no bias).
  - At their sample size (2,733 days) the median estimate is 9-16 percent too small with centered windows.
- **This is small next to their own uncertainty.** Their bootstrap standard deviation is 0.0058, which is 27
  percent of the estimate. Sign and significance are not in question.
- **The same rule fails in other environments.** With short volatility episodes (10 days) the trailing-window
  estimate loses 45 percent. With weak volatility changes (variance ratios 2-3) it loses 70-85 percent.
- **Lagged windows have a price.** They are unbiased but much noisier: the 10-90 percent range of the estimate is
  two to three times wider at their sample size.
- **Caveat on the inputs.** The Table 3 numbers were read from the working paper through an automatic text
  extraction. Our reconstruction of their coefficient from those numbers gives 0.016-0.022, against 0.021-0.027 in
  the paper. The numbers must be checked by eye against the paper before this is used.

## 1. The published moments (NBER WP 8350, Table 3)

Daily data, March 1985 to December 1999, 2,733 observations. Interest rate i: three-month Treasury bill rate, in
percentage points. Stock return s: S&P 500, in percent. Regimes: thirty-day rolling variance of each residual more
than one standard deviation above its average.

| Regime | Share | s.d. of i (basis points) | s.d. of s (percent) | Correlation | Variance ratio to regime 1: i | Variance ratio: s |
|---|---|---|---|---|---|---|
| 1 both low | 0.902 | 4.75 | 0.72 | -0.08 | 1.0 | 1.0 |
| 2 stock high | 0.031 | 6.12 | 1.57 | +0.29 | 1.7 | 4.7 |
| 3 both high | 0.026 | 15.25 | 2.13 | +0.12 | 10.3 | 8.7 |
| 4 rate high | 0.041 | 10.29 | 0.68 | -0.35 | 4.7 | 0.9 |

Pooled over regimes: correlation -0.03; OLS slope of i on s -0.0022; OLS slope of s on i -0.47.

The correlation pattern is what a simultaneous system with opposite-signed effects produces. When stock shocks
dominate, the two variables move together (policy follows stocks). When rate shocks dominate, they move in opposite
directions (stocks fall when rates rise).

## 2. What the artifact would have produced

From r41, with no true heteroskedasticity the four-regime rule returns the symmetric orthogonalisation, and both
coefficients take the sign of the pooled residual correlation. For these data that is negative and tiny. A
simulation with no volatility states (design F in section 4) confirms it:

| Quantity | Pure artifact, simulated | Table 3 |
|---|---|---|
| Regime shares | 0.71, 0.13, 0.03, 0.13 | 0.90, 0.03, 0.03, 0.04 |
| Stock variance ratio (regimes 2 and 3) | 1.5, 1.5 | 4.7, 8.7 |
| Rate variance ratio (regimes 3 and 4) | 1.5, 1.5 | 10.3, 4.7 |
| Correlation by regime | -0.09, -0.11, -0.14, -0.12 | -0.08, +0.29, +0.12, -0.35 |
| Policy response to stocks, their estimator | -0.006 | +0.021 (paper) |
| Policy response to stocks, four-regime quasi-ML | -0.003 | not reported |

The mechanical part of a variance ratio is about 0.5 (1.5 - 1) against observed contrasts of 3.7 to 9.3. So most
of their regime contrast is real. Daily financial data with strong volatility clustering is the favourable case,
as r38 already suggested.

## 3. Reconstruction of their coefficient from Table 3

Their estimator assumes that across three regimes only two shocks (the stock shock and a common shock) change
variance. Then the two covariance differences can be diagonalised jointly, and one of the two directions is the
response of the interest rate to the stock return.

| Regimes used | From Table 3 (this note) | Paper |
|---|---|---|
| 1-2-3 | +0.0161 | +0.0214 |
| 1-2-4 | +0.0167 | +0.0211 |
| 1-3-4 | +0.0221 | +0.0273 |

Same sign, same ranking, values about 20-25 percent below the paper's. Possible reasons: rounding or extraction
errors in Table 3; the paper's point estimates may come from a slightly different specification or be bootstrap
means. This gap is unresolved.

## 4. Calibrated simulation (c1.py)

**Model.** i = beta s + eps and s = alpha i + eta, daily. True beta = 0.0200. alpha = -3 or -6 (percent per
percentage point; Table 3 suggests a value in that range). A joint Markov chain puts the two shocks in four
volatility states with shares 0.905, 0.030, 0.025, 0.040 and expected durations of 400 days (tranquil) and 40 days.
Variance multipliers: stock shock 5.5 and 10; rate shock 12 and 5.5. Tranquil variances match regime 1.

**How close is the calibration?** With the centered rule the simulated data give regime shares 0.905, 0.029, 0.031,
0.035, stock variance ratios 5.0 and 8.3, and rate variance ratios 9.6 and 4.9. Table 3 has 0.902, 0.031, 0.026,
0.041; 4.7 and 8.7; 10.3 and 4.7.

**Estimators.** E1: their three-regime estimator on regimes 1-2-3. E2: four-regime Gaussian quasi-ML with two
shocks. Population values use 2,000,000 days. Finite-sample values are medians over 300 samples of 2,733 days, with
the 10th and 90th percentiles in brackets.

Estimated beta (true value 0.0200):

| Design | Window | E1, population | E2, population | E1, n = 2,733 | E2, n = 2,733 |
|---|---|---|---|---|---|
| A: alpha = -3, Gaussian | centered | 0.0193 | 0.0194 | 0.0182 [0.004, 0.025] | 0.0184 [0.010, 0.022] |
| A | trailing | 0.0184 | 0.0184 | 0.0165 [-0.002, 0.026] | 0.0185 [0.006, 0.024] |
| A | lagged | 0.0200 | 0.0198 | 0.0186 [-0.028, 0.041] | 0.0200 [0.002, 0.030] |
| B: alpha = -6, Gaussian | centered | 0.0193 | 0.0192 | 0.0168 [-0.011, 0.025] | 0.0182 [0.003, 0.024] |
| B | trailing | 0.0178 | 0.0178 | 0.0138 [-0.014, 0.024] | 0.0162 [0.000, 0.023] |
| B | lagged | 0.0204 | 0.0204 | 0.0183 [-0.028, 0.038] | 0.0197 [0.001, 0.034] |
| C: alpha = -6, t5 innovations | centered | 0.0187 | 0.0187 | 0.0173 [0.005, 0.024] | 0.0179 [0.010, 0.023] |
| C | trailing | 0.0174 | 0.0178 | 0.0169 [0.002, 0.024] | 0.0178 [0.009, 0.023] |
| C | lagged | 0.0204 | 0.0203 | 0.0183 [-0.035, 0.041] | 0.0199 [0.009, 0.037] |
| D: as B, short states (10 days) | centered | 0.0166 | 0.0166 | 0.0154 [-0.003, 0.026] | 0.0168 [0.009, 0.024] |
| D | trailing | 0.0110 | 0.0109 | 0.0098 [-0.015, 0.027] | 0.0118 [-0.002, 0.022] |
| D | lagged | 0.0209 | 0.0199 | 0.0146 [-0.037, 0.039] | 0.0190 [-0.022, 0.038] |
| E: as B, weak volatility (multipliers 2-3) | centered | 0.0031 | 0.0058 | 0.0013 [-0.016, 0.019] | 0.0053 [-0.007, 0.016] |
| E | trailing | 0.0023 | 0.0051 | -0.0006 [-0.016, 0.017] | 0.0017 [-0.009, 0.014] |
| E | lagged | 0.0202 | 0.0205 | 0.0106 [-0.042, 0.052] | 0.0138 [-0.040, 0.046] |
| F: as B, NO volatility states | centered | -0.0060 | -0.0032 | -0.0053 [-0.018, 0.008] | -0.0030 [-0.010, 0.005] |
| F | lagged | not identified | not identified | -0.0039 [-0.088, 0.068] | -0.0045 [-0.048, 0.047] |

Reading:
- **Designs A-C (calibrated to Table 3).** The bias is toward zero and small: 3-7 percent with centered windows and
  8-13 percent with trailing windows in large samples. Lagged windows are unbiased.
- **The window type matters more than expected.** A trailing window detects a volatility episode late, so the
  real signal is weaker while the mechanical part is the same. The paper does not say which window was used.
- **Design D.** When episodes are shorter than the window, the trailing-window estimate loses almost half.
- **Design E.** With variance ratios of 2-3 the mechanical part dominates. The estimate is 70-85 percent too small,
  while a lagged window is right in large samples but useless at this sample size.
- **Design F.** With no real volatility changes the estimate has the wrong sign.
- **Precision.** The 10-90 percent range of E2 at n = 2,733 is about 0.012-0.021 wide with centered windows and
  0.028-0.033 wide with lagged windows (designs A-C).

## 5. Verdict on this study

- The qualitative result (policy reacts positively to the stock market) is not produced by the regime rule. The
  rule pushes the other way.
- The predicted understatement is 3-13 percent in large samples and 9-16 percent in the median at their sample
  size with centered windows, well inside their reported uncertainty.
- This is a prediction from published moments and a calibrated model. It has no common shock and no macro
  controls, both of which are in their specification.

## 6. What part 2 needs

A re-run on raw daily data, with centered, trailing and lagged windows side by side.

- **Proposed file:** ECBData.csv, the replication data of Ehrmann, Fratzscher and Rigobon (2011, Journal of Applied
  Econometrics), from the ZBW Journal Data Archive (journaldata.zbw.eu), licence CC-BY 4.0. The page does not show
  the file size.
- **Why this file:** that study also builds its regimes from rolling variances of residuals, so it is itself a
  published residual-regime study. Its data should include daily US short rates and US stock returns, which would
  also allow a Rigobon-Sack-style two-variable check.
- **Not yet known:** the exact columns, frequency and sample in the file, and the details of their regime rule. The
  working paper could not be opened in this session (the permission request for the ECB site timed out).

## 7. Limits

- Table 3 values come from an automatic reading of the paper and are unverified (section 3).
- Two-shock calibration without the common shock; one family of volatility processes (Markov states).
- 300 samples per cell.
- No raw data yet.

## 8. Sources

- Rigobon, R. and Sack, B. (2003). Measuring the reaction of monetary policy to the stock market. NBER Working
  Paper 8350 (https://www.nber.org/system/files/working_papers/w8350/w8350.pdf); Quarterly Journal of Economics
  118(2), 639-669.
- Ehrmann, M., Fratzscher, M. and Rigobon, R. (2011). Stocks, bonds, money markets and exchange rates: measuring
  international financial transmission. Journal of Applied Econometrics 26(6), 948-974. Replication data:
  https://journaldata.zbw.eu/dataset/496465b3-c54b-4a8f-9607-618e2c68b42c
