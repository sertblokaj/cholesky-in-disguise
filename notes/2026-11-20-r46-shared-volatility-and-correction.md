# 2026-11-20 (r46) - Shared volatility, identification strength, and a bias correction

Scripts: scratchpad r46/ (core.py, s1pop.py, s12.py, s2real.py; outputs s1pop.txt, s12.txt, s2real.txt), packed
as r46_code.zip. Builds on r41 (bias formula) and r45 (raw-data audit).

## 0. Summary

**Simulation 1: shared volatility.** The two shocks have stochastic volatility, and the correlation of their
volatility innovations (rho_v) runs from 0 to 1. The real data place rho_v at about 0.3-0.5: the correlation of
the two residuals' rolling variances is 0.31-0.52 in the data and 0.31-0.44 in the model at those values.

- As volatility becomes shared, the identification strength falls (0.61 -> 0.28 -> 0.12) and the
  centered-window bias rises (9 -> 10 -> 18 percent, finite samples). This is the r41 formula at work: bias =
  mechanical cross moment / strength.
- At the real-data level of shared volatility, the bias of the standard (centered) rule is only about 10 percent
  in a model calibrated to the real data. The model reproduces the real stock variance contrast, actual 4.1-4.3
  against 2.5-2.6 after shuffling (real data: 3.9-4.0 against 2.3-2.5).
- **ICA is the most accurate estimator in every design.** RMSE 1.1-1.9 (x 1000), against 1.8-5.0 for centered
  windows and 2.6-21 for lagged windows. With fat-tailed daily data, the regime approach adds noise without
  removing bias.

**Correction to r45.** In the calibrated model the true beta is recovered, yet the actual estimate lies inside the
10-90 percent range of its shuffled versions in 65-77 percent of samples. So "actual beta is about equal to
shuffled beta" is the normal outcome under fat tails, even when identification is valid. It does NOT show that the
estimate is wrong; it shows only that the tails alone already identify. The r45 sentence "the estimate comes from
the rule and the fat tails, not from the timing of volatility" stays true as a description, but it is not evidence
of failure. The variance-ratio part of the placebo (the mechanical share of the contrast) stays valid.

**Simulation 2: a mechanical-bias correction.**
- **Method.** Estimate the mechanical cross moment from date-shuffled data and the identification strength from
  the actual regimes. Then rotate the estimate back with the first-order formula of r41.
- **Mean.** With strong, shared volatility (log-vol s.d. 0.8, rho_v 0.5-0.85) it removes 80-95 percent of the
  median bias (centered 0.0082-0.0090, corrected 0.0098-0.0099, truth 0.0100). With independent volatility it
  removes about a third, and with weak volatility 18-33 percent.
- **Spread.** It adds variance. Its RMSE lies between the centered and lagged ones, so it is not the best
  estimator; ICA is.

**Real data (1988-1999 and 1985-1999 without the 1987 crash).**
- Identification strength is 0.38-0.49, in the zone where the model predicts about 10 percent bias.
- The QML estimates agree: centered 0.003-0.005, corrected 0.002-0.004, ICA 0.004-0.005, lagged 0.007.
- The most credible value for these data is about 0.004-0.005, roughly a quarter of the published 0.021. The
  data-chosen regime bias explains only about a tenth of the estimate, not the gap.

## 1. Model

- Structure: i = beta s + eps and s = alpha i + eta, with beta = 0.010 and alpha = -3.
- Scale: shock standard deviations of 0.057 (rate, percentage points) and 1.0 (stocks, percent), close to the real
  residuals.
- Volatility: each shock's log-variance is AR(1) with persistence 0.98 and standard deviation 0.5 or 0.8. The
  innovations of the two log-variances have correlation rho_v.
- Innovations: Student t5.
- Estimators: the Rigobon-Sack rule (30 days, mean + 1 s.d., four regimes) with four-regime quasi-ML, plus their
  equation (11) on regimes 1-2-3.

## 2. Simulation 1, population (n = 1,000,000, log-vol s.d. 0.8)

| rho_v | Corr. of log rolling variances | Share both high (if independent) | QML centered | QML trailing | QML lagged | ICA |
|---|---|---|---|---|---|---|
| 0.00 | +0.09 | 0.011 (0.009) | 0.0093 | 0.0093 | 0.0100 | 0.0101 |
| 0.30 | +0.31 | 0.014 (0.007) | 0.0091 | 0.0090 | 0.0100 | 0.0100 |
| 0.50 | +0.44 | 0.027 (0.010) | 0.0088 | 0.0087 | 0.0104 | 0.0100 |
| 0.70 | +0.57 | 0.034 (0.009) | 0.0081 | 0.0082 | 0.0097 | 0.0104 |
| 0.85 | +0.68 | 0.041 (0.009) | 0.0072 | 0.0072 | 0.0092 | 0.0102 |
| 0.95 | +0.75 | 0.046 (0.009) | 0.0065 | 0.0068 | 0.0071 | 0.0102 |
| 1.00 | +0.78 | 0.053 (0.010) | 0.0063 | 0.0064 | 0.0043 | 0.0097 |

True beta = 0.0100.
- The centered bias grows from 7 to 37 percent as volatility becomes fully shared.
- With fully shared volatility, heteroskedasticity no longer identifies (the lagged estimate breaks down), but ICA
  still does.

## 3. Simulations 1 and 2, finite samples (n = 3,000, 200 samples per cell)

| Log-vol s.d. | rho_v | Stock variance ratio, actual / shuffled | Strength | Centered QML | Lagged QML | ICA | Corrected |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.00 | 2.96 / 2.26 | 0.30 | 0.0087 [0.0060, 0.0115] | 0.0104 [0.0055, 0.0168] | 0.0099 [0.0083, 0.0119] | 0.0091 [0.0056, 0.0134] |
| 0.5 | 0.50 | 2.96 / 2.24 | 0.18 | 0.0082 [0.0047, 0.0116] | 0.0098 [-0.0020, 0.0224] | 0.0098 [0.0080, 0.0118] | 0.0088 [0.0026, 0.0156] |
| 0.5 | 0.85 | 2.84 / 2.22 | 0.11 | 0.0072 [0.0019, 0.0116] | 0.0086 [-0.0199, 0.0320] | 0.0098 [0.0074, 0.0123] | 0.0077 [-0.0031, 0.0170] |
| 0.8 | 0.00 | 4.12 / 2.53 | 0.61 | 0.0091 [0.0076, 0.0114] | 0.0099 [0.0069, 0.0131] | 0.0100 [0.0085, 0.0112] | 0.0094 [0.0074, 0.0122] |
| 0.8 | 0.50 | 4.32 / 2.57 | 0.28 | 0.0090 [0.0056, 0.0116] | 0.0107 [0.0037, 0.0160] | 0.0101 [0.0082, 0.0119] | 0.0098 [0.0042, 0.0136] |
| 0.8 | 0.85 | 4.06 / 2.56 | 0.12 | 0.0082 [0.0028, 0.0127] | 0.0091 [-0.0094, 0.0264] | 0.0100 [0.0077, 0.0124] | 0.0099 [-0.0027, 0.0205] |

Median [10th, 90th percentile]; true beta = 0.0100. Strength = kappa_12 kappa_21 - 1 (r41).

RMSE x 1000, and the share of samples whose actual estimate lies inside its own shuffle 10-90 range:

| Log-vol s.d. | rho_v | Centered | Lagged | ICA | Corrected | Inside shuffle range |
|---|---|---|---|---|---|---|
| 0.5 | 0.00 | 2.44 | 4.91 | 1.37 | 3.02 | 0.74 |
| 0.5 | 0.50 | 3.32 | 11.94 | 1.49 | 5.39 | 0.77 |
| 0.5 | 0.85 | 4.97 | 20.68 | 1.92 | 10.14 | 0.69 |
| 0.8 | 0.00 | 1.81 | 2.58 | 1.10 | 2.15 | 0.71 |
| 0.8 | 0.50 | 2.81 | 5.27 | 1.45 | 4.52 | 0.77 |
| 0.8 | 0.85 | 4.51 | 16.07 | 1.86 | 11.68 | 0.65 |

Reading:
- **Strength predicts bias.** Across the six cells, lower strength goes with a larger centered bias (9 percent at
  strength 0.61, 18 percent at 0.12 and 28 percent at 0.11), as the r41 formula says.
- **Lagged windows** are unbiased but their spread explodes as strength falls (RMSE up to 21).
- **ICA** is accurate and tight everywhere. Stochastic volatility shared between the shocks does not break it here.
- **The correction** removes most of the bias when volatility is strong and shared (log-vol s.d. 0.8, rho_v 0.5 or
  more), but it roughly doubles the spread.
- **The shuffle comparison of beta has almost no power under fat tails** (65-77 percent inside, against 80
  percent if actual and shuffled were identical in distribution).

## 4. Real data (QML, threshold 1 s.d.; bootstrap with 200 draws, mean block 60 days)

| Sample | Centered | Corrected | Lagged | ICA | Strength | Bootstrap: centered | Bootstrap: corrected | Bootstrap: ICA |
|---|---|---|---|---|---|---|---|---|
| 1985:3-1999:12 | 0.0078 | 0.0048 | 0.0360 | 0.0128 | 0.17 | 0.004 [-0.004, 0.009] | 0.000 [-0.024, 0.008] | 0.012 [0.002, 0.019] |
| Without Oct-Dec 1987 | 0.0030 | 0.0024 | 0.0073 | 0.0040 | 0.38 | 0.003 [0.000, 0.007] | 0.003 [-0.002, 0.009] | 0.004 [0.001, 0.008] |
| 1988-1999 | 0.0046 | 0.0041 | 0.0075 | 0.0050 | 0.49 | 0.004 [0.000, 0.007] | 0.003 [-0.003, 0.007] | 0.005 [0.002, 0.008] |
| 2000-2008:11 | 0.0038 | 0.0052 | 0.0049 | 0.0021 | 0.78 | 0.002 [0.000, 0.005] | 0.003 [-0.001, 0.009] | 0.002 [0.000, 0.004] |

- Without the crash, all methods except the lagged window agree on about 0.003-0.005.
- With the crash, the estimates scatter (0.005-0.036). Strength drops to 0.17 because one date dominates the
  "both high" regime.
- Their equation (11) gave higher values on the same data (0.005-0.015, r45). The two estimators weight the regimes
  differently, and equation (11) uses only three regimes.

## 5. What we learned, and the claim that follows

1. **The mechanism is confirmed, and its size is predictable.** Data-chosen regimes bias the estimate toward the
   artifact, by an amount set by identification strength. Shared volatility, which is clearly present in the real
   data, lowers strength and raises the bias.
2. **For daily US data the bias is small (about 10 percent).** The main threats there are single dates and the
   choice of estimator, not the regime rule. In weaker-volatility settings (monthly macro, r37-r40), the bias is
   large.
3. **The placebo needs a precise reading.** Its variance-ratio part measures the mechanical contrast. Its beta part
   cannot detect bias under fat tails.
4. **With fat-tailed data, ICA should be the benchmark.** It beat every regime-based estimator in every design.

Proposed project claim:

> Data-chosen regimes bias identification through heteroskedasticity by the ratio of a mechanical cross moment to
> identification strength. Both can be measured. Daily financial data sit where the bias is small, and
> near-Gaussian, weakly heteroskedastic macro data sit where it is large.

The Rigobon-Sack audit then shows a separate result: on these data the estimate is fragile for reasons other than
the rule.

## 6. Limits

- One structural model and one family of volatility processes (log-AR(1)). No common shock and no jumps.
- 200 samples per cell. The correction uses 10-40 shuffles.
- The real data are not the authors' data set (r45).
- The published 0.021 is still unexplained. On this file every estimator except the crash-driven lagged window
  gives about a quarter of it.
