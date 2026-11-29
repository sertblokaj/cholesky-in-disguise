# 2026-11-20 (r45) - Rigobon-Sack audit, part 2: re-estimation on raw daily data

Scripts: scratchpad r45/ (data.py, rs.py, p0.py to p3.py, run.sh; outputs p0.txt to p3.txt), packed as
r45_code.zip. Data: ECBData.csv, the replication file of Ehrmann, Fratzscher and Rigobon (2011), downloaded by the
user from the ZBW Journal Data Archive (CC-BY 4.0) and read in isolated mode.

## 0. Summary

- **Data.** The file has no header, so the column roles were inferred from the values:
  - column 7: US 3-month interest rate;
  - column 10: S&P 500 index (911.29 on 2008-11-13, the known close);
  - columns 12-40: 29 macro news surprise series.

  These are the two Rigobon-Sack variables, but the file is not their data set. Their period has 3,751 trading
  days in this file, while the paper reports 2,733 observations. The interest rate series may also differ.
- **Their regime structure is reproduced closely.** With their rule (30-day rolling variance above mean + 1 s.d.,
  four regimes) the regime shares are 0.918 / 0.014 / 0.020 / 0.048 (paper 0.902 / 0.031 / 0.026 / 0.041). Interest
  rate variances and the tranquil-regime covariance are close to Table 3. Stock variances in the high regimes are
  much larger because the October 1987 crash is in this sample.
- **The estimate is much smaller than theirs, and fragile.** At their 1 s.d. threshold, across window type, sample
  and crash in or out, the estimated policy response ranges from about 0.004 to 0.025. The paper reports
  0.021. With their own rule and a centered window, this file gives 0.013, and 0.008 with a trailing window.
- **One date moves it a lot.** Removing only 19 and 20 October 1987 changes the lagged-window estimate from 0.025
  to 0.016. This is the single-date leverage problem of r31-r35.
- **Lagged windows give larger estimates before 2000**, as the theory predicts. Lagged exceeds centered in 83-86
  percent of block-bootstrap draws (median gap +0.004 to +0.012). The 10-90 percent intervals of the gap include
  zero, and the pattern does not appear in 2000-2008.
- **The placebo shows that much of the regime contrast is mechanical.** Shuffling the dates destroys every real
  volatility episode. Yet the rule still produces variance ratios of 2.2-2.6 (fat tails), against actual ratios of
  3.5-6.0 without the crash. With the crash in the sample, the stock contrast of the "both high" regime is entirely
  mechanical: 18.1 actual against 18.7 shuffled.
- **The estimate does not use the timing of volatility.** On shuffled data the estimator returns about the same
  beta as on the real data (for example 0.0065 against 0.0054, and 0.0082 against 0.0062). The positive estimate
  is therefore what the rule and the fat tails deliver even without any volatility timing. The heteroskedasticity
  the method relies on adds little identifying information here.
- **A regime-free check (ICA)** gives 0.004-0.005 without the crash. That agrees with the centered and shuffled
  values, not with the lagged one. ICA assumes independent shocks, which common volatility violates, so it is not a
  clean benchmark either.

**Verdict.** The sign (policy reacts positively to stock prices) survives every specification. The size does not.
In these data the published 0.021 is reached only with lagged windows on the sample that includes the crash.
Most of the apparent heteroskedasticity identification is produced by the regime rule and the fat tails, not by
the timing of volatility.

## 1. Data checks (p0.py)

**Reduced form.** Five lags of both variables, a constant and the 29 news surprises, 1985:3-1999:12, n = 3,751.
Residual standard deviations: 5.81 basis points (rate) and 1.007 percent (stocks). Correlation +0.024.

**Regimes with their rule, against their Table 3** (centered window, controls included):

| Regime | Share (paper) | Var. rate (paper) | Var. stocks (paper) | Covariance (paper) |
|---|---|---|---|---|
| 1 both low | 0.918 (0.902) | 0.00242 (0.00226) | 0.695 (0.524) | -0.00259 (-0.00262) |
| 2 stocks high | 0.014 (0.031) | 0.00319 (0.00374) | 5.13 (2.47) | +0.0558 (+0.0276) |
| 3 both high | 0.020 (0.026) | 0.02186 (0.02326) | 12.60 (4.54) | +0.1555 (+0.0391) |
| 4 rate high | 0.048 (0.041) | 0.01274 (0.01059) | 1.07 (0.47) | -0.0068 (-0.0246) |

## 2. Estimates by sample, window and threshold (p1.py)

beta from their equation (11) with regimes 1-2-3, at thresholds 0.5 / 1 / 2 s.d. ("n.a." = a regime is empty).

| Sample | Centered | Trailing | Lagged |
|---|---|---|---|
| 1985:3-1999:12 | 0.011 / 0.013 / n.a. | 0.008 / 0.008 / n.a. | 0.026 / 0.025 / n.a. |
| Same without Oct-Dec 1987 | 0.009 / 0.005 / 0.008 | 0.007 / 0.011 / 0.011 | 0.008 / 0.015 / 0.015 |
| 1988-1999 | 0.006 / 0.006 / 0.012 | 0.006 / 0.012 / 0.013 | 0.007 / 0.014 / 0.015 |
| 2000-2008:11 | 0.005 / 0.007 / 0.009 | 0.001 / 0.005 / 0.009 | 0.003 / 0.004 / 0.011 |

- The estimate tends to rise with the threshold, as in their Table 7 and as the mechanical-attenuation argument
  predicts (r44). The pattern is not uniform.
- Four-regime quasi-ML gives smaller and less stable values (-0.010 to 0.036; p1.txt).
- Without the macro controls the centered estimate is 0.011 instead of 0.013 (p0.txt).

## 3. Uncertainty including the regime classification (p2.py)

Stationary block bootstrap of residual dates (mean block 60 days), regimes recomputed in every draw, 300 draws,
threshold 1 s.d. Median beta [10th, 90th percentile]:

| Sample | Centered | Trailing | Lagged | Lagged minus centered | Share > 0 |
|---|---|---|---|---|---|
| 1985:3-1999:12 | 0.007 [0.001, 0.016] | 0.009 [-0.007, 0.020] | 0.022 [0.003, 0.037] | +0.012 [-0.004, +0.028] | 0.84 |
| Without Oct-Dec 1987 | 0.007 [0.001, 0.011] | 0.009 [0.003, 0.013] | 0.013 [0.004, 0.023] | +0.006 [-0.001, +0.015] | 0.86 |
| 1988-1999 | 0.007 [0.001, 0.012] | 0.008 [0.003, 0.013] | 0.010 [0.002, 0.020] | +0.004 [-0.002, +0.011] | 0.83 |
| 2000-2008:11 | 0.006 [0.003, 0.010] | 0.005 [-0.009, 0.013] | 0.005 [-0.012, 0.012] | -0.001 [-0.016, +0.007] | 0.37 |

The bootstrap spread is larger than the paper's bootstrap standard deviation (0.0058), because here the regimes are
re-estimated in every draw.

## 4. Shuffle placebo (p2.py, 300 shuffles, threshold 1 s.d.)

| Sample | Window | Actual beta | Shuffled beta, median [10th, 90th] | Actual variance ratios | Shuffled (mechanical) ratios |
|---|---|---|---|---|---|
| 1985:3-1999:12 | centered | 0.013 | 0.013 [-0.013, 0.021] | 7.4, 18.1, 9.1, 5.3 | 3.5, 18.7, 3.2, 2.7 |
| Without Oct-Dec 1987 | centered | 0.005 | 0.007 [0.000, 0.013] | 4.0, 4.2, 5.8, 3.7 | 2.5, 2.3, 2.2, 2.3 |
| Without Oct-Dec 1987 | trailing | 0.011 | 0.006 [-0.000, 0.013] | 3.5, 3.5, 6.0, 2.9 | 2.5, 2.4, 2.2, 2.3 |
| 1988-1999 | centered | 0.006 | 0.008 [0.001, 0.014] | 3.9, 4.5, 6.7, 3.8 | 2.6, 2.3, 2.2, 2.4 |
| 2000-2008:11 | centered | 0.007 | 0.002 [-0.004, 0.007] | 5.2, 15.9, 31.1, 17.4 | 2.6, 2.5, 5.8, 5.3 |

Variance ratios: stocks in regimes 2 and 3, then rate in regimes 3 and 4, each relative to regime 1.

- **Mechanical contrast.** With fat tails the rule alone produces ratios of 2.2-2.6, much more than the 1.5 of
  Gaussian data (r43). Before 2000, without the crash, a third to a half of the measured contrast is mechanical.
- **The estimate is not driven by volatility timing.** Before 2000 the actual beta lies inside the shuffled range
  in every case. Shuffled data have the same fat tails but no volatility episodes, so the estimate comes from the
  rule plus the tails (r38, Theorem E), not from the heteroskedasticity the method relies on.
- **2000-2008 is the partial exception.** The actual contrasts are far above the mechanical ones, and the actual
  beta (0.007) is well above the shuffled median (0.002), near the top of the shuffled range. Volatility timing
  carries some information in that period.

## 5. Regime-free benchmark: ICA (p3.py)

Logcosh non-Gaussian identification on the same residuals, no regimes, block bootstrap with 300 draws.

| Sample | Excess kurtosis (rate, stocks) | ICA beta | Bootstrap median [10th, 90th] |
|---|---|---|---|
| 1985:3-1999:12 | 8.7, 73.1 | 0.013 | 0.011 [0.003, 0.019] |
| Without Oct-Dec 1987 | 5.4, 5.7 | 0.004 | 0.004 [0.001, 0.008] |
| 1988-1999 | 6.5, 6.1 | 0.005 | 0.005 [0.001, 0.008] |
| 2000-2008:11 | 35.8, 7.3 | 0.002 | 0.002 [0.000, 0.004] |

The ICA values agree with the centered and shuffled estimates, not with the lagged ones. ICA assumes independent
shocks, and shared volatility episodes violate that, so this check is indicative only.

## 6. What the audit establishes

1. **Sign:** robust. Every specification gives a positive policy response.
2. **Size:** not robust. 0.004-0.025 across reasonable specifications at the 1 s.d. threshold, against 0.021
   published. The published
   value sits at the top of this range.
3. **Mechanism:** in 1985-1999 the regime rule and the fat tails, not the timing of volatility, deliver the
   estimate. The placebo test detects this, and it would not have been visible from the usual diagnostics.
4. **Single dates matter:** two crash days move the lagged estimate by 0.009.
5. **Window type:** lagged windows give larger estimates before 2000 in most bootstrap draws, as predicted. The
   evidence is moderate (83-86 percent of draws, intervals include zero).

## 7. Limits

- Not the authors' data set: a different number of observations, and the series definitions are inferred.
- Column roles were inferred from values. A codebook should confirm them.
- Common shock not modelled. Their estimator handles it, but our quasi-ML version does not.
- 300 bootstrap draws and 300 shuffles per cell.
- ICA is not a clean benchmark under shared volatility.
- The Ehrmann-Fratzscher-Rigobon model itself (six markets, extra restrictions) was not re-estimated.
