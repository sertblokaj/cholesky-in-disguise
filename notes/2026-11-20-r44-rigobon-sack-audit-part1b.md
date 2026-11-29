# 2026-11-20 (r44) - Rigobon-Sack audit, part 1b: verified table, an unexplained gap, and their own threshold test

Scripts: scratchpad r43/ (t3.py, t7.py, t8.py, c1.py; outputs t3.txt, t7.txt, t8.txt, c1.txt), packed as
r44_code.zip. Builds on r43. Still published numbers only; no raw data.

## 0. Summary

- **Table 3 is now verified.** A second, independent reading of the NBER working paper gives exactly the numbers
  used in r43. The caveat about the automatic extraction of Table 3 is removed.
- **The gap is real and unexplained.** From the verified Table 3 their own equation (11) gives beta = 0.0161
  (regimes 1-2-3), not the reported 0.02139. Two checks reach this value: our joint diagonalisation and the
  quadratic a beta^2 - b beta + c = 0 with the printed definitions of a, b and c. Rounding in Table 3 cannot
  explain a 25 percent gap.
  - Possible reasons: the reported number is a bootstrap mean (the paper does not report a separate point
    estimate), or Table 3 is a rounded summary of slightly different inputs. Without their data this stays open.
- **Their own robustness table moves in the direction our theory predicts.** Their Table 7 reports beta = 0.0095
  with a threshold of 0.5 s.d., 0.0214 with 1 s.d. and 0.0318 with 2 s.d. A looser threshold admits more ordinary,
  mixed dates. By our theory that pulls the estimate toward the artifact value, which here is about zero. Their
  Table 6 (random 3- and 6-month splits, which are not chosen from the data) gives means of 0.033 and 0.036.
- **But this is not strong evidence on its own.**
  - Large samples: in a model calibrated to Table 3, the estimate hardly changes with the threshold.
  - Finite samples: at their sample size, a rise as large as theirs (0.022 or more from 0.5 to 2 s.d.) occurs by
    chance in 9-16 percent of simulated samples.
  - The paper's bootstrap treats the regimes as fixed, so it understates how noisy this comparison is.
- **The tension worth resolving with raw data.** A model with weaker true volatility contrasts and a larger true
  beta (0.035 or more) reproduces the rising pattern, but it fits Table 3 less well. Which of the two holds decides
  whether their headline understates the policy response by 5-10 percent or by a third or more.

## 1. Verification of Table 3 (NBER WP 8350, printed p. 11)

"Table 3: Regimes for Variance-Covariance Matrix". All variables in percentage points.

| Regime | Variance of policy shocks | Variance of stock market shocks | Covariance | Frequency |
|---|---|---|---|---|
| 1 | 0.00226 | 0.5238 | -0.00262 | 90.2% |
| 2 | 0.00374 | 2.4732 | 0.02757 | 3.1% |
| 3 | 0.02326 | 4.5422 | 0.03907 | 2.6% |
| 4 | 0.01059 | 0.4659 | -0.02462 | 4.1% |

Identical to the values used in r43.

## 2. The reconstruction gap

**Their model** (printed pp. 8-10 and Appendix A, pp. 23-24): a policy reaction function and a stock market
equation, with a common shock z whose variance changes across regimes. The policy shock variance is constant
across regimes. Differences of regime covariance matrices, Omega_21 = Omega_2 - Omega_1 and
Omega_31 = Omega_3 - Omega_1, remove the policy shock. They lead to equation (11):

    a beta^2 - b beta + c = 0, with
    a = Omega31,22 Omega21,12 - Omega21,22 Omega31,12,
    b = Omega31,22 Omega21,11 - Omega21,22 Omega31,11,
    c = Omega31,12 Omega21,11 - Omega21,12 Omega31,11.

**From Table 3:** a = 0.04005, b = -0.03499, c = -0.000572. The roots are +0.0161 and -0.890. The second root is the
inverse solution the paper mentions.

**All regime triples** (our value from Table 3 against the paper's Table 4 bootstrap mean and median):

| Regimes | From Table 3 | Paper, mean | Paper, median |
|---|---|---|---|
| 1-2-3 | 0.0161 | 0.0214 | 0.0212 |
| 1-2-4 | 0.0167 | 0.0211 | 0.0208 |
| 1-3-4 | 0.0221 | 0.0273 | 0.0169 |
| 2-3-4 | 0.0199 | 0.1402 | 0.0191 |

No consistent mapping exists between the two columns. The paper reports the bootstrap mean as the estimate ("an
estimated coefficient beta of 0.02139" equals the Table 4 mean 0.021386). The garbled appendix equations (15)-(16)
could not be read reliably, so a different formula cannot be ruled out.

## 3. Their threshold test against our theory (t7.py, t8.py)

**Published values** (bootstrap means; regimes 1-2-3; 30-day window):

| Threshold | 0.5 s.d. | 1 s.d. | 2 s.d. | Random 3-month split | Random 6-month split |
|---|---|---|---|---|---|
| beta | 0.0095 | 0.0214 | 0.0318 | 0.0333 | 0.0360 |
| Bootstrap s.d. | 0.0029 | 0.0058 | 0.0099 | 0.190 | 0.214 |

**Prediction.** A looser threshold puts more ordinary, mixed dates into the high-variance regimes, which enlarges
the mechanical part of the contrast and pulls beta toward the artifact value (about -0.003 to -0.006, r43). So
beta should rise with the threshold, and exogenous splits should not be pulled down. Both happen in their tables.

**Large-sample check (n = 2,000,000), their estimator, beta at 0.5 / 1 / 2 s.d.:**

| Design | True beta | Centered window | Trailing window | Lagged window |
|---|---|---|---|---|
| B: calibrated to Table 3 | 0.020 | 0.0192 / 0.0191 / 0.0173 | 0.0179 / 0.0177 / 0.0154 | 0.0200 / 0.0197 / 0.0196 |
| C: as B, t5 innovations | 0.020 | 0.0186 / 0.0188 / 0.0167 | 0.0169 / 0.0170 / 0.0154 | 0.0195 / 0.0202 / 0.0215 |
| D: as B, 10-day episodes | 0.020 | 0.0167 / 0.0161 / 0.0128 | 0.0118 / 0.0102 / 0.0066 | 0.0207 / 0.0195 / 0.0172 |
| E: weak volatility (x2-3) | 0.020 | -0.0010 / 0.0031 / 0.0091 | -0.0018 / 0.0015 / 0.0082 | 0.0193 / 0.0220 / 0.0206 |
| H: medium volatility (x3-5) | 0.035 | 0.0188 / 0.0266 / 0.0262 | 0.0166 / 0.0219 / 0.0225 | 0.0338 / 0.0327 / 0.0334 |
| I: medium volatility (x3-5) | 0.050 | 0.0301 / 0.0359 / 0.0393 | 0.0293 / 0.0304 / 0.0348 | 0.0459 / 0.0480 / 0.0485 |

- When the model is calibrated to Table 3 (B-D), the estimate is flat in the threshold or falls slightly at 2 s.d.
  The 2 s.d. regimes are small, and their mechanical part is not smaller.
- The paper's rising pattern appears only when the true volatility contrast is weaker (E, H, I). Then the
  mechanical part is a larger share, and the true beta is well above the published estimate (H: 0.035 against
  0.027 at 1 s.d.; I: 0.050 against 0.036-0.040).
- Lagged windows are flat and unbiased in every design.

**Finite-sample check (200 samples of 2,733 days), their estimator:**

| Design | Window | Median beta at 0.5 / 1 / 2 s.d. | Rise from 0.5 to 2 s.d., median [10th, 90th] | Share with rise >= 0.022 |
|---|---|---|---|---|
| B | centered | 0.0149 / 0.0156 / 0.0153 | +0.0007 [-0.030, +0.026] | 0.11 |
| B | trailing | 0.0127 / 0.0145 / 0.0144 | +0.0002 [-0.032, +0.030] | 0.16 |
| C | centered | 0.0169 / 0.0179 / 0.0173 | +0.0001 [-0.026, +0.020] | 0.10 |
| D | centered | 0.0159 / 0.0164 / 0.0162 | -0.0000 [-0.025, +0.018] | 0.09 |
| H | centered | 0.0160 / 0.0225 / 0.0235 | +0.0056 [-0.034, +0.030] | 0.21 |

- A rise as large as the paper's occurs in 9-16 percent of samples even when the model is calibrated to Table 3.
  The paper's pattern is suggestive, not decisive.
- The rise varies far more across samples than their bootstrap standard deviations suggest. Their bootstrap draws
  covariance matrices with the regimes held fixed, so it ignores the randomness of the regime classification
  itself.
- Between 1 and 15 percent of samples per cell were dropped because the estimator failed (mostly too few dates in a
  regime at the 2 s.d. threshold).

## 4. What this means for the audit

1. The headline "policy reacts positively to stocks" is not produced by the artifact (r43 stands).
2. The size of the reaction is uncertain in a way the paper does not show. Under the Table 3 calibration the
   attenuation is 5-10 percent. Under weaker true contrasts, which are consistent with their threshold table, it
   is a third or more.
3. The decisive test needs the raw daily data: re-estimate with centered, trailing and lagged windows. The lagged
   estimate is unbiased in every design above.

## 5. Data for part 2

The planned file, ECBData.csv (Ehrmann, Fratzscher and Rigobon 2011 replication data, ZBW Journal Data Archive),
cannot be downloaded from here. The sandbox proxy refuses the host, and the web-fetch tool is refused by the site's
robots.txt. The file must be downloaded by hand from:
https://journaldata.zbw.eu/dataset/496465b3-c54b-4a8f-9607-618e2c68b42c

## 6. Limits

- The appendix equations (15)-(16) were garbled in extraction. The reconstruction gap may come from a formula we
  could not read.
- No common shock and no macro controls in the calibrated model.
- 200 samples per cell in the finite-sample check.
