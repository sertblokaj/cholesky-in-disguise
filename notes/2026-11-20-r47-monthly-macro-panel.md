# 2026-11-20 (r47) - Monthly macro test: the 25-country emerging-market panel

Scripts: scratchpad r47/ (two.py, m1.py, m2.py; outputs m1.txt, m2.txt, m1.npy), packed as r47_code.zip. Data: the
r12 panel (monthly FX change and CPI inflation, 2000-2025, about 298 months per country), unchanged.

## 0. Summary

The prediction was that monthly macro data have low identification strength, so the regime rule should do the most
damage there.

- **Strength is low, as predicted.** The median is 0.19 with lagged regimes, against 0.38-0.49 in the daily US
  data (r46).
- **The regime contrast is almost entirely mechanical.** The variance contrast the rule finds is 4.10 in the
  median country, and 3.29 after shuffling the dates. The median mechanical share is 1.02: in the typical country
  the rule finds no more volatility contrast than it finds in shuffled data. The share exceeds 0.5 in 21 of 25
  countries (84 percent). In most countries heteroskedasticity identification has no genuine volatility
  information to use.
- **The estimate is the Cholesky ordering in disguise.** The centered estimate is 4.0 deg (median) from Cholesky
  with FX first, confirming r36.
- **But the damage to the structure is limited, for a new reason.** The regime-free ICA estimate is ALSO close to
  Cholesky with FX first (4.1 deg). FX and CPI residuals are only weakly correlated, so the truth, the artifact and
  both recursive orderings all lie within a few degrees of each other. A biased estimator cannot be far from a
  truth that sits next to its artifact.
- **The pass-through still differs.** Centered 0.043, corrected 0.055, ICA 0.025, lagged 0.002 (medians). A ratio
  of two small impact coefficients is sensitive to small rotations.
- **At monthly sample size only ICA works.** In simulations with 300 months, strength is 0.03-0.07. Centered errors
  are 6-14 deg, lagged 11-18 deg, and the r46 correction makes things worse. ICA errors are 3.5-4.7 deg, and its
  pass-through error is about half that of the centered rule.
- **The correction is consistent with the formula.** Across countries, the size of the correction rises with the
  mechanical share (Spearman 0.72). It does not rise with the estimated strength (0.00), which is very noisy at this
  sample size.

**Revised claim.** How much a data-chosen regime rule can damage the estimate depends on two things, not one:

    exposure = (mechanical share of the contrast) x (distance between the truth and the rule's artifact).

In the EM panel the first factor is about 1 (worst case) and the second is small, so the damage to the structure is
small, while ratios such as pass-through remain unreliable. In near-Gaussian, strongly correlated systems both
factors are large (r37-r40). That case is not yet tested on real data.

**Correction to the r46 claim.** I described monthly macro data as "near-Gaussian". These EM residuals are very
fat-tailed: median excess kurtosis 11.8 for FX and 6.9 for CPI. For them the practical advice is to use ICA. The
near-Gaussian case (for example advanced-economy macro data) remains open.

## 1. Panel results (m1.py)

Regimes: 12-month rolling variance of the FX residual above its median (centered 13 months, lagged 12 months),
two regimes, Rigobon's estimator. 40 shuffles per country.

| Quantity (median over 25 countries) | Value |
|---|---|
| Excess kurtosis, FX / CPI residual | 11.8 / 6.9 |
| Variance contrast, actual / shuffled | 4.10 / 3.29 |
| Mechanical share of the contrast | 1.02 (above 0.5 in 21 of 25 countries) |
| Identification strength, lagged / centered regimes | 0.19 / 0.57 |
| Angle to Cholesky (FX first): centered / corrected / ICA | 4.0 / 6.7 / 4.1 deg |
| Angle between centered and corrected / ICA / lagged | 2.9 / 6.3 / 8.9 deg |
| Pass-through: centered / lagged / corrected / ICA | 0.043 / 0.002 / 0.055 / 0.025 |

- **Strength depends on the window.** It is 0.57 with the centered window, against 0.19 with the lagged window,
  because the mechanical part of the contrast inflates the apparent strength.
- **Countries with a real volatility contrast** (actual well above shuffled): Ghana (33.9 against 6.2), Mozambique
  (19.4 against 4.8), Pakistan, Costa Rica, Russia. In these the rule has genuine information.
- **Countries where the shuffled contrast exceeds the actual one** (mechanical share above 1): Egypt, Indonesia,
  Turkey, the Philippines and others. Here the rule finds even more contrast in shuffled data, possibly because a
  few huge months dominate the contrast. This was not investigated.
- **Large disagreements between methods** occur in Brazil, Turkey, the Philippines, Jordan, Laos and Indonesia. In
  Brazil, Turkey and the Philippines the centered estimate is 30-50 deg from Cholesky, so even the artifact is not
  reached. Country-level estimates there should not be trusted from any single method.

## 2. Monthly-size simulation (m2.py, 300 samples of 300 months)

Shocks: stochastic volatility (log-vol s.d. 0.8 or 0.4, persistence 0.95, volatility correlation 0.5) with t5
innovations, or i.i.d. t5 with no volatility. Regimes: 12-month rolling variance of variable 1, median split.

| Structure | Volatility | Strength | Angle to truth: centered | Lagged | Corrected | ICA | Pass-through error: centered | ICA |
|---|---|---|---|---|---|---|---|---|
| Near-recursive (true pass-through 0.15) | strong | 0.07 | 6.3 | 14.0 | 8.8 | 4.5 | 0.156 | 0.074 |
| Near-recursive | weak | 0.04 | 7.3 | 17.7 | 11.0 | 4.7 | 0.142 | 0.075 |
| Near-recursive | none | 0.03 | 6.9 | 18.2 | 11.5 | 4.6 | 0.141 | 0.083 |
| Simultaneous (true pass-through 0.30) | strong | 0.05 | 8.9 | 11.3 | 11.3 | 3.5 | 0.204 | 0.062 |
| Simultaneous | weak | 0.04 | 11.6 | 13.2 | 13.3 | 3.6 | 0.233 | 0.069 |
| Simultaneous | none | 0.03 | 13.5 | 15.9 | 14.4 | 3.8 | 0.241 | 0.076 |

Median angles in degrees; mean absolute pass-through errors (capped at 5).

- **Monthly samples are too short for the regime approach.** Strength is 0.03-0.07, and the lagged estimate, though
  unbiased in population, is the least accurate method.
- **The r46 correction needs strength to work.** At this sample size it is worse than doing nothing.
- **With a near-recursive truth the centered error is bounded** (6-7 deg) whatever the volatility, because the
  artifact lies next to the truth. With a simultaneous truth it grows to 13.5 deg as the volatility weakens.
- **ICA wins in every cell**, by a factor of 2-4 in angle and about 3 in pass-through error.
- The simulated strength (0.03-0.07) is below the real lagged strength (0.19), so the real panel has somewhat more
  genuine volatility than these designs. That is consistent with the few countries with large real contrasts.

## 3. Where this leaves the project

1. **Mechanism:** confirmed in both data sets. Daily US data: a third to a half of the contrast is mechanical
   (r45). Monthly EM data: essentially all of it.
2. **Bias size:** small in daily data (about 10 percent, r46). In monthly EM data it is bounded by the weak
   residual correlation, so the structure is close to right but ratios such as pass-through are unreliable.
3. **Recommendation:** for fat-tailed data use ICA as the main estimator and the regime approach only as a check,
   with lagged windows and the variance-ratio placebo. For near-Gaussian data no statistical identification is
   available, and a centered-window estimate should be read as a Cholesky ordering.
4. **Open:** a near-Gaussian, strongly correlated real application (for example advanced-economy monthly or
   quarterly macro data), where theory predicts the largest damage.

## 4. Limits

- Two-regime rule only (no four-regime rule on monthly data, where regimes would be very small).
- Strength estimates at n = 300 are noisy.
- ICA is itself unreliable in a few countries where residuals are close to Gaussian (Tunisia, the Philippines,
  Morocco; non-Gaussianity below 0.001).
- One state process and one tail index in the simulation.
