# 2026-11-14 (r36) - Search for a counterintuitive result: "Cholesky in disguise"

Scripts: scratchpad r36/ (sel.py, sel2.py, rs.py, em.py, placebo.py, blipchol.py), packed as r36_code.zip.
Status: pilot. Small replication counts (12-200 per cell). One web page could not be read (see section 6).

## 0. The finding in one paragraph

Statistical identification is used because it needs no ordering assumption. The pilot shows that in two common
situations it quietly returns a recursive (Cholesky) ordering anyway, and the ordering is chosen by an artifact:

1. **Data-chosen volatility regimes.** If the regimes are sorted on the realised volatility of one variable, with a
   window that contains the current date, identification through heteroskedasticity returns the Cholesky
   decomposition with that variable ordered FIRST. This happens even in i.i.d. data with constant variances and a
   non-recursive true structure, and the usual checks report strong heteroskedasticity.
2. **Data errors in one variable.** Two blips of 8 s.d. in one variable (300 observations) make both methods
   (heteroskedasticity and ICA) return the Cholesky decomposition with that variable ordered LAST.

So the method can produce a confident structural answer from data that contain no identifying information at all.
The leading survey of this literature (Lewis, "Identification based on higher moments", section 3.1) notes that
regimes built from squared residuals may bias the estimates and says the issue "has not been explored in the
literature".

## 1. Why it happens (proof for the simplest case)

Let u_t be i.i.d. N(0, Sigma), with any true B. Write u_2t = beta u_1t + v_t, where v_t is independent of the whole
path of u_1. Let the regime of date t be any function of variable 1's residuals (a threshold on u_1t^2, or on a
rolling window of u_1^2 that includes date t). Then in regime r

    Cov(u_t | regime r) = a_r sigma_1^2 (1, beta)(1, beta)' + diag(0, sigma_v^2) = C diag(a_r, 1) C',

where C is the Cholesky factor of Sigma with variable 1 first and a_r = Var(u_1t | regime r) / sigma_1^2. The
selection makes a_r differ across regimes, so the regime covariance matrices differ, and the unique matrix that
diagonalises all of them is C. The "identified" shock whose variance changes is variable 1's own reduced-form
innovation. With a window that excludes the current date (lagged), a_r is the same in every regime under i.i.d.
data: no spurious contrast, and the method honestly reports no identification.

## 2. Simulation A: i.i.d. Gaussian data, no heteroskedasticity (sel.py)

True B = [[1, 0.5], [0.3, 1]], which is 26.6 deg from Cholesky(variable 1 first) and 16.7 deg from Cholesky(variable
2 first). Regimes: rolling variance of ONE variable above its median. Medians over 60-200 samples.

| Sorted on | Window | n | Estimated variance ratios | Angle to true B | Angle to Cholesky (sort variable first) | Robust Wald (5% critical value 3.84) |
|---|---|---|---|---|---|---|
| variable 1 | current date only | 3,000 | 1.02, 13.1 | 26.4 | 0.7 | 1,748 |
| variable 1 | centered, 5 | 3,000 | 1.00, 2.82 | 25.7 | 2.0 | 236 |
| variable 1 | centered, 21 | 3,000 | 1.00, 1.65 | 26.6 | 5.3 | 45.7 |
| variable 1 | trailing 30 (includes date) | 3,000 | 1.00, 1.51 | 27.6 | 4.8 | 34.1 |
| variable 1 | lagged 30 (excludes date) | 3,000 | 0.94, 1.05 | 25.7 | 29.7 | 1.6 |
| variable 2 | centered, 21 | 3,000 | 1.00, 1.65 | 17.5 | 3.7 | 47.8 |
| variable 1 | centered, 21 | 300 | 0.96, 1.65 | 25.7 | 12.6 | 5.4 |

The spurious result looks exactly like a textbook success: one shock's variance changes by a factor of 1.5-2.8, the
other's stays at 1.00, and the strength test rejects overwhelmingly.

## 3. Simulation B: the rule of Rigobon and Sack (2003) (rs.py)

Rule (verified from NBER WP 8350, section 4): thirty-day rolling variance of each reduced-form residual, "high" if
more than one standard deviation above its average, four regimes. The paper does not say whether the window contains
the current day. Daily n = 3,700; true coefficients +0.40 and -0.60; 12 samples per cell; median [10th, 90th pct].

| True volatility process | Window | Coefficient 1 (true +0.40) | Coefficient 2 (true -0.60) | LR test of equal covariances (5% critical value 16.9) |
|---|---|---|---|---|
| none (i.i.d.), not identified | centered | -0.00 [-0.12, +0.05] | -0.17 [-0.23, -0.05] | 107 |
| none (i.i.d.), not identified | trailing | -0.07 [-0.13, +0.03] | -0.09 [-0.21, -0.01] | 105 |
| none (i.i.d.), not identified | lagged | +0.14 [-0.61, +0.67] | -0.34 [-0.89, +0.59] | 9 |
| one common GARCH factor, not identified | centered | -0.14 [-0.34, -0.02] | -0.01 [-0.16, +0.27] | 676 |
| one common GARCH factor, not identified | lagged | -0.09 [-0.74, +0.51] | -0.09 [-0.74, +0.80] | 302 |
| independent GARCH per shock, identified | centered | +0.36 [+0.30, +0.41] | -0.55 [-0.59, -0.50] | 710 |
| independent GARCH per shock, identified | trailing | +0.32 [+0.24, +0.36] | -0.54 [-0.57, -0.42] | 574 |
| independent GARCH per shock, identified | lagged | +0.39 [+0.37, +0.41] | -0.58 [-0.63, -0.55] | 441 |

Reading:
- When the data hold no identifying information, windows that contain the current day give tight, wrong estimates
  and a strongly significant heteroskedasticity test. Lagged windows give wide, honest estimates.
- When the method's assumption holds strongly (independent GARCH), the damage is modest: estimates shrink 8-20
  percent toward the artifact. So the size of the bias depends on how much of the regime contrast is real. This is
  the analogue of weak-instrument bias toward OLS.
- This does NOT show that the Rigobon-Sack estimates are wrong. It shows that their regime rule can manufacture
  identification, so the result needs a check with their data.

## 4. Real data: 25 emerging markets and a shuffle placebo (em.py, placebo.py)

Monthly FX change and CPI inflation, 2000-2025, VAR residuals; regimes from a 12-month rolling variance.

- **The structure follows the sorting variable.** With centered windows sorted on FX volatility, the estimated B is
  4.0 deg (median) from Cholesky(FX first) and closer to it than to the other ordering in 20 of 25 countries. Sorted
  on CPI volatility it is closer to Cholesky(CPI first) in 15 of 25. The pass-through sign differs between the two
  sortings in 15 of 25 countries. The two orderings are only 8.7 deg apart in these data, so this test is weak.
- **Shuffle placebo.** Randomly permuting the dates of the residuals destroys every true volatility regime.

| Window | Variance contrast, actual | Contrast after shuffling dates | Share of shuffles "significant" (robust Wald) | Shuffled B to Cholesky(FX first) | Countries whose actual contrast beats 95% of shuffles |
|---|---|---|---|---|---|
| centered (contains the month) | 4.10 | 3.22 | 0.86 | 5.6 deg | 5 of 25 |
| lagged (previous 12 months) | 2.31 | 1.82 | 0.21 | 18.2 deg | 9 of 25 |

  With centered windows, most of the apparent heteroskedasticity is mechanical: shuffled data give nearly the same
  contrast and the estimate lands on the Cholesky ordering. The shuffle is a placebo anyone can run: if the
  identification survives shuffling the dates, it is an artifact.
- Side result: even with lagged windows (our own earlier specification), the regime contrast beats the placebo in
  only 9 of 25 countries.

## 5. Second route: blips in one variable (blipchol.py)

Gaussian shocks (no true non-Gaussianity), exogenous regimes with no variance change, n = 300, 40 samples.

| Method | Blips in variable 1 | Angle to true B | To Cholesky(variable 1 first) | To Cholesky(variable 1 last) |
|---|---|---|---|---|
| ICA | none | 34.8 | 27.9 | 34.6 |
| ICA | 2 of 8 s.d. | 18.6 | 36.4 | 4.9 |
| ICA | 4 of 8 s.d. | 16.4 | 35.6 | 2.4 |
| Heteroskedasticity | none | 27.9 | 26.8 | 31.8 |
| Heteroskedasticity | 2 of 8 s.d. | 18.1 | 37.1 | 3.4 |
| Heteroskedasticity | 4 of 15 s.d. | 16.5 | 37.2 | 3.6 |

A blip moves one variable only, so it creates a "shock" that points along a coordinate axis. That is the recursive
ordering with the blip variable last. This links to r13 (direction of extreme events) and r35 (capture).

## 6. Novelty check (web, 2026-11-14)

- Lewis, "Identification based on higher moments" (cemmap CWP 03/24; Annual Review of Economics), section 3.1:
  Rigobon and Sack (2003) date regimes from rolling averages of squared reduced-form residuals; such regimes depend on
  the realised shocks, so the shock covariance may not be diagonal within an estimated regime, possibly biasing
  results; this "has not been explored in the literature".
- Rigobon and Sack (2003, NBER WP 8350): regime rule verified; they state the estimates are consistent even if the
  heteroskedasticity is misspecified (an argument that treats the windows as unrelated to the shocks).
- Ehrmann and Fratzscher (Bank of Canada WP 2015-13): regimes from reduced-form residuals at least one standard
  deviation above the full-sample average for five days, with single-country regimes; no discussion of this bias.
- Related known result with a different object: conditioning on high-volatility periods biases correlation
  coefficients (Forbes and Rigobon 2002). Not checked on the web in this session.
- NOT READ: arXiv 2610.41361, "Identification through Heteroskedasticity in One Lemma: Partial Identification, an
  Eigenvalue Construction, and a Caution on Rank Tests" (October 2026). The site rate-limited two attempts. It must be
  read before any novelty claim.
- No paper found that shows the collapse to a Cholesky ordering or proposes the shuffle placebo. Web search only.

## 7. Other candidates considered (lower rank)

- Statistical identification under nonlinearity estimates crisis-time transmission: already made by Kolesar and
  Plagborg-Moller ("the ugly"). Not checked in detail.
- Agreement across identification methods is not independent evidence (r27): true but a smaller point.
- Identification from the calm bulk of the data instead of the tails: risky, informative only for peaked densities.
- Heteroskedasticity-based instruments in micro (Lewbel): same mechanism likely, outside macroeconometrics.

## 8. Verdict and next steps

Verdict: PROMISING, the most counterintuitive result so far, with a two-line proof and a clear practical tool. Not
yet a claim about any published paper.

1. Read arXiv 2610.41361 and search Google Scholar for "endogenous regimes" in identification through
   heteroskedasticity.
2. General theorem: k variables, any rule based on one variable (only that variable's innovation is "identified");
   rules based on several variables; non-Gaussian data; bias formula when true heteroskedasticity exists
   (bias proportional to the mechanical share of the contrast).
3. Audit with real data: a published study that uses residual-based regimes (Rigobon-Sack style), if its data are
   public; run the shuffle placebo and lagged-window versions.
4. Check the AER model: is the September 2008 shock close to a one-variable (industrial production) column?
