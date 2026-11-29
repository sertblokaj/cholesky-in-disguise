# 2026-11-14 (r37) - Data-chosen volatility regimes: novelty check, propositions and simulations

Scripts: scratchpad r37/ (lib.py, s1.py to s6b.py; outputs s1.txt to s6b.txt), packed as r37_code.zip.
Builds on the r36 pilot ("Cholesky in disguise").

## 0. Summary

- **Novelty:** no paper found that analyses what identification through heteroskedasticity returns when the regimes
  are chosen from the residuals themselves. The leading survey says the possible bias is unexplored. One recent arXiv
  paper could not be opened (section 1).
- **Theory:** the answer is a function of the sorting rule and the reduced-form covariance matrix only.
  - Sorting on one variable gives the Cholesky ordering with that variable first.
  - Sorting on overall turbulence gives principal components.
  - Regimes built only from past data are safe.
- **Simulations confirm this** for two and three variables and for fat-tailed shocks, with 40-400 replications per
  cell.
- **When real volatility changes exist,** the estimate is pulled toward the artifact. The pull is large when the real
  changes are weak or the window is short, and it is tracked by a shuffle placebo (Spearman 0.89 over 48 designs).
- **The shuffle placebo is a valid test:** size 0.03-0.065 where the usual test rejects 92-100 percent of the time.
- **Blips in one variable** push both methods to the recursive ordering with that variable last, also with three
  variables and with fat-tailed data.

## 1. Novelty check (web searches and page reads, 2026-11-14)

| Source | What it says | Overlap with our result |
|---|---|---|
| Lewis, "Identification based on higher moments" (cemmap CWP 03/24), section 3.1 | Rigobon and Sack date regimes from rolling averages of squared reduced-form residuals. Such regimes depend on realised shocks, so the shock covariance may not be diagonal within a regime. This "has not been explored in the literature". | Names the problem, gives no analysis |
| Rigobon and Sack (2003), NBER WP 8350, section 4 and appendix B | Regimes from a thirty-day rolling variance of each residual, high if more than one s.d. above average, four regimes. Consistency under misspecified windows is argued by treating the misspecified regimes as fixed mixtures of the true ones. The window's alignment is not stated. | Their argument does not cover regimes that depend on the realised residuals |
| Ehrmann and Fratzscher (Bank of Canada WP 2015-13) | Regimes from residuals at least one s.d. above the full-sample average for five days; single-country regimes. | Uses residual-based regimes; no discussion of the bias |
| Dungey, Milunovich, Thorp and Yang (2015, J. Banking and Finance) | Crisis dates estimated jointly with a structural GARCH through smooth transitions in time. | Endogenous dating, but no analysis of selection on realised volatility |
| Lutkepohl and Schlaak (DIW DP 1672) | Break date chosen by a likelihood search over [0.15T, 0.85T]; compares volatility models. | No analysis of spurious identification |
| ter Steege and Velasco (Banco de Espana DT 2629, 2026) | Stochastic-volatility identification, no regime sorting. | Not affected, not related |
| Forbes and Rigobon (2002, J. Finance) | Conditioning on high-volatility periods biases correlation coefficients. Listed in search results; not re-read. | Related idea for correlations, not for identification |

Not read: arXiv 2610.41361, "Identification through Heteroskedasticity in One Lemma: Partial Identification, an
Eigenvalue Construction, and a Caution on Rank Tests" (October 2026). arxiv.org rate-limited four attempts on two
days. Its title suggests an algebraic treatment of the identification condition. It must be read before any novelty
claim.

Not found anywhere: the collapse to a Cholesky ordering or to principal components, the bias under real
heteroskedasticity, or a shuffle placebo. Web search only; no Google Scholar or library databases.

## 2. Propositions

Setting: u_t i.i.d. N(0, Sigma), with any true B. The analyst assigns each date to a regime and applies
identification through heteroskedasticity (find B with Sigma_r = B Lambda_r B' for all regimes).

**Proposition A (sorting on one variable or one linear combination).** Let the regime of date t be any function of
the path of s_t = c'u_t that involves s_t itself (a threshold on s_t^2, or on a rolling window containing date t).
Then

    Sigma_r = Sigma + (a_r - 1) Sigma c c' Sigma / (c' Sigma c),     a_r = Var(s_t | regime r) / Var(s_t).

So exactly one shock is "identified", with impact vector Sigma c, the regression of u on s. For c = e_j this is the
first column of the Cholesky factor with variable j first. For k = 2 the whole of B is the Cholesky factor. The other
k - 1 shocks have equal variance ratios and are not identified.

Proof: write u_t = g s_t + v_t with g = Sigma c / (c' Sigma c). Under joint normality v_t is independent of the whole
path of s, so Cov(u_t | regime) = g g' Var(s_t | regime) + Cov(v_t).

**Proposition B (sorting on overall turbulence).** Let the regime of date t be any function of the path of
q_t = u_t' D u_t, with D positive definite. Let Q hold the eigenvectors of D^(1/2) Sigma D^(1/2). Then

    Sigma_r = D^(-1/2) Q M_r Q' D^(-1/2)   with M_r diagonal,

so the method returns B = D^(-1/2) Q. For D = I (sum of squared residuals) these are the principal components of
Sigma. For D = diag(1/sigma_j^2) they are the principal components of the correlation matrix, rescaled.

Proof: z_t = Q' D^(1/2) u_t has independent normal components, and q_t = z_t'z_t does not change when the sign of one
component is flipped. So E[z_it z_jt | path of q] = 0 for i != j.

**Proposition C (regimes built from the past).** If the regime of date t depends only on data before t:
- with i.i.d. data, Sigma_r = Sigma in every regime, so there is no spurious contrast;
- if the structural variances depend on the past (GARCH, Markov states), Sigma_r = B E[Lambda_t | r] B', so the
  identification is valid.

The cure is therefore simple: use lagged windows or outside dates.

## 3. S1: the answer as a function of the rule (s1.py)

No identifying variance changes in the data. Regimes: statistic above its median. Median angles in degrees; n = 3,000
with 100 replications unless stated.

| k | Shocks | Sorted on | Window | Angle to the predicted artifact | Angle to true B |
|---|---|---|---|---|---|
| 2 | Gaussian | variable 1 | current date | 0.2 | 15.9 |
| 2 | Gaussian | variable 1 | centered 21 | 1.3 | 16.1 |
| 2 | Gaussian | variable 1 | centered 21, n = 300 (300 reps) | 4.2 | 15.8 |
| 2 | Gaussian | variable 1 | lagged 21 | 25.8 | 13.4 |
| 2 | t5 | variable 1 | centered 21 | 4.4 | 11.3 |
| 2 | t3 | variable 1 | centered 21 | 8.0 | 7.5 |
| 3 | Gaussian | variable 1 | centered 21 | 3.0 | 4.8 |
| 3 | t5 | variable 1 | centered 21 | 3.7 | 4.7 |
| 3 | t3 | variable 1 | centered 21 | 4.2 | 4.7 |
| 2 | Gaussian | sum of squares | current date | 1.5 | 64.3 |
| 2 | Gaussian | sum of squares | centered 21 | 8.5 | 57.3 |
| 2 | t5 | sum of squares | centered 21 | 13.0 | 52.8 |
| 2 | t3 | sum of squares | centered 21 | 37.3 | 27.5 |

For the one-variable rule the two angles refer to the single pinned shock (against the Cholesky column, and against
the nearest true column). For k = 3 the nearest true column happens to be close to the Cholesky column in this design.

Reading:
- **One-variable sorting:** the Cholesky prediction holds for two and three variables and for t5 shocks. With t3
  shocks the estimate sits between the artifact and the truth, because very fat tails carry real identifying
  information.
- **Overall-turbulence sorting:** the principal-components prediction holds for two variables. For three variables it
  needs well separated eigenvalues or large samples (s6a.py: eigenvalues 6 / 2 / 0.5 give 5.1 deg with current-date
  sorting, 26.6 deg with a 21-day window at n = 3,000 and 11.4 deg at n = 20,000). The artifact is exact in
  population but weakly "identified" in the sample.
- **Lagged windows:** no artifact. With Gaussian data the estimate is noise, as it should be.

## 4. S2: pull toward the artifact when real heteroskedasticity exists (s2.py)

True B = [[1, 0.5], [0.3, 1]]. Shock 2's variance is multiplied by a ratio in a persistent Markov state. The analyst
sorts on a centered rolling variance of one variable. n = 3,000, 40 replications per cell, 48 cells. "Pull" is the
angle to truth divided by (angle to truth + angle to Cholesky). "Mechanical share" is (contrast after shuffling
dates - 1) / (actual contrast - 1).

Selected cells, sorting on variable 2 (the variable that loads mainly on the heteroskedastic shock), state duration
100:

| True variance ratio | Window | Angle to truth | Pull toward Cholesky | Mechanical share | Lagged-window angle to truth |
|---|---|---|---|---|---|
| 1.5 | 5 | 15.7 | 0.91 | 0.94 | 15.0 |
| 1.5 | 21 | 11.6 | 0.70 | 0.87 | 10.5 |
| 2 | 5 | 12.7 | 0.76 | 0.88 | 6.5 |
| 2 | 21 | 6.7 | 0.40 | 0.64 | 3.7 |
| 2 | 61 | 2.6 | 0.15 | 0.44 | 3.2 |
| 4 | 5 | 7.0 | 0.42 | 0.66 | 2.6 |
| 4 | 21 | 2.2 | 0.12 | 0.32 | 2.1 |
| 8 | 21 | 1.2 | 0.07 | 0.18 | 1.7 |

- The pull falls as the real variance change grows and as the window lengthens.
- Sorting on the "wrong" variable (variable 1, which loads less on the heteroskedastic shock) is much worse: with a
  ratio of 4 and a 21-day window the estimate is 28-49 deg from the truth, against 4-7 deg with lagged windows.
- Across all 48 cells, Spearman(pull, mechanical share) = 0.89. The placebo share overstates the pull somewhat, so it
  is a conservative warning light. Pull by mechanical share (median, range):

  | Mechanical share | Cells | Pull toward Cholesky |
  |---|---|---|
  | below 0.3 | 7 | 0.08 (0.07-0.21) |
  | 0.3-0.6 | 9 | 0.15 (0.12-0.25) |
  | 0.6-0.9 | 15 | 0.46 (0.34-0.76) |
  | 0.9 or more | 17 | 0.82 (0.58-0.93) |

## 5. S3: the Rigobon-Sack rule (s3.py)

Thirty-day rolling variance of each residual, high if more than one s.d. above average, four regimes, n = 3,700, true
coefficients +0.40 and -0.60, 60 replications. Median [10th, 90th percentile]. The LR test of equal regime
covariances rejects in every replication of every row except where shown.

| True volatility | Window | Coefficient 1 | Coefficient 2 | Angle to truth | LR test rejects |
|---|---|---|---|---|---|
| none, Gaussian (not identified) | centered | -0.08 [-0.18, +0.03] | -0.08 [-0.21, +0.04] | 26.8 | 1.00 |
| none, Gaussian | lagged | -0.04 [-0.73, +0.58] | -0.13 [-0.76, +0.79] | 23.4 | 0.08 |
| none, t5 shocks | centered | +0.20 [+0.10, +0.32] | -0.39 [-0.50, -0.29] | 10.8 | 1.00 |
| none, t5 shocks | lagged | +0.24 [-0.47, +0.60] | -0.46 [-0.80, +0.45] | 12.0 | 0.57 |
| one common GARCH factor (not identified) | centered | -0.09 [-0.26, +0.14] | -0.07 [-0.33, +0.11] | 27.3 | 1.00 |
| one common GARCH factor | lagged | +0.08 [-0.63, +0.76] | -0.25 [-0.91, +0.60] | 18.2 | 1.00 |
| independent GARCH, weak (0.05, 0.80) | centered | +0.08 [-0.04, +0.13] | -0.26 [-0.33, -0.13] | 17.7 | 1.00 |
| independent GARCH, weak | trailing | +0.03 [-0.06, +0.12] | -0.20 [-0.31, -0.09] | 20.4 | 1.00 |
| independent GARCH, weak | lagged | +0.28 [-0.54, +0.66] | -0.49 [-0.87, +0.49] | 12.0 | 0.50 |
| independent GARCH, strong (0.08, 0.90) | centered | +0.32 [+0.25, +0.38] | -0.52 [-0.58, -0.46] | 4.4 | 1.00 |
| independent GARCH, strong | trailing | +0.32 [+0.26, +0.37] | -0.51 [-0.57, -0.45] | 4.3 | 1.00 |
| independent GARCH, strong | lagged | +0.40 [+0.34, +0.46] | -0.60 [-0.66, -0.54] | 1.7 | 1.00 |

Reading:
- With no identifying information, windows that contain the current day give tight estimates near zero, far from
  the truth. Lagged windows give wide intervals.
- The case that matters most is weak but genuine GARCH: the method's assumption is true, yet windows containing the
  current day give tight estimates of +0.08 and -0.26 for true values of +0.40 and -0.60.
- With strong GARCH the estimates shrink 13-20 percent. Lagged windows are unbiased and no less precise.
- This does not show that the published Rigobon-Sack estimates are wrong. Their paper does not say whether the window
  contains the current day, and the strength of the true volatility changes in their data is unknown.

## 6. S4: the shuffle placebo as a test (s4.py, s6a.py)

Statistic: the variance-ratio contrast under the analyst's own regime rule. p-value: the share of 99 date-shuffles
with a contrast at least as large. Rule: rolling variance of one variable above its median.

| Data | n | Window | Usual LR test rejects at 5% | Shuffle placebo rejects at 5% |
|---|---|---|---|---|
| i.i.d. Gaussian | 300 | centered | 0.92 | 0.05 |
| i.i.d. Gaussian | 3,000 | centered | 1.00 | 0.065 (400 reps) |
| i.i.d. Gaussian | 3,000 | lagged | 0.10 | 0.045 (400 reps) |
| i.i.d. t4 | 300 | centered | 0.99 | 0.04 |
| i.i.d. t4 | 300 | lagged | 0.46 | 0.06 |
| i.i.d. t4 | 3,000 | lagged | 0.55 | 0.03 |
| real regimes, ratio 2 | 300 | centered | 0.99 | 0.12 |
| real regimes, ratio 2 | 3,000 | centered | 1.00 | 0.85 |
| real regimes, ratio 2 | 3,000 | lagged | 1.00 | 0.95 |
| real regimes, ratio 4 | 300 | centered | 0.99 | 0.58 |
| real regimes, ratio 4 | 300 | lagged | 0.83 | 0.59 |

- The placebo keeps its size for every rule, because shuffling dates is exact under the null of no volatility
  structure. The usual test rejects almost always with windows that contain the date.
- Side finding: even with lagged windows the usual LR test rejects 46-55 percent of the time under fat tails with no
  heteroskedasticity. It is a Gaussian test and is not robust to kurtosis.
- Power is good with long samples and low with 300 observations and a variance ratio of 2 (0.12-0.14).

## 7. S5: break date chosen by a likelihood search (s5.py)

i.i.d. data, no break, split chosen over [0.15T, 0.85T], 300 replications.

| Shocks | n | Usual test rejects at the chosen break | At a fixed mid-sample break | Median contrast at the chosen break |
|---|---|---|---|---|
| Gaussian | 200 | 0.53 | 0.14 | 1.87 |
| Gaussian | 500 | 0.54 | 0.08 | 1.47 |
| t5 | 200 | 0.85 | 0.31 | 2.21 |
| t5 | 500 | 0.90 | 0.39 | 1.69 |

A searched break date also manufactures "heteroskedasticity" (a known property of sup-type tests). Here the
resulting B is noise, not a specific ordering.

## 8. S6: blips in one variable (s6b.py)

n = 300, no true variance change, exogenous half-sample regimes. Median angle of the captured shock to the axis of
the blip variable. The nearest true column is 16.7 deg from that axis for k = 2.

| k | Background | Blips in variable 1 | ICA | Heteroskedasticity |
|---|---|---|---|---|
| 2 | Gaussian | none | 27.3 | 23.2 |
| 2 | Gaussian | 2 of 8 s.d. | 3.8 | 4.1 |
| 2 | Gaussian | 4 of 8 s.d. | 2.5 | 3.2 |
| 2 | t5 | none | 16.3 | 19.8 |
| 2 | t5 | 2 of 8 s.d. | 5.7 | 5.6 |
| 2 | t5 | 4 of 8 s.d. | 2.9 | 3.1 |
| 3 | Gaussian | 2 of 8 s.d. | - | 6.3 |
| 3 | t5 | 4 of 8 s.d. | - | 3.0 |

With t5 shocks and no blips, ICA recovers the true column (2.8 deg from it). Two blips move the captured shock to
5.7 deg from the axis and 11.1 deg from the truth. A shock that moves only one variable is the recursive ordering with
that variable last.

## 9. What a paper would claim

1. Identification through heteroskedasticity with residual-based regimes returns a function of the regime rule:
   Cholesky, principal components, or a mixture. Propositions A-C.
2. The usual heteroskedasticity tests cannot detect this; a shuffle placebo can, and its mechanical share tracks
   the size of the bias.
3. Lagged (predetermined) windows remove the problem at no cost in precision in our designs.
4. Blips in one variable are a second route to a recursive ordering, for both methods.

Limits:
- Propositions A and B are proved for Gaussian residuals; fat-tailed cases are simulated only.
- Rules with several thresholds (the four-regime rule) have no closed-form artifact yet.
- No published result has been re-examined with its own data.

## 10. Next steps

1. Read arXiv 2610.41361; Google Scholar search for "endogenous regimes" and "volatility threshold" with
   identification through heteroskedasticity.
2. Find a published residual-regime study with public data and run the placebo and lagged-window versions.
3. Characterise the artifact of multi-threshold rules, and the bias formula under real heteroskedasticity.
4. Extend Proposition A to non-Gaussian independent shocks.
