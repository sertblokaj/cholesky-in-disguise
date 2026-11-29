# 2026-11-14 (r40) - The rotation theorem: an exact formula for what data-chosen regimes estimate

Scripts: scratchpad r40/ (exact.py, g1.py to g5.py, g3b.py; outputs g1.txt to g5.txt, g3b.txt), packed as
r40_code.zip. Builds on r36-r38. Aim: replace the simulated "dial" of r38 with exact results, and settle what
happens when true heteroskedasticity and a data-chosen regime rule are both present.

## 0. Summary

- **One exact formula now covers everything (Theorem F).** With two regimes and ANY regime rule, the method returns
  B0 Q, where Q is the matrix of eigenvectors of Delta = E[(w_t - p) e_t e_t']. Here e_t are the true shocks, w_t is
  the turbulent-regime indicator and p is its share. Q is always a pure rotation of the true shocks. For two shocks
  the rotation angle is theta, with tan(2 theta) = 2 Delta_12 / (Delta_11 - Delta_22).
- **The r38 dial is reproduced without simulation.** One-dimensional quadrature gives the r38 table to two
  decimals. The r38 "cross share" and its rank correlation of 0.88 are replaced by an identity.
- **The fat-tail rescue has an exact rate (Theorem E, derivation plus numerical confirmation).** With tail index
  alpha, theta ~ K0 / x^2, which is proportional to p^(2/alpha) for turbulent share p. The constant K0 is explicit,
  and exact values converge to it (ratio 1.000 for alpha = 3).
- **New condition: the rescue needs unequal loadings.** If the two shocks load equally on the sorting variable, the
  estimate is exactly Cholesky at every tail index and every threshold. Near-equal loadings escape very slowly.
- **Windows: scaling law.** At the same turbulent share, a K-date window shrinks the rotation by about
  K^(-2/alpha). This is confirmed within about 10 percent at shares of 0.1 percent or less (alpha 3 and 4). At
  practical thresholds windows help less than the law says.
- **True heteroskedasticity does not always help. It can make the estimate worse than Cholesky.**
  - If the volatile shock is the one that dominates the sorting variable, the bias falls steadily.
  - If the volatile shock is the other one, the bias first RISES with the strength of the true heteroskedasticity.
    It rises from 26.6 deg (no heteroskedasticity) to 41.8 deg at a variance ratio of 4 (21-date window), and 45 deg
    is the worst possible. It is still 22 deg at a ratio of 32.
  - With a current-date rule, no amount of true heteroskedasticity removes the bias (11-33 deg left at a ratio of
    256).
- **Lagged windows remove the bias in every case but cost precision.** At n = 300 a lagged window is less accurate
  than a centered one when the volatile shock dominates the sorting variable (13.7 against 8.2 deg at ratio 4).

## 1. Theorem F (rotation theorem)

**Setting.** u_t = B0 e_t. The true shocks have E(e_t e_t') = I. The regime indicator w_t in {0, 1} is any
stationary rule (it may depend on current, past and future residuals), with share p = E(w_t). Define

    Delta = E[(w_t - p) e_t e_t'] = p (1 - p) (C_1 - C_0),   C_r = E(e_t e_t' | w_t = r).

**Theorem F.** If the eigenvalues mu_1, ..., mu_k of Delta are distinct, the two-regime estimator (Rigobon;
Gaussian quasi-ML) converges to B0 Q S, where Q is the orthogonal matrix of eigenvectors of Delta and S is a
positive diagonal scaling. The estimated variance ratios are lambda_j = (1 + (1 - p) m_j) / (1 - p m_j), with
m_j = mu_j / (p (1 - p)). Shocks whose eigenvalues coincide are identified only as a group.

**Proof.**
1. Regime covariances are Sigma_r = B0 C_r B0'. The estimator returns B0 G, where C_0 = G G' and C_1 = G Lambda G'.
   The columns h of G^-T therefore solve C_1 h = lambda C_0 h.
2. Because p C_1 + (1 - p) C_0 = I, we have C_0 = I - p D and C_1 = I + (1 - p) D with D = C_1 - C_0.
3. Substituting, D h ((1 - p) + lambda p) = (lambda - 1) h. So h is an eigenvector of the symmetric matrix D.
4. Eigenvectors of a symmetric matrix are orthogonal, so G^-T = Q S^-1 and G = Q S. QED.

**Corollaries.**
- (a) **Validity.** The estimate is the truth iff Delta is diagonal with distinct diagonal entries. This sharpens
  Proposition D of r38.
- (b) **Two shocks.** Q is a rotation by theta, with tan(2 theta) = 2 Delta_12 / (Delta_11 - Delta_22). The bias
  depends on two things: the cross term, and the difference of the two own-variance contrasts. A small cross term
  still gives a large rotation when the two contrasts are nearly equal.
- (c) **Gaussian data, rule based on one variable u_1 = a'e.** Delta is proportional to a a' (rank one). The top
  eigenvector is a, and B0 a is variable 1's reduced-form innovation. This is Proposition A of r37 (Cholesky with
  variable 1 first). For k > 2 the remaining eigenvalues are all zero, so only that one "shock" is identified.
- (d) **Link to the literature.** Milunovich (2026, Proposition 1) gives the same eigenproblem for weights that
  depend only on admissible conditioning information, where Delta is diagonal. Theorem F is the same construction
  with a weight that depends on the current shocks.

**Numerical check (g2.py, n = 2,000,000 per design).** Estimate from the data against B0 Q, with Q computed from
the true shocks:

| Design | Estimate vs B0 Q | Estimate vs truth |
|---|---|---|
| i.i.d. t3, current date, top 15% | 0.80 deg | 16.0 deg |
| i.i.d. t4, 21-date window, median split | 0.16 | 13.0 |
| Gaussian, Markov volatility in shock 2 (ratio 2 / 4 / 8), 5-date window | 0.08 / 0.13 / 0.38 | 28.9 / 40.6 / 58.9 |
| GARCH(0.10, 0.85) with t5, 31-date variance above mean + 1 sd | 0.03 | 1.1 |
| Three shocks, t4, current date, top 10% of abs(u_1) | 0.07 | 20.8 |
| Three shocks, t4, 5-date window of u'u, top 20% | 0.91 | 46.3 |

The gaps of 0.8-0.9 deg occur with t3 shocks (infinite fourth moment) and with a small eigenvalue gap. They are
sampling noise.

## 2. Theorem E (rate of the fat-tail rescue), current-date rule

**Setting.** Two independent symmetric shocks with unit variance and regularly varying densities with tail index
alpha > 2. Sorting variable u_1 = a1 e1 + a2 e2 with abs(a1) not equal to abs(a2). Turbulent regime: abs(u_1) > x.
Let w_i = abs(a_i)^alpha / (abs(a1)^alpha + abs(a2)^alpha) be the probability that shock i caused the exceedance.

**Result.** As x grows,

    theta(x) ~ K0 / x^2,   K0 = (alpha - 2) [ (a2/a1) w1 + (a1/a2) w2 ] / [ w1 / a1^2 - w2 / a2^2 ]   (radians).

Since p = P(abs(u_1) > x) is proportional to x^(-alpha), theta is proportional to p^(2/alpha).

**Derivation (sketch; the uniformity of the approximations is not written out).**
1. Single big jump: an exceedance is caused by one shock, shock i with probability w_i.
2. Own variances: E(e_i^2 ; turbulent) ~ p w_i (x/a_i)^2 alpha / (alpha - 2).
3. Cross moment: when e1 is the big shock, the event shifts with e2. A first-order expansion in e2 gives
   E(e1 e2 ; e1 big) ~ (a2/a1) E(e2^2) y f(y) at y = x/a1, and y f(y) ~ alpha P(e1 > y). Adding both cases,
   E(e1 e2 ; turbulent) ~ p alpha [(a2/a1) w1 + (a1/a2) w2]. This does not grow with x.
4. theta ~ Delta_12 / (Delta_11 - Delta_22) gives the result.

**Exact values (g1.py; quadrature, no simulation; a = (1, 0.5), Cholesky = 26.57 deg).** Rotation theta in degrees:

| Tail index | p = 0.5 | 0.15 | 0.05 | 0.01 | 0.001 | 0.0001 | theta x^2 / K0 at p = 1e-6 | Local slope at 1e-8 (law 2/alpha) |
|---|---|---|---|---|---|---|---|---|
| Gaussian | 26.57 | 26.57 | 26.57 | 26.57 | 26.57 | 26.57 | - | 0 |
| 10 | 25.98 | 23.79 | 21.26 | 17.18 | 11.56 | 7.18 | 1.029 | 0.21 (0.20) |
| 6 | 25.63 | 22.10 | 18.09 | 12.17 | 5.84 | 2.55 | 1.031 | 0.34 (0.33) |
| 4 | 25.24 | 20.24 | 14.84 | 8.00 | 2.67 | 0.81 | 1.015 | 0.50 (0.50) |
| 3 | 24.89 | 18.63 | 12.28 | 5.44 | 1.35 | 0.30 | 1.000 | 0.67 (0.67) |
| 2.5 | 24.63 | 17.49 | 10.64 | 4.10 | 0.82 | 0.15 | 0.940 | 0.79 (0.80) |

- Converted to the r38 pull measure, these values equal the simulated r38 table to within 0.01 (for example t3:
  0.91, 0.61, 0.37, 0.15 against 0.91, 0.61, 0.36, 0.15).
- The limit is reached slowly. At a 5 percent turbulent share with t4 shocks the rotation is still 14.8 deg, more
  than half of the Cholesky rotation.
- A median split is close to Cholesky at every tail index (24.6 deg or more).

**Equal loadings: no rescue.** Exact pull theta / theta_Cholesky by the loading ratio a2/a1:

| Tail index, share | a2/a1 = 0.10 | 0.25 | 0.50 | 0.75 | 0.90 | 0.99 | 1.00 |
|---|---|---|---|---|---|---|---|
| 4, 0.15 | 0.58 | 0.64 | 0.76 | 0.89 | 0.96 | 1.00 | 1.00 |
| 4, 0.01 | 0.17 | 0.20 | 0.30 | 0.52 | 0.79 | 0.98 | 1.00 |
| 3, 0.05 | 0.27 | 0.33 | 0.46 | 0.69 | 0.88 | 0.99 | 1.00 |
| 3, 0.01 | 0.10 | 0.13 | 0.20 | 0.38 | 0.67 | 0.97 | 1.00 |
| 3, 0.0001 | 0.00 | 0.01 | 0.01 | 0.02 | 0.06 | 0.48 | 1.00 |

With equal loadings Delta_11 = Delta_22 by symmetry, so theta is 45 deg, which is the Cholesky rotation in that
case. Fat tails separate the shocks only through the difference in their contributions to the sorting variable.

## 3. Windows: scaling law (g3.py, g3b.py)

**Rule.** Turbulent if the K-date mean of u_1^2 (window containing the date) exceeds a threshold; i.i.d. t shocks.

**Method.** Semi-exact. Conditional on the other K-1 dates the rule is a current-date rule with a random threshold,
so M_K = E_J[M_1(sqrt(K y - J))]. M_1 comes from the quadrature of section 2. The sum J over the other dates is
simulated (1,000,000 draws). The integrand is bounded, so heavy tails do not inflate the simulation error.

**Heuristic law.** The exceedance is caused by one big date, which is date t with probability 1/K. At a fixed
share p the threshold on that date is higher by K^(1/alpha). So theta_K(p) is about theta_1(p) K^(-2/alpha).

Rotation theta in degrees:

| Tail index | K | p = 0.5 | 0.15 | 0.05 | 0.01 | 0.001 | Ratio to K = 1 at 0.001 | Law K^(-2/alpha) |
|---|---|---|---|---|---|---|---|---|
| 4 | 1 | 25.2 | 20.2 | 14.8 | 8.0 | 2.67 | 1 | 1 |
| 4 | 5 | 20.3 | 13.9 | 9.0 | 4.2 | 1.21 | 0.45 | 0.45 |
| 4 | 21 | 15.5 | 9.7 | 5.8 | 2.3 | 0.60 | 0.23 | 0.22 |
| 4 | 61 | 12.6 | 7.6 | 4.3 | 1.6 | 0.38 | 0.14 | 0.13 |
| 3 | 1 | 24.9 | 18.6 | 12.3 | 5.4 | 1.35 | 1 | 1 |
| 3 | 5 | 18.6 | 10.8 | 6.0 | 2.2 | 0.48 | 0.36 | 0.34 |
| 3 | 21 | 12.4 | 6.1 | 2.9 | 0.94 | 0.19 | 0.14 | 0.13 |
| 3 | 61 | 8.7 | 3.9 | 1.7 | 0.51 | 0.095 | 0.07 | 0.065 |

- The law holds within about 10 percent at a share of 0.1 percent for alpha = 3 and 4. For alpha = 6 it is not
  reached yet (21-date window: 0.45 against 0.36).
- At practical thresholds windows help less than the law says. A 21-date window with a median split and t4 shocks
  still leaves 15.5 deg (ratio 0.61 against a law of 0.22).
- Converted to the r38 pull measure, these equal the r38 window table (t4, 21 dates: 0.49, 0.28, 0.16, 0.07).
- Two seeds agree to three digits for p >= 0.01 and within 2 percent at 0.001. At 0.0001 they differ by about
  10 percent, so that column is not reported.

## 4. True heteroskedasticity plus a data-chosen regime (g4.py, g5.py)

**Design.** Gaussian shocks. An exogenous state (probability 1/2) multiplies the variance of ONE shock by `ratio`.
Unconditional variances are 1. The analyst sorts on variable 1, u_1 = e1 + 0.5 e2, so shock 1 dominates the
sorting variable. The angle reported is the rotation away from the truth in shock space: 0 = truth, 45 = worst
possible, 26.57 = Cholesky.

**Exact decomposition (current-date rule abs(u_1) > x).** With D_s the shock covariance in state s,
sigma_s^2 = a'D_s a, c_s = x / sigma_s and P_s = P(turbulent | s):

    Delta = sum_s pi_s (P_s - p) D_s   +   sum_s pi_s 2 c_s phi(c_s) D_s a a' D_s / sigma_s^2
            [signal: diagonal]             [mechanical: never diagonal]

    tan(2 theta) = 2 mech_12 / (mech_11 - mech_22 + signal_11 - signal_22).

The signal enters only the denominator. It shrinks the bias when it has the sign of the mechanical difference and
enlarges the bias when it has the opposite sign.

**Part A: current-date rule, exact.** Rotation from the truth in degrees:

| Volatile shock | Share | ratio 1 | 4 | 16 | 256 |
|---|---|---|---|---|---|
| Shock 2 (minor in the sorting variable) | 0.50 | 26.57 | 26.98 | 27.58 | 27.94 |
| Shock 2 (minor) | 0.15 | 26.57 | 28.43 | 31.03 | 32.51 |
| Shock 1 (dominant) | 0.50 | 26.57 | 24.76 | 20.85 | 15.90 |
| Shock 1 (dominant) | 0.15 | 26.57 | 19.63 | 12.81 | 10.91 |

- With a current-date rule the bias never vanishes, even at a variance ratio of 256.
- If the volatile shock is the minor one, true heteroskedasticity moves the estimate slightly away from the truth.
- Simulation check (n = 2,000,000): the estimate is within 0.01-0.07 deg of the exact B0 Q. The estimated variance
  ratios also match (1.16 and 13.16 exact against 1.16 and 13.15 simulated at ratio 4).
- The diagnostics look excellent throughout: estimated variance ratios of 1.0-2.7 for one shock and 7-36 for the
  other.

**Part B: window rules, persistent state (expected duration 20), median split.** Population values (n = 2,000,000
per cell, from the true shocks; section 1 shows that this equals the estimate). Rotation from the truth:

| Volatile shock | Window | ratio 1 | 1.5 | 2 | 3 | 4 | 6 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|---|---|---|---|
| Shock 2 (minor) | centered 5 | 26.6 | 27.0 | 27.5 | 29.1 | 30.5 | 32.7 | 34.5 | 37.5 | 39.4 |
| Shock 2 (minor) | centered 21 | 26.4 | 28.1 | 30.8 | 36.0 | 41.8 | 39.7 | 34.5 | 26.4 | 22.3 |
| Shock 2 (minor) | centered 61 | 26.6 | 28.6 | 32.2 | 42.0 | 40.7 | 30.8 | 26.4 | 18.4 | 15.9 |
| Shock 2 (minor) | lagged 21 | n.i. | 2.9 | 0.3 | 0.3 | 0.3 | 0.4 | 0.7 | 0.4 | 0.0 |
| Shock 1 (dominant) | centered 5 | 26.7 | 25.2 | 22.7 | 17.8 | 14.4 | 10.4 | 8.3 | 5.0 | 3.6 |
| Shock 1 (dominant) | centered 21 | 26.2 | 22.0 | 16.1 | 8.9 | 6.0 | 4.1 | 3.5 | 2.7 | 2.4 |
| Shock 1 (dominant) | centered 61 | 26.7 | 21.2 | 13.7 | 7.5 | 5.7 | 4.2 | 3.5 | 2.7 | 2.6 |
| Shock 1 (dominant) | lagged 21 | n.i. | 2.7 | 0.2 | 0.8 | 0.2 | 0.0 | 0.0 | 0.1 | 0.0 |

("n.i." = not identified: with ratio 1 and a lagged window there is no contrast.)

- **Non-monotone bias.** When the volatile shock is the minor one, the mechanical contrast (mostly shock 1) and the
  true contrast (shock 2) compete. Near a ratio of 3-4 they are equal in size and the estimate is close to the
  worst possible mixture (42 deg). Stronger heteroskedasticity then helps, but 16-22 deg remain at a ratio of 32.
- **Same data, other sorting variable.** When the volatile shock dominates the sorting variable, a ratio of 4 already
  brings the bias down to 6 deg.
- **Lagged windows** give zero population bias in both cases once any true heteroskedasticity exists.
- This revises r37, which read the bias as proportional to the mechanical share of the contrast. That reading
  holds only when the signal and the mechanical term have the same sign. The r37 runs already contained the hump
  (sorted on variable 1, ratio 4, duration 20: 40.0 and 48.8 deg from the truth with 5- and 21-date windows,
  against 26.6 deg with no heteroskedasticity), but the pull measure hid it.

**Part C: finite samples (g5.py, 300 samples per cell, 21-date window, median split).** Median rotation from the
truth, 90th percentile in brackets:

| n | Volatile shock | Window | ratio 1 | 2 | 4 | 8 | 32 |
|---|---|---|---|---|---|---|---|
| 3,000 | Shock 2 (minor) | centered | 27.2 [33.0] | 31.8 [39.2] | 39.8 [44.5] | 35.8 [44.2] | 23.4 [32.7] |
| 3,000 | Shock 2 (minor) | lagged | 22.4 [39.7] | 19.6 [39.8] | 10.3 [30.7] | 7.5 [20.9] | 4.3 [13.3] |
| 3,000 | Shock 1 (dominant) | centered | 27.2 [31.9] | 16.3 [20.7] | 6.7 [9.9] | 4.0 [6.0] | 2.7 [4.5] |
| 3,000 | Shock 1 (dominant) | lagged | 20.9 [40.7] | 9.5 [25.1] | 3.7 [8.8] | 2.9 [6.7] | 2.4 [5.6] |
| 300 | Shock 2 (minor) | centered | 30.1 [42.0] | 29.9 [43.4] | 31.1 [44.7] | 28.5 [44.0] | 23.5 [42.1] |
| 300 | Shock 2 (minor) | lagged | 23.6 [41.7] | 24.0 [42.3] | 16.9 [40.1] | 16.2 [38.9] | 14.8 [37.5] |
| 300 | Shock 1 (dominant) | centered | 26.0 [42.4] | 18.1 [35.2] | 8.2 [18.9] | 5.8 [13.6] | 4.7 [11.3] |
| 300 | Shock 1 (dominant) | lagged | 24.6 [41.1] | 20.6 [41.9] | 13.7 [32.9] | 10.5 [35.0] | 7.5 [23.5] |

- At n = 3,000 the hump is clear (27 -> 40 -> 23 deg).
- At n = 300 it is buried in noise, but the centered estimate never improves while the volatile shock is the minor
  one (28-31 deg up to a ratio of 8).
- **Lagged windows are not free.** They are unbiased but noisy. When the volatile shock dominates the sorting
  variable, the centered window is more accurate in small samples (8.2 against 13.7 deg at n = 300, ratio 4),
  because a window that contains the date detects the state better. When the volatile shock is the minor one, the
  lagged window is better at every sample size.

## 5. What this changes

- **Theory chapter.** Theorem F is the single statement. Propositions A and D and the dial are corollaries, and
  Theorem E adds the rate. It also ties the result to the earlier clean-versus-mixed theme (r31-r35): the cross term
  Delta_12 is the mixed-date content of the selected regime.
- **Corrections to earlier rounds.**
  - r38: the cross share alone does not determine the bias. The exact statement is the tan(2 theta) formula.
    Proposition E needs unequal loadings.
  - r37: "bias proportional to the mechanical share" is wrong when the volatile shock is not the one that drives
    the sorting variable.
  - r37-r38: "lagged windows are always safe" should read "always unbiased, less precise".
- **Practical reading.** Sorting on realised volatility works best when the sorting variable is driven mainly by
  the volatile shock, and worst when it is driven mainly by the other shock. The analyst cannot know which case
  holds. So agreement between a centered and a lagged window, and across sorting variables, is the check to run.

## 6. Limits

- Theorem F covers two regimes. Rules with four regimes (Rigobon-Sack) are not covered.
- Theorem E is a derivation with numerical confirmation, not a full proof. The window law is a heuristic.
- The angle formulas and all tables are for two shocks. Theorem F itself holds for any k, with two k = 3 checks.
- Part B uses one state process (duration 20, probability 1/2) and Gaussian shocks.
- No real data in this round, and no published study re-examined.

## 7. Next steps

1. Extend Theorem F to more than two regimes (joint diagonalisation; Gaussian quasi-ML first-order conditions).
2. Full proof of Theorem E under regular variation, and the same derivation for windows.
3. One real-data audit: centered against lagged windows and both sorting variables, on a public daily data set.
4. Read Cigna (2026) in full and position Theorem F against it.
