# 2026-11-14 (r41) - More than two regimes: what the four-regime Rigobon-Sack rule estimates

Scripts: scratchpad r41/ (multi.py, h1.py, h2.py; outputs h1.txt, h2.txt), packed as r41_code.zip. Builds on r40.
Aim: remove the first limit of r40 (Theorem F covered two regimes only).

## 0. Summary

- **Theorem G extends the result to any number of regimes.** With R regimes, Gaussian quasi-ML returns
  B0 W^-1, where W is the joint diagonaliser (Pham's criterion) of the regime covariance matrices of the TRUE
  shocks. The answer is the truth when all those matrices are diagonal. With more than two regimes the distortion
  is no longer a pure rotation.
- **Rules based on one variable still give Cholesky, for any number of regimes.** Checked for 2, 3, 4 and 6
  regimes: 0.01-0.23 deg from the Cholesky ordering.
- **New: the four-regime Rigobon-Sack rule has a different artifact.** It sorts on both variables, so it cannot
  favour one ordering. With no true heteroskedasticity it returns the SYMMETRIC orthogonalisation of the
  residuals. Both simultaneous coefficients come out equal (in standard-deviation units) and close to half the
  residual correlation, whatever the truth is.
  - Example: truth +0.40 / -0.60, residual correlation -0.16. Estimate -0.08 / -0.08. Prediction -0.080.
  - A truly recursive system (coefficients 0.63 and 0) is returned as a symmetric one (0.35 and 0.35).
- **With true heteroskedasticity the four-regime rule has no hump, but the bias does not go away.** The estimate
  improves steadily. Yet with centered windows and a variance ratio of 16 in both shocks it is still +0.28 / -0.47
  against a truth of +0.40 / -0.60. The coefficients are pulled toward the small common value of the artifact.
  Lagged windows give the truth at every variance ratio of 1.5 or more.
- **Fat tails help here too.** With i.i.d. shocks and no volatility structure the estimate is 26 deg from the truth
  for Gaussian shocks, 11 deg for t5 and 1.4 deg for t3.
- **A general first-order bias formula** holds for any number of shocks and regimes. Bias = mechanical cross
  moment divided by identification strength. It matches the exact value closely (9.02 against 8.90 deg).
- **Reading for Rigobon and Sack (2003).** The pure artifact gives two coefficients of the SAME sign. A finding of
  opposite signs cannot be produced by the artifact alone. The expected distortion is attenuation: the
  true coefficients would be larger in size than the estimated ones.

## 1. Theorem G (any number of regimes)

**Setting.** u_t = B0 e_t with E(e_t e_t') = I. A regime rule assigns each date to one of R regimes, with shares
p_r. C_r = E(e_t e_t' | regime r), so sum_r p_r C_r = I. The estimator is Gaussian quasi-ML with one diagonal
variance matrix per regime (for R = 2 this is Rigobon's estimator).

**Theorem G.**
1. The estimator converges to B0 W^-1, where W minimises

       J(W) = sum_r p_r (1/2) sum_i log( w_i' C_r w_i ) - log |det W|      (w_i' = row i of W).

2. First-order conditions: for all i not equal to j, sum_r p_r M_r[i,j] / M_r[i,i] = 0, with M_r = W C_r W'.
3. If the C_r can be diagonalised jointly, C_r = G L_r G' with L_r diagonal and distinct variance paths, then
   W = G^-1 up to order, sign and scale. In particular the estimate is the truth if every C_r is diagonal.
4. For R = 2 two matrices can always be diagonalised jointly, and since p C_1 + (1-p) C_0 = I the diagonaliser is
   orthogonal. This is Theorem F of r40.

**Proof.**
- (1) The regime covariances of the residuals are B0 C_r B0'. Write the candidate structural matrix as A = W B0^-1.
  The concentrated Gaussian quasi-likelihood per observation is then J(W) plus a constant.
- (2) Differentiate J with respect to W and multiply by W' from the right.
- (3) Hadamard's inequality: log det diag(M) >= log det M for a positive definite M, with equality iff M is
  diagonal. So J(W) >= (1/2) sum_r p_r log det C_r, with equality iff every W C_r W' is diagonal. Uniqueness up to
  order, sign and scale follows from distinct variance paths (Milunovich 2026, Lemma 1).
- (4) See r40.

**Corollaries.**
- (a) **One-variable rules, Gaussian data, any R.** C_r = I + (alpha_r - 1) a a' / (a'a). All C_r share the
  eigenvectors a and a-perp, so they are jointly diagonalisable, and the estimate is Cholesky with that variable
  first. The number of regimes does not matter.
- (b) **Symmetric rules.** Suppose the rule treats the two standardised residuals symmetrically (as the
  Rigobon-Sack rule does) and the data are Gaussian with no heteroskedasticity. Then J is unchanged when the two
  variables are swapped. If the minimiser is unique, it must be unchanged too, so the two standardised
  coefficients are equal. When the regime contrasts are small (long windows), the first-order conditions reduce to
  zero pooled correlation, and the solution is the symmetric square root B = D^(1/2) R^(1/2) (D = residual
  variances, R = residual correlation matrix). Its standardised coefficient is tan(0.5 asin(rho)), about rho / 2.
- (c) **First-order bias, any k and R.** Write C_r = D_r + E_r (diagonal part plus off-diagonal part). For small
  E_r, W = I + Omega with, for each pair (i, j),

      kappa_ij Omega_ij + Omega_ji = -m_ij,   Omega_ij + kappa_ji Omega_ji = -m_ji,
      kappa_ij = sum_r p_r d_rj / d_ri,       m_ij = sum_r p_r E_r[i,j] / d_ri.

  The determinant kappa_ij kappa_ji - 1 is zero iff shocks i and j share a variance path (no identification) and
  grows with the true contrast. So the bias is the mechanical cross moment divided by identification strength.
  The matrix of this system is the pairwise block of the Hessian used for the leverage results in r31-r33.

## 2. H1: the artifact with more than two regimes (Gaussian i.i.d. data, n = 4,000,000)

**Part A. One-variable rules.** Regimes from quantiles of the rolling variance of variable 1.

| Window | R = 2 | R = 3 | R = 4 | R = 6 |
|---|---|---|---|---|
| Current date: angle to Cholesky | 0.01 | 0.04 | 0.01 | 0.03 |
| 21 dates: angle to Cholesky | 0.17 | 0.23 | 0.02 | 0.03 |

The angle to the truth is 26.5-26.8 deg in every cell.

**Part B. Four-regime rule on both variables.** Standardised coefficients (each in standard-deviation units);
prediction tan(0.5 asin(rho)).

| Truth (standardised coefficients) | Residual correlation | Prediction | Rule | Estimated coefficients | Angle to symmetric root | Angle to truth |
|---|---|---|---|---|---|---|
| +0.43 / -0.55 (RS-like) | -0.159 | -0.080 | current date, median | -0.034 / -0.034 | 2.9 | 28.9 |
| +0.43 / -0.55 | -0.159 | -0.080 | 30 dates, mean + 1 sd | -0.080 / -0.079 | 0.07 | 26.1 |
| +0.32 / +0.47 | +0.685 | +0.397 | current date, median | +0.211 / +0.211 | 10.3 | 13.8 |
| +0.32 / +0.47 | +0.685 | +0.397 | 30 dates, mean + 1 sd | +0.394 / +0.393 | 0.17 | 3.7 |
| +0.63 / 0.00 (recursive) | +0.625 | +0.351 | current date, median | +0.178 / +0.178 | 11.4 | 25.8 |
| +0.63 / 0.00 (recursive) | +0.625 | +0.351 | 30 dates, mean + 1 sd | +0.348 / +0.347 | 0.16 | 15.2 |

- The two coefficients are equal in every cell, as corollary (b) says.
- With the 30-date window of the actual Rigobon-Sack rule, the estimate is the symmetric square root to within
  0.2 deg. With a current-date rule the common coefficient is smaller in size.
- The estimate depends only on the residual covariance matrix. It carries no information about the structure.
- This explains the r36-r37 finding of -0.08 / -0.08 for a truth of +0.40 / -0.60.

## 3. H2: the four-regime Rigobon-Sack rule beyond the Gaussian i.i.d. case

Rule: 30-date rolling variance of each residual above its mean + 1 sd. Truth +0.40 / -0.60. Population values
(n = 2,000,000 per cell).

**Part C. i.i.d. shocks, no volatility structure (centered window).**

| Tail index | Coefficients | Angle to truth | Angle to symmetric root |
|---|---|---|---|
| Gaussian | -0.08 / -0.08 | 26.3 | 0.3 |
| 10 | +0.04 / -0.22 | 19.4 | 7.3 |
| 5 | +0.20 / -0.39 | 10.7 | 16.2 |
| 4 | +0.28 / -0.47 | 6.4 | 20.3 |
| 3 | +0.37 / -0.57 | 1.4 | 24.8 |

**Part D. Gaussian shocks with persistent volatility states (expected duration 40).** Angle to the truth in deg,
coefficients in brackets:

| Volatile shocks | Window | ratio 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|---|
| Shock 1 only | centered | 26.1 (-0.07/-0.08) | 19.1 (+0.05/-0.23) | 11.1 (+0.19/-0.39) | 7.2 (+0.26/-0.47) | 5.6 (+0.29/-0.50) |
| Shock 1 only | lagged | n.i. | 0.2 (+0.40/-0.60) | 0.0 (+0.40/-0.60) | 0.3 (+0.39/-0.60) | 0.1 (+0.40/-0.60) |
| Shock 2 only | centered | 25.9 (-0.07/-0.09) | 16.7 (+0.09/-0.26) | 5.4 (+0.30/-0.48) | 2.6 (+0.35/-0.54) | 1.4 (+0.38/-0.57) |
| Shock 2 only | lagged | n.i. | 0.8 (+0.42/-0.62) | 0.3 (+0.39/-0.59) | 0.1 (+0.40/-0.60) | 0.1 (+0.40/-0.60) |
| Both, independent states | centered | 26.3 (-0.08/-0.08) | 14.5 (+0.13/-0.31) | 9.1 (+0.23/-0.42) | 6.9 (+0.27/-0.46) | 6.1 (+0.28/-0.47) |
| Both, independent states | lagged | n.i. | 1.2 (+0.38/-0.58) | 0.1 (+0.40/-0.60) | 0.1 (+0.40/-0.60) | 0.3 (+0.41/-0.61) |

("n.i." = not identified: no contrast.)

- No hump. Because the rule sorts on both variables, the true signal and the mechanical term do not compete as
  they did for the one-variable rule in r40.
- The bias levels off instead of vanishing. With both shocks volatile it stays near 6 deg, and the coefficients
  are 25-30 percent too small in size, even at a variance ratio of 16.
- Lagged windows recover the truth for every ratio of 2 or more.
- Finite-sample counterpart (r37, n = 3,700, independent GARCH): +0.32 / -0.52 with centered windows and
  +0.40 / -0.60 with lagged windows. The same pattern.

**Part E. First-order formula against the exact minimiser (both shocks volatile, centered window).**

| Design | Exact angle to truth | First-order | Strength kappa_12 kappa_21 - 1 |
|---|---|---|---|
| ratio 4 | 8.90 | 9.02 | 0.143 |
| ratio 8 | 7.13 | 7.20 | 0.211 |
| ratio 16 | 6.15 | 6.19 | 0.254 |
| ratio 8, t5 innovations | 4.65 | 4.67 | 0.262 |

## 4. What this changes

- The headline "Cholesky in disguise" is the one-variable case. The general statement is: **a data-chosen regime
  rule returns the orthogonalisation that the rule itself implies.** One-variable rules imply a recursive
  ordering. Symmetric two-variable rules imply the symmetric square root. Rules based on u'Du imply principal
  components (r36).
- For the Rigobon-Sack rule the artifact is not an ordering. It is "each variable owns one shock, and the
  coefficients equal half the residual correlation". Estimates are pulled toward that point.
- Sign pattern as a diagnostic: the artifact gives equal standardised coefficients with the sign of the residual
  correlation. Estimates with opposite signs, or far from rho / 2, contain real information.

## 5. Limits

- Corollary (b) assumes a unique minimiser and Gaussian data. The symmetric-root value is exact only in the
  small-contrast limit; it is confirmed numerically (0.07-0.3 deg with 30-date windows).
- Two variables in all simulations. Theorem G and corollary (c) hold for any k.
- Part D uses one state process (duration 40). No real data in this round.
- Rigobon and Sack's own estimates were not re-examined; the reading in section 0 is a prediction.
