# 2026-11-14 (r39) - Novelty check: Milunovich (arXiv 2610.41361) and Brunnermeier et al. (misspecified regimes)

No code this round. The user read arXiv 2610.41361 and pasted its full text. A web search and one fetch covered the
Brunnermeier-Palia-Sastry-Sims note on misspecified regimes, which could not be read earlier.

## 0. Verdict

Neither paper overlaps with the Cholesky-in-disguise result (r36-r38). Both treat regimes as given and assume the
structural shocks are uncorrelated inside each regime. Our result concerns the case where that assumption fails
because the regimes are built from the residuals. Both papers are useful citations: they state the assumption that
we show is broken.

## 1. Milunovich (2026), "Identification through Heteroskedasticity in One Lemma"

What it is: a teaching note with no claim of novelty for the lemma. It unifies the known identification results
(regimes, GARCH, stochastic volatility, covariate-driven variances). A shock is identified iff no other shock shares
its variance path. The rows of A solve a generalised eigenproblem M_w a_k = mu_k Omega a_k with M_w = E[w_i u_i u_i'],
which nests Rigobon. Rank tests count linearly independent centred variance paths, not identified shocks.

Our four questions:

1. **How are regimes chosen?** They are "known" and "observed". The paper calls the statistical step for regimes
   "immediate, because Omega_s is a regime covariance matrix". Residual-based regimes are not considered.
2. **Collapse to a Cholesky ordering?** Not discussed.
3. **The caution on rank tests.** It is a different point. Rank tests on Cov(vech(uu'), psi(z)) give rank 1 with two
   regimes even when two shocks are identified (too low), and rank 1 when two shocks share a path and neither is
   identified (too high). Both statements hold under valid, exogenous regimes. Our point is that a homoskedasticity
   test rejects strongly when there is no true heteroskedasticity at all, because the regime rule manufactures it.
   Shared spirit: a significant test does not certify identification. Cite it as related.
4. **Placebo, shuffle, or lagged-window advice?** None.

How our result fits its framework (useful for the project write-up):

- Its Assumption 1 is Var(eps_i | W_i) = H_i diagonal. Our Proposition D says what is estimated when the regime is
  not in an admissible conditioning set: C_r = Cov(eps | regime r) is not diagonal, and the estimate is B0 G.
- In its GARCH example, W_t is the information at the end of t-1. A lagged window is a function of that set, so
  Assumption 1 can hold. A centered or trailing window contains u_t, so it is not. This gives a formal reason
  why lagged windows are safe.
- Its Proposition 1 needs a weight w_i that depends only on the conditioning information. Our result is that
  Proposition 1 with a weight that depends on the current residual of one variable returns the Cholesky factor
  with that variable first (Proposition A, Gaussian case).

## 2. Brunnermeier, Palia, Sastry and Sims, "SVAR identification through heteroskedasticity with misspecified regimes"

Read via a fetch of sims.princeton.edu/yftp/bpss/IDHmsspcfdRgms.pdf (summary of the PDF, not a full read).

- Result: if variances also change within the assumed regimes, or the regime dates are wrong, the coefficients are
  still usually estimated consistently. Within a regime the covariance becomes a weighted average of diagonal
  sub-regime covariances, so the eigenvectors still recover A0. The cost is efficiency.
- Regimes are treated as given time spans. The paper does not discuss choosing regimes from the residuals or
  realised volatility, and it does not mention a bias toward a recursive ordering.
- Why it does not cover our case: the weighted-average argument needs each sub-regime covariance of the true shocks
  to be diagonal. Under residual-based selection, the selection itself makes it non-diagonal (Proposition D). This is
  the same gap as in the Rigobon-Sack appendix B argument (r36).

## 3. Search (web, 2026-11-14)

Two searches for residual-based or endogenous regimes in identification through heteroskedasticity. Results:
- Bacchiocchi et al. (arXiv 2403.06879, partially identified heteroskedastic SVARs);
- Herwartz (2022, Economic Inquiry);
- Lewis staff reports;
- the svars vignette;
- Rigobon's contagion paper (NBER w7493);
- a Bank of England poster.

None, from titles and snippets, addresses residual-based regimes. These were not read in full. Bacchiocchi et al.
use an exogenous October 1987 break, according to Milunovich.

## 4. Novelty status

- Residual-based regime bias: Lewis (Annual Review of Economics 2025, section 3.1) still says it "has not been
  explored in the literature". Milunovich (October 2026) and BPSS assume it away.
- Not found anywhere: the collapse to Cholesky (Propositions A and D), the fat-tail dial (Proposition E), and the
  shuffle placebo.
- Google Scholar: done, see section 6. Nothing overlaps; one close 2026 paper must be cited and distinguished.

## 6. Google Scholar search (user's Chrome, 2026-11-14)

The sandbox cannot fetch Scholar (robots.txt), so the search ran in the user's own browser. There were 11 queries
covering endogenous or estimated regimes, "based on the residuals", Rigobon-Sack with "rolling variance" and bias,
"squared residuals" with Cholesky, data-driven or endogenously determined volatility regimes, and papers since 2023.
Only titles, snippets and abstracts were read.

**Closest in spirit; must be cited and distinguished.**

- Cigna, M. (2026). "Masking Weak Identification: Omitted Variables in Models Identified by Heteroskedasticity".
  LEM working paper (lem.sssup.it).
  - What it shows: an omitted variable whose relative volatility differs across regimes can widen the eigenvalue
    gap. A weakly identified or unidentified system then looks identified, and pre-tests of identification
    strength are fooled. The distortion grows with n.
  - Overlap: the same headline, "spurious evidence of identification".
  - Difference: the mechanism is omitted variables with exogenous regimes. Ours is residual-based regime selection
    with no omitted variable. Ours also gives the exact estimand (Cholesky; B0 G), the fat-tail dial and the
    shuffle placebo. Positioning: two separate routes to spurious identification.
  - To do: read it in full.

**Related, different mechanism.**

- Macaulay, A. (2026). "Identification via Heteroskedasticity when Attention is Endogenous". SSRN 6350358. Rational
  inattention makes the transmission depend on the variance regime, which breaks the assumption of constant B.
- Demetrescu, M. and Salish, N. (2024). "(Structural) VAR models with ignored changes in mean and volatility".
  International Journal of Forecasting. Ignored breaks lead to a blend of variance regimes.
- Bohl, Siklos and Werner (2007), Journal of Banking and Finance. A Rigobon-Sack-type application that guards
  against "spurious regime dating" by trying other dating schemes, including Markov switching. This is robustness
  across schemes, not an analysis of the bias. It shows that applied authors were uneasy about the issue.
- Ravn (2011), Danmarks Nationalbank WP. He says it is "not obvious" how high variance should be defined from
  rolling variances. This concerns the choice of regime definition, not bias.

**Relevant to the earlier line (r24-r35), not to Cholesky in disguise.**

- Li, D. "Semiparametric Identification of SVAR Models with Zero Lower Bound" (dake-li.github.io, undated). The
  snippet says it links ICA to identification through heteroskedasticity through Hessian matrices. To do: check
  against the r35 mirror-image result.

**Confirmed again.** Lewis (2024 WP; Annual Review 2025) notes that residual-based regimes risk bias. Rigobon and
Sack (QJE 2003) state that misspecification of the regimes "does not bias" their estimates.

Updated status: no paper found that analyses residual-based regime selection, shows the collapse to Cholesky, or
proposes a date-shuffle placebo. The literature on spurious identification is active in 2026 (Cigna), so the
contribution should be framed against it.

## 5. New citations

- Milunovich, G. (2026). Identification through heteroskedasticity in one lemma. arXiv 2610.41361.
- Brunnermeier, M., Palia, D., Sastry, K. and Sims, C. SVAR identification through heteroskedasticity with
  misspecified regimes. Note, sims.princeton.edu. Year and status still to check.
- Lewis, D. J. (2025). Identification based on higher moments in macroeconometrics. Annual Review of Economics 17,
  665-693. Published version of the cemmap working paper cited in r36.
