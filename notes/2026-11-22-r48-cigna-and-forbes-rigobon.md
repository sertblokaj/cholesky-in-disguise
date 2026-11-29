# 2026-11-22 (r48) - Literature check: Cigna (2026) and Forbes and Rigobon (2002)

No code. Both papers were read for the novelty claim and the literature chapter.

## 1. Cigna (2026), "Masking Weak Identification: Omitted Variables in Models Identified by Heteroskedasticity"

LEM Working Paper 2026/31, Scuola Superiore Sant'Anna, October 2026, 22 pages. Read in full from the PDF the user
saved locally.

**Setting.**
- Two volatility regimes with KNOWN break dates. The Monte Carlo has a "known volatility break", and the empirical
  example uses the 1984Q1 break, with 1985Q1 as a check.
- The omitted variable enters only contemporaneously (Assumption 1). It adds a rank-one term sigma_r^2 b b' to each
  observed regime covariance, with lambda_f = sigma_2^2 / sigma_1^2 its own volatility ratio.

**Results.**
- **Lemma 1 (IV reading, after Lewis 2022).** The first-stage relevance equals the true relevance plus a wedge
  b_2^2 Delta psi. The same omission also breaks the exclusion restriction.
- **Propositions 1-2 (first order).** The omitted factor is an "attractor" at lambda_f that pulls each eigenvalue
  toward it. Its pull depends on the alignment a_i = (b'q_i)^2 and on the distance lambda_f - lambda_i. With strong
  identification the gap can widen or narrow.
- **Theorem 1.** Exact formula for the perturbed gap (secular equation and matrix determinant lemma).
- **Theorem 2 (degeneracy lifting).** If the true eigenvalues are equal (nothing identified), the observed gap is
  sigma_1^2 (a_1 + a_2) |lambda_f - lambda| / (1 + sigma_1^2 (a_1 + a_2)) > 0. This holds whenever the omitted
  variable is heteroskedastic relative to the shocks and not orthogonal to the degenerate subspace.
- **Corollary 2.** With n variables, a rank-one omission lifts only one eigenvalue, so it mimics PARTIAL
  identification.

**Monte Carlo.** He changes one line of the Lutkepohl et al. (2021) replication code, starting from DGPs in which
nothing is identified. The rejection rate of the identification test rises with the predicted lift. For a lift of
1.33 it is 0.21 at T = 100 and 0.73 at T = 500, so the distortion grows with the sample. With three variables the
contaminated system cannot be told apart from a genuinely partially identified DGP.

**Empirical example.** US unemployment and participation, with industrial production as the omitted variable;
quarterly data, 1970Q1-2007Q4, break at 1984Q1. The bivariate system looks fully identified (p = 0.002). Adding
production leaves the labour-market pair unseparated (p = 0.645).

**Checked against our work.**

| Feature | Cigna (2026) | This project |
|---|---|---|
| Regime dates | known, exogenous | chosen from the residuals |
| Source of the distortion | omitted heteroskedastic variable | the regime rule itself |
| Object studied | the eigenvalue gap (strength diagnostics) | where the estimated direction lands (rotation theta) |
| Collapse to Cholesky | not discussed | yes (Proposition A) |
| Fat tails | not discussed | Theorem E, with its rate |
| Placebo or shuffle test | not discussed | variance-ratio placebo |
| Rigobon-Sack residual rule | not discussed (cites Rigobon-Sack 2004, the event-day paper) | audited |

**Verdict.** No overlap: the two papers describe two separate routes to spurious identification.

**A useful bridge.** Under normal data our sorting rule injects a rank-one heteroskedastic term along the sorting
variable's direction a, because Delta is proportional to a a'. That is the same algebraic object as Cigna's omitted
factor, fully aligned. His Corollary 2 (spurious partial identification) matches our finding that only one shock
appears identified. Our extra content is that the estimated direction lands exactly on the Cholesky column, and that
no variable needs to be missing.

**Citation fix.** Cigna cites the misspecified-regimes note as "Sims, Christopher A. (2020), SVAR identification
through heteroskedasticity with misspecified regimes, Princeton University". Use that instead of our "Brunnermeier,
Palia, Sastry and Sims (undated)". The file sat in the bpss folder of Sims's website, which explains our guess.

**Overlap with our planned test.** Our proposed worst-case data set (US output and unemployment with the 1984 break)
is close to Cigna's example. Our test must therefore be framed as data-chosen regimes against the exogenous 1984
break, which he does not study.

## 2. Forbes and Rigobon (2002), "No Contagion, Only Interdependence: Measuring Stock Market Co-movements"

Journal of Finance 57(5), 2223-2261; read from NBER WP 7267. The equations were garbled in extraction, so the
formulas below are the standard published ones.

- Correlations estimated in high-volatility periods are biased upward even when the link between markets is stable:
  rho* = rho sqrt((1 + delta) / (1 + delta rho^2)), where delta is the relative rise in the variance of the source
  market.
- Their correction: rho = rho* / sqrt(1 + delta (1 - rho*^2)). It assumes no feedback and no common unobserved
  shocks; their footnote 7 admits it changes otherwise.
- Crisis periods are fixed event dates (for example one month from 17 October 1997 for Hong Kong), not chosen from
  the data.
- Once adjusted, almost no contagion is found. This finding comes partly from a summary of the paper, not the full
  text.

**Link to our work.** The mathematics is the Pearson-Lawley selection result: selecting on x changes the variance of
x but leaves the regression of y on x unchanged. That is the engine of our Proposition A. The project must cite
Pearson (1903), Lawley (1943) and Forbes and Rigobon (2002) for it. Exact Pearson and Lawley references still to be
checked.

## 3. Changes made

- Literature chapter to-do: frame the contribution as "two routes to spurious identification (Cigna: omitted
  variables; ours: data-chosen regimes)", and credit Pearson-Lawley and Forbes-Rigobon for the Gaussian selection
  step.
