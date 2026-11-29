# Cholesky in Disguise

**What identification through heteroskedasticity delivers when volatility regimes are chosen from the data**

Ismayil Huseynzade, working paper, November 2026 (version 2.0).

- Paper (PDF): [`paper/paper.pdf`](paper/paper.pdf)
- Paper (Markdown source): [`paper/paper.md`](paper/paper.md)

## The idea in one paragraph

Identification through heteroskedasticity (Rigobon, 2003) identifies a structural VAR from changes in the volatility of the shocks. Applied work often picks the calm and turbulent regimes from the residuals themselves, for example with thresholds on rolling variances (Rigobon and Sack, 2003). Lewis (2018, 2021) showed by simulation that this can bias the estimates. This paper characterises the bias. With normally distributed shocks, sorting the regimes on the volatility of one variable returns **exactly the Cholesky ordering with that variable first**, while the usual likelihood-ratio test reports strong heteroskedasticity. In general the estimate is the truth rotated by the eigenvectors of the regime contrast of the true shocks. Fat tails pull it back toward the truth, but slowly; genuine volatility changes can help or make things worse than Cholesky; and, to first order and when the mechanical cross moments are small, the bias is a combination of the cross moments created by the rule divided by the strength of identification. A shuffle placebo measures how much of the regime contrast the rule creates in data without volatility clustering. Version 2.0 adds a remedy: a **donut window**, which classifies each date from its neighbours but not from itself, removes the bias whenever the shocks are sign-symmetric, and comes with a permutation test, a HAC test for large samples and a bootstrap that recomputes the regimes, which give approximately correct or conservative inference in simulations. In a horse race, ICA and (in most designs) a Markov-switching likelihood remain more accurate than any data-chosen rule.

## Main results

| Result | Where |
|---|---|
| Any two-regime rule: estimate = truth rotated by the eigenvectors of the regime contrast (Proposition 1) | Section 3.2, Appendix A.1 |
| Normal shocks + one-variable rule = exact Cholesky ordering; LR test still rejects (Proposition 2) | Section 3.3, Table 1, Figure 1 |
| Fat tails: rotation shrinks like p^(2/alpha) (Proposition 3); slow at practical thresholds | Section 3.4, Table 2 |
| Genuine volatility changes can make the estimate worse than Cholesky | Section 3.6, Figure 3 |
| Four-regime Rigobon-Sack rule returns approximately the symmetric square root of the correlation matrix | Section 3.7, Table 6 |
| First-order bias: mechanical cross moments divided by identification strength, valid when the cross moments are small (Proposition 5) | Section 3.7 |
| Shuffle placebo has correct size where the LR test rejects in most samples; little power when the minor shock is the volatile one | Sections 4 and 5.5 |
| In our designs, ICA is more accurate than the data-chosen regime estimators with fat-tailed shocks | Sections 5 and 7.3 |
| Donut window (date t left out of its own window): consistent under sign-symmetric shocks (Proposition 6); permutation test, HAC test (large samples) and block bootstrap for inference | Sections 7.1-7.3 |
| Usual centered window can reverse the sign of the economic coefficient; in the emerging market panel it gives a negative pass-through in Brazil and Indonesia, where the donut window, ICA and Markov switching give a positive one | Sections 7.3, 7.4 |
| Rigobon and Sack (2003): sign survives, size ranges 0.005 to 0.025 in their sample period | Section 6.2 |
| 25 emerging economies: regime contrast largely mechanical (permutation test significant in 11 of 25); regime-based and ICA estimates agree on average but differ by country | Section 6.3 |

## Repository layout

```
paper/            the paper (PDF and Markdown) and its figures
src/ddregimes/    small Python package: regime rules, estimators, accuracy measures, shuffle placebo
replication/      clean scripts that reproduce Tables 1, 3 and 6, the first block of Table 7, Section 5.5 and Figure 1
archive/          the original research scripts behind all other tables, with their saved output (see archive/README.md)
notes/            dated research notes written during the project (some numbers were later corrected; the paper is authoritative)
docs/             visual-explainer.html: interactive summary of the findings (open in a browser; live simulation plus figures from the paper)
```

## Quick start

```bash
pip install -r requirements.txt
cd replication
python t1_within_regime_correlation.py        # Table 1   (about 10 seconds)
python t2_monte_carlo_no_heteroskedasticity.py # Table 3   (a few minutes)
python t4_four_regime_symmetric_root.py        # Table 6   (about a minute)
python t6_placebo_power.py                     # Section 5.5, size, power and break search
python t7_four_regime_garch.py                 # Table 7, first block
python f1_regression_invariance.py             # Figure 1
```

Each script prints the numbers reported in the paper; the expected output is saved next to it (`*_output.txt`).

Using the package directly:

```python
import numpy as np, sys; sys.path.insert(0, "src")
from ddregimes import one_variable_regimes, two_regime, max_angle, cholesky_factor, shuffle_placebo

rng = np.random.default_rng(0)
B0 = np.array([[1.0, 0.5], [0.3, 1.0]])
U = rng.standard_normal((3000, 2)) @ B0.T                 # no heteroskedasticity at all
w, ok = one_variable_regimes(U, j=0, mode="centered", K=21)
B, *_ = two_regime(U, w, ok)
print(max_angle(B, cholesky_factor(np.cov(U.T))))         # close to 0: the estimate is a Cholesky ordering
print(shuffle_placebo(U, lambda X: one_variable_regimes(X, 0, "centered", 21))["mechanical_share"])  # close to 1
```

## Data

- **Emerging-market panel (Section 6.3):** World Bank Global Economic Monitor, monthly exchange rates (DPANUSSPB) and consumer prices (CPTOTNSXN), included in `archive/data/gem/` under the Creative Commons Attribution 4.0 license of the World Bank. Source: https://datacatalog.worldbank.org/search/dataset/0037798
- **Daily US data (Section 6.2):** replication data of Ehrmann, Fratzscher and Rigobon (2011, Journal of Applied Econometrics), available from the journal's data archive. Not redistributed here; the archive scripts take the file path as an argument.

## How to cite

See [`CITATION.cff`](CITATION.cff), or:

> Huseynzade, I. (2026). Cholesky in Disguise: What Identification Through Heteroskedasticity Delivers When Volatility Regimes Are Chosen From the Data. Working paper, version 2.0. https://github.com/sertblokaj/cholesky-in-disguise

## Provenance

The paper, figures and code carry author marks, and MANIFEST-SHA256.txt lists a SHA-256 fingerprint of every file in this release. See PROVENANCE.md for how to verify them and how a timestamp proof can be added.

## Use of AI tools

This project was carried out with assistance from AI, used for literature search, derivations, simulation code and drafting.

## License

Code: MIT (see `LICENSE`). Paper, figures and notes: Creative Commons Attribution 4.0 (CC BY 4.0). World Bank data: CC BY 4.0, World Bank.
