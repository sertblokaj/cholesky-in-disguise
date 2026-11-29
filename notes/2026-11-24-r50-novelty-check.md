# Full novelty check of the project

Date: 24 November 2026. Tools used: OpenAlex (semantic search, full-text search, citation trails), Consensus, alphaXiv (full-text reading), and web search.

## 1. The short answer

The project is still new, but one important claim has to change.

Until now the project said, following the survey of Lewis (2025), that the bias from data-chosen regimes "has not been explored in the literature". That is not quite true. Lewis himself studied it earlier, in his PhD dissertation (Harvard, 2018) and in the working paper version of his 2021 Review of Economic Studies article (New York Fed Staff Report 871, 2018 and 2019). He explained the mechanism in words, showed with simulations that the bias can be severe, and showed that it falls when the rolling window gets longer. Strangely, his own later survey (cemmap working paper 2024, Annual Review of Economics 2025) still calls the problem unexplored.

What Lewis did not do, as far as the search found, is say what the biased estimator actually returns, when the bias is large or small, or how a researcher can detect it. Those are exactly the parts of this project that remain new. So the project must cite Lewis (2018, 2019) as the first to raise the problem, and present itself as the work that explains and measures it.

## 2. What was searched

- OpenAlex semantic search with a long description of the project idea (50 closest works, top 30 read).
- OpenAlex full-text search: ("identification through/via heteroskedasticity" or "identified through heteroskedasticity") and ("estimated regimes" or "endogenous regimes" or "rolling variance" or "rolling window variance"), 2015 onward: 8 hits, none on this problem except Lewis's own work.
- OpenAlex citation trails: all 57 works since 2021 that cite Rigobon and Sack (2003) and mention heteroskedasticity, regimes or identification; all 27 works since 2022 that cite Lewis (2021) and mention regimes, bias, misspecification or robustness.
- OpenAlex search for permutation, shuffle or placebo diagnostics in heteroskedasticity-based identification: nothing relevant.
- Consensus: four searches (data-chosen regimes, endogenous regime classification, rolling-variance thresholds, Rigobon-Sack replications), 25 results each.
- alphaXiv: three discovery searches (arXiv econ.EM and stat), plus full-text reading of the closest papers.
- Papers read in full text (not only abstracts): Lewis, NY Fed Staff Report 871 (2019 revision); Lewis, PhD dissertation chapter 2 (Harvard 2018); Lewis, published RES version (UCL repository, November 2020); Lewis, cemmap survey CWP03/24 (2024); Shang and Wozniak (2026, arXiv 2603.16035).
- Lewis (2021) online supplement (Review of Economic Studies, December 2020 version): read in full text after the first version of this report, via the journal page. Section 6.2 is the relevant part.
- Not accessible: the final Annual Review of Economics PDF (the cemmap version was read instead) and the full text of Akbal and Dovi (2026). The Zenodo replication zip and the supplement PDF could not be downloaded into the sandbox (proxy 403), so the supplement was read through alphaXiv instead.

## 3. The closest prior work: Lewis (2018, 2019, 2021 supplement)

**Update after reading the published supplement.** Section 6.2 of the online supplement of Lewis (2021), "Bias and parameter sensitivity in the Rigobon (2003) model", is the published version of the dissertation material. It calls this "a source of bias ... heretofore unaddressed in the literature". Its Table 19 shows that a median split on the trace of the residual covariance makes two independent shocks correlated at +0.33 in one regime and -0.33 in the other. It says the bias is "a true bias and not a finite sample property" as long as regimes are locally determined, and that "the bias cannot be formally derived", so it is only illustrated heuristically. Tables 20 and 21 repeat the window, norm and threshold experiments for Markov-switching and stochastic-volatility data (with the Rigobon-Sack style rule on one residual, one-period window, median: H12 = -0.03 and 0.00 against a true 0.28 to 0.30). Even the best rule gave a monetary policy effect about 30 percent too large. Lagged windows, fat tails, genuine-versus-mechanical contrast, the four-regime rule and diagnostics are not discussed.

This makes the framing of the project sharper: Lewis states that the bias cannot be formally derived; Proposition 4.1 of the project derives it exactly for normal shocks and a one-variable rule.

**What Lewis found (verified in the full text).**

- Dissertation, Section 2.5.1: if regimes are estimated, the shocks need not be uncorrelated within a regime; an extra unknown term appears, and assuming it is zero "biases estimates". High regimes mix in calm periods "with draws of the shocks conducive to large" residuals.
- He describes a trade-off: longer windows shrink the within-regime correlation, but very long subsamples converge to the same covariance matrix, so identification becomes weak.
- Study 1 (Table 2.3, T = 200, Markov-switching data): rolling windows of 1, 7 and 13 periods; sorting on the trace of the residual covariance or on one residual; median or mean plus one standard deviation thresholds. Result: "severe bias" with the one-period rule, falling with window length. He recommends a 13-period window, the trace and a median split.
- Staff Report 871 repeats this: estimating regimes "can induce bias in estimates, since the estimated regimes may be endogenous with respect to the structural shocks", and when volatility changes are small "estimated regimes will be increasingly determined by realized shock values instead, biasing estimates" (details in Section 5 of the supplement).

**What Lewis did not do (as far as could be read).**

- He does not say what the estimate converges to. His Table 2.3 is, however, consistent with the project: with the one-period rule on one residual and a median split, the estimated off-diagonal coefficient H12 is -0.03 against a true value of 0.28, which is almost exactly the zero restriction of a Cholesky ordering. He reports it as bias, not as a recursive ordering.
- He does not consider normal versus fat-tailed shocks, genuine versus mechanical contrast, lagged windows, the four-regime rule of Rigobon and Sack in particular, a diagnostic, or a re-examination of a published study.

## 4. Verdict claim by claim

| Claim of the project | Verdict | Closest prior work |
|---|---|---|
| Data-chosen regimes can bias heteroskedasticity-based estimates | Already known (Lewis 2018, 2019) | Lewis dissertation ch. 2; NY Fed SR 871 |
| The problem is "unexplored" | Must be removed or reworded | Lewis (2025) says so, but Lewis (2018, 2019) explored it |
| Normal shocks + one-variable rule = exact Cholesky ordering, via the Pearson-Lawley regression argument; LR test still rejects | New (not found anywhere) | Lewis Table 2.3 is numerically consistent but not explained |
| Four-regime Rigobon-Sack rule returns the symmetric square root (equal standardised coefficients) | New | none found |
| Fat tails partly rescue the estimate; rescue slow at practical thresholds; fails with equal loadings | New in this form | non-Gaussian identification literature (Comon 1994; Lanne, Meitz and Saikkonen 2017) gives the reason, not the result |
| Genuine heteroskedasticity can make the estimate worse than Cholesky (tug of war) | New | none found |
| Lagged (past-only) windows avoid the mechanical bias but are noisier | Mostly new | Lewis studies window length, not lagged windows; GARCH-type identification uses past information by construction |
| Shuffle placebo for the mechanical share of the contrast | New | no permutation diagnostic found for this purpose |
| ICA more accurate than regime-based estimators with fat tails | Partly known | Monte Carlo comparisons in Lewis (2021), Herwartz and Ploedt (2015), Lange, Herwartz and Maxand (2019), Bertsche and Braun (2022); none with data-chosen regimes |
| LR test of equal covariances over-rejects with fat tails | Known, not a contribution | Lutkepohl et al. (2021) assume elliptical errors; Shang and Wozniak (2026) report spurious rejections with two-state Markov models |
| Re-examination of Rigobon and Sack (2003): sign survives, size fragile; published moments give 0.0161 not 0.0214 | New | Furlanetto (2008) finds the reaction weakens after the late 1990s with the same method; Ravn (2012) studies asymmetry |
| Emerging-market panel: almost all contrast mechanical, damage limited | New | none found |

## 5. Other recent work the project should cite

- **Lewis (2018), Essays in Time Series Econometrics, PhD dissertation, Harvard University.** Chapter 2, Section 2.5. The first statement and simulation of the bias.
- **Lewis (2019), Identifying Shocks via Time-Varying Volatility, Federal Reserve Bank of New York Staff Report 871 (revised May 2019).** Same point in the working paper.
- **Shang and Wozniak (2026), arXiv 2603.16035.** Bayesian Markov-switching models with many sparse regimes and Bayes-factor checks of homoskedasticity. Relevant because they estimate regimes inside the likelihood instead of fixing them from the data, and because their two-state models captured a few outlying dates and produced spurious evidence of heteroskedasticity (related to Appendix B).
- **Akbal and Dovi (2026), Econometrics Journal (IMF Working Paper 2026/100).** Weak-identification-robust inference via heteroskedasticity that "does not require ex ante regime labelling". An alternative route around the problem; full text not read.
- **Kolesar and Plagborg-Moller (2025), Journal of Business and Economic Statistics.** Identification from heteroskedasticity or non-Gaussianity is "highly sensitive to departures from linearity". A different failure mode worth one sentence.
- **Montiel Olea, Plagborg-Moller and Qian (2022), AEA Papers and Proceedings.** A critical review of identification from higher moments; fits the literature chapter.
- **Herwartz and Ploedt (2015, OBES), Lange, Herwartz and Maxand (2019), Bertsche and Braun (2022, JBES).** Earlier Monte Carlo comparisons of statistical identification methods; cite where Chapter 5 compares ICA with the regime estimators.
- **Furlanetto (2008), Norges Bank working paper.** Applies the Rigobon-Sack method to the US, UK, Japan and the euro area; finds the US reaction weakens after the late 1990s. Supports Chapter 6.
- **Bandyopadhyay (2026), "Shared Volatility and the Limits of One-Shock Explanations of Stock Returns", SSRN.** Cites Lewis (2021) and is about shared volatility; only the title and keywords were seen, so it should be read before deciding whether it matters.

## 6. Reference checks

OpenAlex confirmed Rigobon (2003), Rigobon and Sack (2003), Lewis (2025), Cigna (2026), Macaulay (2026), Pearson (1903), Bacchiocchi et al. (2024) and Bohl, Siklos and Werner exactly. Corrections:

- Lawley: OpenAlex dates the note 1944 (Proceedings of the Royal Society of Edinburgh A, volume 62, 1943-44 session). Check the printed year before submission.
- Bohl, Siklos and Werner: OpenAlex dates it 2006 (online first; DOI 10.1016/j.jbankfin.2006.04.003); the project cites the 2007 volume 31. Add issue and page numbers from the journal before submission.
- Ravn: the published version is "Has the Fed Reacted Asymmetrically to Stock Prices?", B.E. Journal of Macroeconomics, 2012. Cite that instead of the 2011 working paper.
- Sims (2020) is not in OpenAlex; Consensus lists it as a 2020 note with 10 citations. Keep it as an unpublished note.

## 7. What to change in the project (Ctrl+F edits)

Status: all edits below have been applied to the project draft, with the wording updated to cite Lewis (2018) and the Lewis (2021) online supplement instead of the 2019 working paper. A paragraph on Shang and Wozniak, Akbal and Dovi, Kolesar and Plagborg-Moller, and Montiel Olea et al. was added to Section 2.5, Furlanetto (2008) to Section 2.2, and Lewis (2021) and Bertsche and Braun (2022) to Section 2.3.

**Edit 1, Chapter 1, Section 1.1.** Find:

"In a recent survey, Lewis (2025) notes that regimes built from squared residuals depend on the realised shocks, that the shocks may therefore no longer be uncorrelated within an estimated regime, and that this possible source of bias has not been explored in the literature."

Replace with:

"Lewis (2018, 2019) pointed out that regimes estimated from the residuals are endogenous with respect to the structural shocks, and showed in simulations that this can bias the estimates severely, especially when the window used to classify a date is short. In his recent survey, Lewis (2025) lists this source of bias among the issues that have not been explored further. What the biased estimator actually returns, when the bias is large, and how it can be detected have not been studied."

**Edit 2, Chapter 2, Section 2.5, last paragraph.** Find the paragraph beginning "The specific problem of regimes constructed from the residuals is mentioned in the survey of Lewis (2025)" and replace it with:

"The specific problem of regimes constructed from the residuals was first raised by Lewis (2018, 2019). He noted that, when regimes are estimated, the structural shocks need not be uncorrelated within a regime, so that the standard estimator is biased, and he showed in simulations with Markov-switching volatility that the bias is severe when a date is classified by its own residual and falls as the rolling window becomes longer. On this basis he recommended a thirteen-period window, the trace of the residual covariance and a median split. His survey (Lewis, 2025) still describes the issue as unexplored. To the best of the author's knowledge, based on searches of OpenAlex, Consensus and arXiv in November 2026, no study characterises what the estimator returns in this case, how the result depends on the distribution of the shocks and on genuine volatility changes, or how the problem can be detected in a given data set."

**Edit 3, Chapter 1, Section 1.4.** Find:

"a problem that Lewis (2025) describes as unexplored"

Replace with:

"a problem first raised by Lewis (2018, 2019) but not characterised"

**Edit 4, Chapter 5, Section 5.2, after the paragraph on the normal shocks.** Add one sentence: "This is consistent with the simulations of Lewis (2018, Table 2.3), where a one-period rule on one residual gave an off-diagonal coefficient of -0.03 against a true value of 0.28, that is, almost exactly the zero restriction of a recursive ordering."

**Edit 5, References.** Add Lewis (2018), Lewis (2019), Shang and Wozniak (2026), Akbal and Dovi (2026), Kolesar and Plagborg-Moller (2025), Montiel Olea, Plagborg-Moller and Qian (2022), Herwartz and Ploedt (2015), Lange, Herwartz and Maxand (2019), Bertsche and Braun (2022), Furlanetto (2008); update Ravn to the 2012 journal version.

## 8. Honest limits of this check

- The online supplement of Lewis (2021) has now been read (its Section 6.2, not Section 5 as the 2019 working paper numbered it). It contains no more than the dissertation chapter on this point, apart from the stochastic-volatility table.
- OpenAlex full-text search covers about 100 million works but not every working paper; central bank working paper series were covered only through OpenAlex and Consensus, not by browsing each series.
- Novelty claims are "not found", never "proved absent".

## Sources

- Lewis, D. J. (2019). Identifying Shocks via Time-Varying Volatility. FRBNY Staff Report 871. https://www.newyorkfed.org/medialibrary/media/research/staff_reports/sr871.pdf
- Lewis, D. J. (2018). Essays in Time Series Econometrics. PhD dissertation, Harvard. https://dash.harvard.edu/server/api/core/bitstreams/d8ec7049-4b66-41b2-a6fd-fc6afc3bd098/content
- Lewis, D. J. (2021), published version (UCL repository). https://discovery.ucl.ac.uk/10160482/1/TVVID_multipliers_September.pdf
- Lewis, D. J. (2024). Identification based on higher moments. cemmap CWP03/24. http://dx.doi.org/10.47004/wp.cem.2023.0324
- Shang, F. and Wozniak, T. (2026). arXiv 2603.16035. https://arxiv.org/abs/2603.16035
- Akbal, O. F. and Dovi, M.-S. (2026). Econometrics Journal, doi 10.1093/ectj/utag013; IMF WP 2026/100. https://www.imf.org/en/publications/wp/issues/2026/05/22/robust-inference-via-heteroskedasticity-in-linear-models-576273
- Kolesar, M. and Plagborg-Moller, M. (2025). Dynamic Causal Effects in a Nonlinear World. JBES. https://consensus.app/papers/details/w:ee69ced7-5f5a-47b0-be93-3902e44a7dfb/
- Montiel Olea, Plagborg-Moller and Qian (2022). AEA P&P, doi 10.1257/pandp.20221047.
- Herwartz and Ploedt (2015). OBES, doi 10.1111/obes.12098.
- Furlanetto, F. (2008). Does Monetary Policy React to Asset Prices? Norges Bank. http://hdl.handle.net/11250/2497778
- Ravn, S. H. (2012). B.E. Journal of Macroeconomics, doi 10.1515/1935-1690.2452.
- Lewis replication package (Zenodo). https://zenodo.org/records/4448256
- OpenAlex queries: reproducible via the reproduce_url links recorded in the session log.
