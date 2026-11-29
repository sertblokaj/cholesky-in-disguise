---
title: "Cholesky in Disguise: What Identification Through Heteroskedasticity Delivers When Volatility Regimes Are Chosen From the Data"
author: "Ismayil Huseynzade"
date: "Working paper, version 2.0, 27 November 2026"
abstract: |
  Identification through heteroskedasticity is widely used to estimate structural vector autoregressions without a recursive ordering. In applied work the volatility regimes are often chosen from the reduced-form residuals, for example by thresholds on rolling variances. Lewis (2018, 2021) showed by simulation that such regimes can bias the estimates and noted that the bias is hard to derive. This paper characterises it. For any two-regime rule, the estimator converges to the true impact matrix rotated by the eigenvectors of the regime contrast of the true shocks, and it is consistent only if the rule leaves the shocks uncorrelated within regimes. With normally distributed shocks, sorting the regimes on the volatility of one variable returns exactly the Cholesky ordering with that variable first, while the usual likelihood-ratio test reports strong heteroskedasticity; the four-regime rule of Rigobon and Sack (2003) returns, approximately, the symmetric square root of the residual correlation matrix. Fat tails pull the estimate toward the truth, but only at the rate of the turbulent share to the power two over the tail index, and genuine volatility changes can either reduce the bias or make it worse than the Cholesky ordering. To first order, and when the mechanical cross moments are small relative to the strength of identification, the bias is a combination of these cross moments divided by that strength. A shuffle placebo measures how much of the regime contrast the rule produces in data without volatility clustering. A simple modification, the donut window, which classifies each date from its neighbours but not from itself, removes the mechanical cross moment whenever the shocks are sign-symmetric, so the estimator becomes consistent under Markov-switching, stochastic or symmetric GARCH volatility; the usual likelihood-ratio test must then be replaced by a permutation, HAC or bootstrap procedure. In Monte Carlo experiments with fat-tailed or Markov-switching shocks, independent component analysis, and in most designs likelihood-based Markov switching, are more accurate than every data-chosen rule; of the three data-chosen rules compared, only the two windows that leave out the classified date, donut and lagged, converge to the truth. In daily US data, the positive reaction of monetary policy to the stock market found by Rigobon and Sack (2003) survives with the donut window but is fragile in size; in a monthly panel of 25 emerging economies, the usual window gives a negative exchange rate pass-through in Brazil and Indonesia, where the donut window, independent component analysis and Markov switching all give a positive one.
keywords: "structural VAR; identification through heteroskedasticity; volatility regimes; Cholesky decomposition; fat tails; independent component analysis; monetary policy"
geometry: margin=2.5cm
fontsize: 11pt
linestretch: 1.25
numbersections: false
colorlinks: true
subject: "Working paper v2.0, 27 November 2026. Copyright (c) 2026 Ismayil Huseynzade. https://github.com/sertblokaj/cholesky-in-disguise"
---

**Keywords:** structural VAR, identification through heteroskedasticity, volatility regimes, Cholesky decomposition, fat tails, independent component analysis, monetary policy. **JEL:** C32, C58, E52.

**Code and data:** all code, the reproducible scripts for the main tables, and the emerging-market data are in the repository that accompanies this paper. See the section "Data and code availability".

**Use of AI tools:** this paper was written with substantial assistance from an AI system (Anthropic's Claude), which was used for literature search, derivations, simulation code and drafting. The author checked the results, reran the simulations and takes full responsibility for the content. See the section "Statement on the use of AI tools".

# 1. Introduction

Structural vector autoregressions (SVARs) are used to measure how monetary policy affects output and prices, how the central bank reacts to asset prices, and how shocks spread across markets. All of these questions concern causal effects between variables that move at the same time, which the covariance matrix of the data cannot identify on its own. The traditional answer is a recursive ordering, the Cholesky decomposition (Sims, 1980), which is easy to apply but often hard to defend: for daily interest rates and stock prices it is implausible that either variable ignores the other within the day.

Identification through heteroskedasticity (Rigobon, 2003; Sentana and Fiorentini, 2001) promises to avoid such restrictions. If the variances of the structural shocks change between calm and turbulent periods, the covariance matrix of the data changes shape in a way that only the true structure explains. The method needs an input it does not produce: the volatility regimes. Theory assumes them known, but in applied work they are often chosen from the data. The best-known example is Rigobon and Sack (2003), who classify a day as high-variance when the thirty-day rolling variance of a reduced-form residual exceeds its mean by more than one standard deviation.

Lewis (2018, 2021) pointed out that such regimes depend on the realised structural shocks, so that conditioning on an estimated regime breaks the orthogonality of the shocks, discussed how the length of the classification window trades this bias against the speed with which volatility episodes are detected, and showed in simulations with Markov-switching and stochastic volatility that the bias can be severe when the window is short. He also noted that the bias "cannot be formally derived" (Lewis, 2021, online supplement, Section 6.2) and illustrated it heuristically. The mechanism studied here is therefore his. In his recent survey, Lewis (2025) lists it among the issues that have not been explored. This paper characterises the bias: what the estimator returns, when the result is close to or far from the truth, and how a researcher can detect the problem in a given data set.

**Main results.** First, for any rule that splits the sample into two regimes, the estimator converges to the true impact matrix rotated by the eigenvectors of a small symmetric matrix, the regime contrast of the true shocks (Proposition 1). It is consistent if and only if this contrast is diagonal, that is, if the rule leaves the shocks uncorrelated within each regime; rules that classify a date from a window containing that date generally violate this.

Second, with normally distributed shocks and regimes sorted on the volatility of one variable, the estimator returns exactly the Cholesky decomposition with that variable ordered first (Proposition 2). The proof is a short regression argument based on the classical invariance of a regression under selection on the regressor (Pearson, 1903; Lawley, 1944), the same property that Boyer, Gibson and Loretan (1997) and Forbes and Rigobon (2002) used to explain the bias of correlations measured in volatile periods. The method designed to avoid a recursive ordering therefore returns one, chosen by the sorting variable, while the likelihood-ratio test of equal regime covariances reports strong heteroskedasticity. The four-regime rule of Rigobon and Sack has a different artifact: by symmetry its two standardised coefficients are equal, and when the regime contrasts are small it returns approximately the symmetric square root of the residual correlation matrix, with coefficients determined only by the residual correlation.

Third, fat tails partly rescue the estimate, because extreme values of a sum of heavy-tailed shocks are usually caused by a single shock (Nagaev, 1979). The rotation away from the truth shrinks at the rate of the turbulent share to the power $2/\alpha$, where $\alpha$ is the tail index (Proposition 3); the rescue is slow at practical thresholds and fails when the shocks contribute equally to the sorting variable. Genuine volatility changes help only when they affect the shock that dominates the sorting variable; otherwise the genuine and mechanical parts of the contrast pull in different directions and the estimate can become worse than the Cholesky ordering. To first order, and as long as the mechanical cross moments are small relative to the strength of identification, the bias is a combination of these cross moments divided by that strength (Proposition 5).

Fourth, a shuffle placebo, which permutes the dates of the residuals before applying the regime rule, measures how much of the variance contrast the rule produces without volatility clustering. It has correct size where the usual test rejects in most samples, but it has little power when the genuinely volatile shock is not the one that dominates the sorting variable. Regimes built from past observations only avoid the mechanical bias but are noisy.

Fifth, the empirical relevance is mixed. In daily US data, the positive reaction of monetary policy to the stock market found by Rigobon and Sack (2003) survives in sign, but its size ranges from about 0.005 to 0.025 across reasonable specifications in their sample period against a published 0.021, and their published regime moments imply, with their own formula, values about 0.005 lower than the published ones (0.016 against 0.021 for their main regimes). In a monthly panel of 25 emerging market economies, the rule produces almost the entire variance contrast mechanically; because the residuals are nearly uncorrelated, the artifact lies close to both recursive orderings, and the regime-based estimates agree on average with the regime-free estimate, although weak residual correlation alone does not guarantee that the truth is nearby, and the country-level estimates differ (Section 7.4). The general lesson is that the harm done by data-chosen regimes depends on two measurable quantities: the mechanical share of the contrast and the distance between the truth and the artifact of the rule.

Sixth, the bias has a simple remedy. Under sign symmetry, the mechanical cross moment comes entirely from the classified date entering its own window. A donut window, which classifies each date from the other dates of a centered window, leaves the shocks uncorrelated within regimes whenever their signs are symmetric given their sizes (Proposition 6), which covers Markov-switching, stochastic and symmetric GARCH volatility. The estimator is then consistent, the gap between the centered and donut estimates is an estimate, subject to sampling error, of the mechanical bias in the units of the economic parameter, and a permutation test, a HAC test in large samples and a block bootstrap that recomputes the regimes give approximately correct or conservative inference in simulations. In a horse race, ICA, and in most designs a Markov-switching likelihood, are still more accurate than every data-chosen rule, so the donut window is a repair for researchers who keep data-chosen regimes, not a replacement for regime-free estimators. Applied to the emerging market panel, it changes the sign of the pass-through in three of the 11 countries with a significant regime contrast: in Brazil and Indonesia towards the estimates of ICA and Markov switching, in Egypt away from them.

**How common is the practice.** A full-text search of OpenAlex found 117 works since 2004 that mention identification through heteroskedasticity or Rigobon and Sack together with rolling windows and regimes. Of the 18 most relevant works we tried to read, 7 could be read, two of them only as an abstract or summary; the other 11 were behind publisher pages that blocked automated access, so this is a targeted review rather than a census (the query and the classification are in the replication archive). Data-chosen regimes in the form of Rigobon and Sack remain in applied use: Furlanetto (2011) applies their thirty-day rule to several countries, with a threshold of one standard deviation above the mean (half a standard deviation for Norway, Sweden and the United Kingdom), and Rahman (2025) applies a four-week rolling-variance rule of the same type to weekly US data. Other applications choose a few break dates with the help of rolling estimates and test them (Angelini, Bacchiocchi, Caggiano and Fanelli, 2018) or estimate latent volatility states (Bua and Trecroci, 2018).

**Related literature.** Rigobon (2003) shows that misspecified regimes still give consistent estimates when the regimes are unrelated to the shocks; Milunovich (2026) unifies the identification results in one lemma under correctly specified regimes. Lewis (2022) and Lutkepohl, Meitz, Netsunajev and Saikkonen (2021) study weak identification and identification tests; Bacchiocchi, Bastianin, Kitagawa and Mirto (2024) study partial identification. Cigna (2026) shows that an omitted heteroskedastic variable can make an unidentified model look identified through a rank-one distortion of the same form as Proposition 2, and Macaulay (2026) shows that endogenous attention can make transmission regime-dependent. Kolesar and Plagborg-Moller (2025) show that identification from heteroskedasticity or non-Gaussianity is sensitive to nonlinearity, and Montiel Olea, Plagborg-Moller and Qian (2022) review the strong assumptions behind identification from higher moments. Markov-switching and stochastic-volatility approaches estimate the regimes inside the likelihood (Lanne, Lutkepohl and Maciejowska, 2010; Bertsche and Braun, 2022; Shang and Wozniak, 2026), and Akbal and Dovi (2026) propose robust inference without ex ante regime labelling. Identification through non-Gaussianity (Comon, 1994; Lanne, Meitz and Saikkonen, 2017; Gourieroux, Monfort and Renne, 2017) serves as the regime-free benchmark here; Herwartz, Lange and Maxand (2022) compare statistical identification schemes based on heteroskedasticity and on non-Gaussianity in simulations, and Moneta and Pallante (2022) evaluate identification of structural VARs by independent component analysis. On the application side, Furlanetto (2011), Bohl, Siklos and Werner (2007) and Ravn (2012) apply the Rigobon-Sack approach to other central banks and periods.

The rest of the paper is organised as follows. Section 2 sets out the framework. Section 3 contains the theoretical results, Section 4 the diagnostics, Section 5 the Monte Carlo evidence and Section 6 the applications, and Section 7 the donut window, its inference and a comparison with regime-free estimators. Section 8 concludes with recommendations. Proofs are in Appendix A.

# 2. Framework

## 2.1 The structural VAR

Let $y_t$ be a vector of $k$ variables with reduced form

$$y_t = c + A_1 y_{t-1} + \dots + A_p y_{t-p} + u_t, \qquad (1)$$

estimated by OLS, and

$$u_t = B e_t, \qquad E(e_t e_t') = I_k, \qquad (2)$$

with structural shocks $e_t$ and impact matrix $B$. Since $\Sigma = BB'$ determines $B$ only up to an orthogonal rotation, the identification problem for two variables is the problem of finding one angle, and results below are stated as angles between estimated and reference impact matrices. In the application with an interest rate $i_t$ and a stock return $s_t$, the system reads $i_t = \beta s_t + \varepsilon_t$, $s_t = \alpha i_t + \eta_t$, with $\beta$ the policy response to the stock market.

## 2.2 Estimators

**Two regimes.** If the sample is split into a calm regime 0 and a turbulent regime 1 within which the shocks are uncorrelated with diagonal covariance $\Lambda_r$,

$$\Sigma_0 = B \Lambda_0 B', \qquad \Sigma_1 = B \Lambda_1 B', \qquad (3)$$

and $B$ is identified up to sign, scale and order if the variance ratios differ (Rigobon, 2003). The estimator takes the Cholesky factor $L$ of $\hat\Sigma_0$, the eigenvectors $V$ of $L^{-1}\hat\Sigma_1 L'^{-1}$, and sets $\hat B = LV$.

**Several regimes.** With $R$ regimes the Gaussian quasi-maximum likelihood (QML) estimator minimises over $A = B^{-1}$ the concentrated criterion

$$J(A) = \sum_{r=1}^{R} p_r \, \frac{1}{2} \sum_{i=1}^{k} \log\left( a_i' \hat\Sigma_r a_i \right) - \log |\det A|, \qquad (4)$$

the joint-diagonalisation criterion of Pham and Cardoso (2001), where $p_r$ are regime shares and $a_i'$ the rows of $A$. With two regimes its minimiser coincides with the eigenvalue solution. Rigobon and Sack (2003) use a different estimator for their four regimes, solving a quadratic equation in $\beta$ built from differences of regime covariance matrices; both are used in Section 6.

**A regime-free benchmark.** Independent component analysis (ICA) whitens the residuals and chooses the rotation angle $\psi$ that maximises the logcosh contrast

$$G(\psi) = \sum_{j=1}^{k} \left( \frac{1}{T}\sum_{t} \log\cosh z_{jt}(\psi) - E \log\cosh Z \right)^2, \qquad Z \sim N(0,1), \qquad (5)$$

with $E\log\cosh Z \approx 0.3743$. ICA identifies independent shocks if at most one is Gaussian (Comon, 1994).

## 2.3 Regime rules

A regime rule assigns each date to a regime using rolling averages of squared residuals. For window length $K$ we distinguish a centered window (dates around $t$, including $t$), a trailing window (the $K$ dates ending at $t$) and a lagged window (the $K$ dates ending at $t-1$). The current-date rule is the case $K = 1$. A one-variable rule sorts on a single residual, for example placing dates above the median in the turbulent regime. The Rigobon-Sack rule classifies each variable as high when its thirty-day rolling variance exceeds its mean by one standard deviation and combines the two classifications into four regimes. With a centered or trailing window, a large residual at date $t$ raises the rolling variance at $t$, so the regime of a date depends on the shocks of that date; with a lagged window it does not.

## 2.4 The regime contrast and the strength of identification

Let $w_t \in \{0,1\}$ indicate the turbulent regime, $p = E(w_t)$, and $C_r = E(e_t e_t' \mid w_t = r)$. The **regime contrast of the true shocks** is

$$\Delta = E\left[ (w_t - p) \, e_t e_t' \right] = p(1-p) \, (C_1 - C_0). \qquad (6)$$

If the shocks are uncorrelated conditional on the regime, $E(e_{1t}e_{2t} \mid w_t) = 0$, then $\Delta$ is diagonal; this holds, for example, when the rule uses only past residuals and the shocks are uncorrelated conditional on the past. The part of $\Delta$ that the rule creates by selecting on current shocks is called the **mechanical** part of the contrast; its off-diagonal elements rotate the estimate (Proposition 1). For two shocks with variance $d_{ri}$ of shock $i$ in regime $r$, the **strength of identification** is

$$S = \kappa_{12}\kappa_{21} - 1, \qquad \kappa_{ij} = \sum_r p_r \frac{d_{rj}}{d_{ri}}. \qquad (7)$$

By the Cauchy-Schwarz inequality $S \ge 0$, with equality if and only if the two shocks have proportional variances in all regimes, the classical case of no identification (Lanne, Lutkepohl and Maciejowska, 2010).

## 2.5 Accuracy

The distance between $\hat B$ and a reference $B^*$ is measured in two ways, both ignoring the sign, scale and order of the columns. The **column angle** $d(\hat B, B^*) = \min_\pi \max_j \angle(\hat b_j, b^*_{\pi(j)})$ is the largest angle between matched columns. The **rotation angle**, defined as $d(B^{*-1}\hat B, I)$, is the largest angle between the shocks implied by $\hat B$ and those implied by $B^*$, measured in the space of the reference shocks. When $\hat B = B^* Q \Gamma$ with $Q$ orthogonal and $\Gamma$ diagonal, the rotation angle depends only on $Q$ and, for two shocks, lies between 0 and 45 degrees; with the truth as reference and $Q$ as in the limit of Proposition 1, it equals $|\theta|$ in (8). The value 45 degrees is the worst possible mixture of the two shocks. The column angle can exceed 45 degrees; for the matrix $B_0$ below, rotations of the shocks produce column angles of up to about 67 degrees. Tables 2, 4 and 5, Figures 2 and 3, and the text of Sections 3.4 to 3.6, 5.2 and 5.3 that discusses them report the rotation angle; all other tables and statements report the column angle, and sentences that convert between the two name both. The reference is the truth, a Cholesky factor or another artifact of a regime rule. Unless stated otherwise the true matrix in simulations is

$$B_0 = \begin{pmatrix} 1 & 0.5 \\ 0.3 & 1 \end{pmatrix},$$

so $u_1 = e_1 + 0.5 e_2$ and $u_2 = 0.3 e_1 + e_2$. It lies 26.6 degrees from the Cholesky ordering with variable 1 first, in both measures.

# 3. What data-chosen regimes deliver

## 3.1 How a regime rule correlates independent shocks

Suppose the turbulent regime contains the dates with large $|u_{1t}|$. A date can enter it because $e_{1t}$ and $e_{2t}$ are both large with the same sign; dates on which they have opposite signs partly cancel and stay calm. The shocks therefore become positively correlated in the turbulent regime and negatively correlated in the calm regime, although they are independent. Table 1 measures this with two million simulated dates and a median split on the first residual.

Table: Within-regime behaviour of independent shocks and of the residuals; regimes sorted on the first residual, median split, n = 2,000,000. Entries are calm / turbulent.

| Shocks | Rule | Corr(e1, e2) | Slope of u2 on u1 | Residual variance | Var(u1) |
|---|---|---|---|---|---|
| normal | current date | -0.67 / +0.24 | 0.64 / 0.64 | 0.58 / 0.58 | 0.18 / 2.32 |
| normal | centered, 21 | -0.11 / +0.09 | 0.64 / 0.64 | 0.58 / 0.58 | 0.95 / 1.55 |
| normal | lagged, 21 | 0.00 / 0.00 | 0.64 / 0.64 | 0.58 / 0.58 | 1.25 / 1.25 |
| t5 | current date | -0.66 / +0.16 | 0.72 / 0.64 | 0.44 / 0.72 | 0.14 / 2.37 |
| t5 | centered, 21 | -0.09 / +0.06 | 0.68 / 0.62 | 0.52 / 0.63 | 0.84 / 1.66 |
| t3 | current date | -0.65 / +0.09 | 0.76 / 0.64 | 0.28 / 0.88 | 0.09 / 2.41 |
| t3 | centered, 21 | -0.08 / +0.03 | 0.71 / 0.62 | 0.41 / 0.75 | 0.65 / 1.85 |

Every rule that includes the current date breaks the identifying assumption; the lagged rule satisfies it but, in data without genuine volatility changes, also finds no difference between regimes. With normal shocks the regression of $u_2$ on $u_1$ is identical in both regimes; with fat tails it is not. These two facts drive the results below.

## 3.2 A general characterisation

**Proposition 1 (rotation).** Let the regime rule be any rule, possibly depending on past, current and future residuals, such that $(w_t, e_t)$ is jointly stationary and ergodic with finite second moments, the sample regime covariance matrices converge to their population counterparts (which requires that data-dependent thresholds converge and that the sorting statistic has no probability mass at the limiting threshold), and the effect of estimating the VAR coefficients on the classification is negligible. Here $C_r$ is the second-moment matrix of the shocks in regime $r$; it equals the conditional covariance matrix when the conditional mean of the shocks within each regime is zero, as for the symmetric distributions and squared-residual rules used in this paper. If the eigenvalues of $\Delta$ are distinct, the two-regime estimator converges in probability to $B_0 Q \Gamma$, where $Q$ is the orthogonal matrix of eigenvectors of $\Delta$ and $\Gamma$ is a positive diagonal matrix. The estimated variance ratios converge to $\lambda_j = (1 + (1-p) m_j)/(1 - p\, m_j)$, with $m_j$ the eigenvalues of $C_1 - C_0$. The estimator is consistent, up to sign, order and scale, if and only if $\Delta$ is diagonal. For two shocks, $Q$ is a rotation by an angle $\theta$, determined up to multiples of 90 degrees (a relabelling of the columns; we take $|\theta| \le 45$ degrees), with

$$\tan(2\theta) = \frac{2 \Delta_{12}}{\Delta_{11} - \Delta_{22}}. \qquad (8)$$

The proof (Appendix A.1) uses only $pC_1 + (1-p)C_0 = I$, which turns the generalised eigenvalue problem into the eigenvalue problem of the symmetric matrix $C_1 - C_0$. Equation (8) shows the two ingredients of the bias: the mechanical cross moment in the numerator and the difference between the two shocks' own contrasts in the denominator. A small cross moment produces a large rotation when the own contrasts are similar. The mechanism, that conditioning on an estimated regime makes the shocks correlated within regimes, was described by Lewis (2018); Proposition 1 gives the resulting limit in closed form. It is the counterpart, for rules that depend on current shocks, of Proposition 1 of Milunovich (2026). In six simulated designs with two million observations (eight cases: Student-t shocks with current-date and window rules, Markov-switching normal shocks with three variance ratios, GARCH shocks under a Rigobon-Sack type rule, and two three-shock systems with Student-t shocks; Appendix C), the estimate agreed with the prediction $B_0 Q$ of Proposition 1 to within 0.03 to 0.91 degrees in the column angle, while lying 1 to 59 degrees from the truth. The same script also reports a three-shock normal system in which two eigenvalues of $\Delta$ coincide, a case that Proposition 1 does not cover.

## 3.3 Normal shocks: Cholesky in disguise

**Proposition 2.** Suppose the residuals are independent over time and normally distributed, and the regime of each date is determined only by the values of the first residual $u_1$, for example by a centered or trailing rolling variance of $u_1$. If the variance of $u_1$ differs between the regimes, the two-regime estimator converges to the Cholesky factor with variable 1 ordered first, and the LR test of equal regime covariance matrices rejects with probability approaching one, although the data contain no heteroskedasticity.

*Proof.* Write the population regression $u_{2t} = b\,u_{1t} + v_t$. Under joint normality $v_t$ is independent of $u_{1t}$ and, by independence over time, of $u_1$ at all dates, hence of the regime. With $s_r^2$ the variance of $u_1$ in regime $r$ and $\sigma_v^2$ the variance of $v$, the regime covariance is

$$\Sigma_r = \begin{pmatrix} 1 & 0 \\ b & 1 \end{pmatrix} \begin{pmatrix} s_r^2 & 0 \\ 0 & \sigma_v^2 \end{pmatrix} \begin{pmatrix} 1 & b \\ 0 & 1 \end{pmatrix}. \qquad (9)$$

This has the form (3) with "shocks" $u_1$ and $v$, whose variance ratios differ ($s_0^2 \neq s_1^2$, $\sigma_v^2$ constant); by uniqueness it is the only solution, and it is lower triangular. Since $\Sigma_0 \neq \Sigma_1$, the LR test rejects in large samples. $\square$

The same argument applies to any number of variables: sorting on one linear combination $c'u_t$ makes $\Sigma_r = \Sigma + (a_r - 1)\Sigma c c' \Sigma / c'\Sigma c$, so exactly one "shock", proportional to $\Sigma c$, appears identified; sorting on a quadratic form $u_t' D u_t$ yields the factor $\Sigma^{1/2} V$, where $V$ contains the eigenvectors of $\Sigma^{1/2} D \Sigma^{1/2}$ (assumed to have distinct eigenvalues); for $D$ proportional to the identity its columns are the principal components of $\Sigma$. In the language of Proposition 1, the contrast is $\Delta \propto aa'$ with $a$ the loadings of the shocks on the sorting variable. Figure 1 illustrates the regression invariance. Cigna (2026) obtains a rank-one distortion of the same form from an omitted heteroskedastic variable; Proposition 2 shows that the regime rule alone produces it, and that the estimated direction is exactly the Cholesky column. It is consistent with a pattern in the simulations of Lewis (2021, online supplement, Table 20): with a one-period rule on the first residual and a median split, the mean estimate of the effect of the second shock on the first variable was -0.03 against a true value of about 0.3, close to the zero restriction of a recursive ordering with the sorting variable first. His design contains genuine Markov-switching volatility, so Proposition 2 does not apply exactly; the closeness to the recursive ordering is what it predicts when the mechanical part of the contrast dominates.

![Simulated normal data, regimes sorted on the current value of the first residual (median split). (a) The regression of u2 on u1 has the same slope in both regimes. (b) The true shocks are correlated within each regime.](figures/fig1_regression_invariance.png)

## 3.4 Fat-tailed shocks: the rate of the rescue

When a sum of independent heavy-tailed variables is very large, one term is usually very large (Nagaev, 1979). Dates with extreme $|u_1|$ are then mostly "clean" dates on which one shock alone was large, which is what valid identification needs.

Consider two independent shocks with unit variance and symmetric densities $f_i$ that are regularly varying with the common index $-(\alpha + 1)$, $\alpha > 2$, with tail probabilities $\bar F_i(y) = P(|e_i| > y)$ and $\bar F_2(y)/\bar F_1(y) \to c > 0$. The turbulent regime is $\{|u_{1t}| > x\}$ with $u_1 = a_1 e_1 + a_2 e_2$, $a_1, a_2 > 0$. Let $l_1 = a_1^\alpha$, $l_2 = c\, a_2^\alpha$ and $w_i = l_i/(l_1 + l_2)$, the limiting probability that shock $i$ caused the exceedance.

**Proposition 3 (fat-tail rate).** If $w_1/a_1^2 \neq w_2/a_2^2$, then as $x \to \infty$

$$x^2\, \theta(x) \to K_0 = \frac{(\alpha - 2)\left[ (a_2/a_1)\, w_1 + (a_1/a_2)\, w_2 \right]}{w_1/a_1^2 - w_2/a_2^2}, \qquad (10)$$

and since the turbulent share satisfies $p(x) \sim \bar F_1(x/a_1) + \bar F_2(x/a_2)$, the rotation $\theta$ is proportional to $p^{2/\alpha}$ up to a slowly varying factor.

The proof (Appendix A.2) splits the sample space into dates on which one or the other shock is small, using the uniform convergence theorem and Karamata's theorem (Bingham, Goldie and Teugels, 1987). Three remarks matter in practice. First, the rescue is slow (Table 2, Figure 2): with $t_4$ shocks and the top 5 percent of dates turbulent, the rotation is still 14.8 degrees against 26.6 for the Cholesky ordering, and a median split stays close to Cholesky at every tail index. Second, the rescue fails when the shocks contribute equally to the sorting variable: with identical distributions and $a_1 = a_2$, symmetry gives $\Delta_{11} = \Delta_{22}$ and the estimate is the Cholesky ordering at every threshold in population. Third, $K_0$ is negative if and only if $c > (a_1/a_2)^{\alpha - 2}$, that is, when the tail of the shock with the smaller loading is heavy enough relative to its loading; the rotation is then negative at sufficiently strict thresholds, and changes sign if it is positive at moderate ones. Fourth, the proposition is a population result: in a sample of size $n$ the turbulent regime contains about $np$ dates, so very strict thresholds are noisy. The values in Table 2 are exact, computed by one-dimensional integration with closed-form partial moments of the t distribution; the ratio $\theta x^2/K_0$ approaches one in all 27 designs checked, which combine symmetric Student-t and symmetric (double) Lomax shocks with a common tail index, and local slopes of $\log\theta$ on $\log p$ approach $2/\alpha$ (0.21, 0.34, 0.50, 0.67, 0.79 against 0.20, 0.33, 0.50, 0.67, 0.80).

Table: Exact rotation angle away from the truth (degrees), current-date rule, top share p of dates by |u1|, Student-t shocks, loadings (1, 0.5).

| Tail index | p = 0.5 | p = 0.15 | p = 0.05 | p = 0.01 | p = 0.001 | p = 0.0001 |
|---|---|---|---|---|---|---|
| Normal | 26.57 | 26.57 | 26.57 | 26.57 | 26.57 | 26.57 |
| 10 | 25.98 | 23.79 | 21.26 | 17.18 | 11.56 | 7.18 |
| 6 | 25.63 | 22.10 | 18.09 | 12.17 | 5.84 | 2.55 |
| 4 | 25.24 | 20.24 | 14.84 | 8.00 | 2.67 | 0.81 |
| 3 | 24.89 | 18.63 | 12.28 | 5.44 | 1.35 | 0.30 |
| 2.5 | 24.63 | 17.49 | 10.64 | 4.10 | 0.82 | 0.15 |

![Exact rotation angle away from the truth as the turbulent regime becomes more extreme, by tail index.](figures/fig2_fat_tail_rotation.png)

The rescue comes from the tails, not from the timing of volatility: it also occurs in date-shuffled data. A researcher who uses data-chosen regimes with fat-tailed data is partly doing a crude form of ICA.

## 3.5 Rolling windows

When a window average is large because of one extreme observation, that observation falls on the date being classified only with probability $1/K$. At a fixed turbulent share the effective threshold on the current date is therefore higher by about $K^{1/\alpha}$, which suggests a rotation smaller by about $K^{-2/\alpha}$. This is a heuristic; semi-exact calculations (Section 5.2) confirm it within about ten percent at strict thresholds, but at practical thresholds windows help much less (a 21-date window with a median split and $t_4$ shocks leaves 15.5 degrees). With normal shocks Proposition 2 applies to every window containing the current date.

## 3.6 Genuine heteroskedasticity: a tug of war

Suppose an exogenous state changes the variance of one shock, and the regimes are sorted on variable 1 with the current-date rule $|u_{1t}| > x$. With normal shocks, conditioning on the state $s$ (shock covariance $D_s$, probability $\pi_s$, $\sigma_s^2 = a'D_s a$, $c_s = x/\sigma_s$),

$$\Delta = \underbrace{\sum_s \pi_s (P_s - p) D_s}_{\text{genuine (diagonal)}} \; + \; \underbrace{\sum_s \pi_s \, 2 c_s \phi(c_s) \frac{D_s a a' D_s}{\sigma_s^2}}_{\text{mechanical}}, \qquad (11)$$

where $P_s$ is the probability of being classified turbulent in state $s$ (Appendix A.3). The genuine part is diagonal and enters (8) only through the denominator. If the volatile shock dominates the sorting variable, its genuine contrast has the same sign as the mechanical difference and the rotation shrinks. If the other shock is volatile, the two parts pull in opposite directions; when they are of similar size the denominator is near zero and the estimate approaches the worst mixture, 45 degrees. Equation (11) is exact for the current-date rule. For window rules the contrast was computed by simulation with two million dates (a two-state Markov chain with expected duration 20, the volatile shock scaled to unit average variance; Appendix C), and the same two parts appear. Figure 3 shows the resulting rotation for a 21-date centered window: when the volatile shock is the minor one, the rotation rises from 26.4 degrees to 41.8 at a variance ratio of 4, worse than Cholesky, and is still 22.3 at a ratio of 32; when it is the dominant one, it falls to 6.0 at a ratio of 4. With lagged windows the population rotation is essentially zero. A natural reading, that the bias is proportional to the mechanical share of the contrast, is therefore wrong in general.

![Population rotation angle away from the truth (simulated with two million dates) when one shock is genuinely heteroskedastic and regimes are sorted on variable 1 with a 21-date centered window. Zero is the truth, 26.6 degrees Cholesky, 45 degrees the worst mixture.](figures/fig3_tug_of_war.png)

## 3.7 Many regimes, the four-regime rule and a bias formula

**Proposition 4 (many regimes).** With $R$ regimes, shares $p_r$ and $C_r = E(e_te_t' \mid r)$, suppose the regime covariance matrices converge as in Proposition 1 and the criterion below has a unique minimiser up to order, sign and scale. Then the QML estimator converges to $B_0 W^{-1}$, where $W$ is that minimiser of

$$J(W) = \sum_r p_r \frac{1}{2} \sum_i \log\left( w_i' C_r w_i \right) - \log|\det W|. \qquad (12)$$

If the $C_r$ are jointly diagonalisable, $C_r = G L_r G'$ with distinct variance paths, then $W = G^{-1}$ up to order, sign and scale (Pham and Cardoso, 2001; Lanne, Lutkepohl and Maciejowska, 2010); in particular the estimator is consistent if all $C_r$ are diagonal. For $R = 2$ this reduces to Proposition 1. With data-chosen regimes and $R > 2$ the $C_r$ are in general not jointly diagonalisable; the existence and uniqueness of the minimiser are then not established here, and the limit is computed numerically with several starting values (Appendix C).

Two consequences describe common rules. A one-variable rule with normal shocks gives the Cholesky ordering for any number of regimes. The four-regime rule of Rigobon and Sack compares each rolling variance with its own mean and standard deviation, so it is invariant to rescaling and treats the standardised residuals symmetrically. With normal shocks and no genuine heteroskedasticity, exchanging the variables exchanges the regime labels, so, if the minimiser of (12) is unique, the estimate must have equal standardised coefficients $c$. When the regime contrasts are small, the estimate must also approximately reproduce the residual correlation $\rho = 2c/(1+c^2)$, so $c \approx \tan(\frac12 \arcsin \rho) \approx \rho/2$: approximately the symmetric square root of the correlation matrix. This is an approximation, not an exact result; Table 6 shows how close it is. The rule cannot favour an ordering; its artifact is that each variable appears to own one shock with coefficients determined only by $\rho$.

**Proposition 5 (first-order bias).** Write $C_r = D_r + E_r$ with diagonal part $D_r$ (elements $d_{ri}$) and off-diagonal part $E_r$. For small $E_r$ the minimiser of (12) is $W = I + \Omega$ with, for each pair $(i,j)$,

$$\begin{pmatrix} \kappa_{ij} & 1 \\ 1 & \kappa_{ji} \end{pmatrix} \begin{pmatrix} \Omega_{ij} \\ \Omega_{ji} \end{pmatrix} = - \begin{pmatrix} m_{ij} \\ m_{ji} \end{pmatrix}, \qquad m_{ij} = \sum_r p_r \frac{E_r[i,j]}{d_{ri}}. \qquad (13)$$

The determinant is the strength $S$ in (7), and the solution is $\Omega_{ij} = -(\kappa_{ji} m_{ij} - m_{ji})/S$: to first order the bias is a combination of the mechanical cross moments divided by the strength of identification. When two shocks nearly share a variance path, a small cross moment therefore produces a large bias. The expansion requires the cross moments to be small relative to $S$; as $S$ approaches zero, (13) grows without bound while the exact rotation stays bounded, so the formula shows the direction of the effect but overstates its size when identification is very weak. In population designs with both shocks volatile (four-regime rule, column angle; Appendix C), (13) gave 9.02, 7.20 and 6.19 degrees against exact values of 8.90, 7.13 and 6.15 at variance ratios 4, 8 and 16. These exact values come from one simulation of two million dates; Table 7 reports 9.1 and 6.1 degrees for the same design from an independent simulation, which indicates the size of the simulation error.

**Summary.** A data-chosen regime rule returns the orthogonalisation the rule implies, to the extent that genuine heteroskedasticity and fat tails do not pull the estimate back: one-variable rules imply a recursive ordering, symmetric two-variable rules approximately the symmetric square root, and rules based on a quadratic form of the residuals the factor given in Section 3.3. The damage depends on the mechanical share of the contrast and on the distance between the truth and the artifact.

# 4. Diagnostics

**Shuffle placebo.** Randomly permute the dates of the residual matrix (both residuals together), reapply the regime rule and record the variance ratio of the sorting variable. Permutation destroys volatility clustering but keeps the marginal distributions, including fat tails, so any contrast found in shuffled data is produced by the rule. The mechanical share is $(\tilde\lambda - 1)/(\lambda - 1)$, where $\lambda$ is the actual variance ratio and $\tilde\lambda$ the median of the shuffled ratios over permutations; the share of permutations whose contrast reaches the actual one gives a permutation p-value. The share is a descriptive ratio, not an estimate of a population fraction, and it exceeds one when the shuffled data produce more contrast than the actual data. It concerns the variance contrast of the sorting variable, that is, whether the rule finds genuine volatility timing; it does not measure the off-diagonal cross moment that rotates the estimate, and it has little power when the genuinely volatile shock is not the one that dominates the sorting variable (Section 5.5). Comparing estimated coefficients in actual and shuffled data, on the other hand, is not informative under fat tails (Section 5.5). A rule that removes the mechanical cross moment, rather than measuring it, is introduced in Section 7.

**Centered versus lagged windows.** A lagged window cannot select on the current shock, so it removes the mechanical part of the contrast at the cost of detecting volatility episodes late. A large difference between the two estimates signals that the rule drives the result.

**Strength.** Estimating (7) with lagged regimes indicates how strongly a given mechanical cross moment is amplified (Proposition 5).


# 5. Monte Carlo evidence

All experiments use the design of Section 2.5 with fixed seeds, and the residuals are simulated directly as $u_t = B_0 e_t$, without estimating a VAR. The scripts for Tables 1, 3 and 6, the first block of Table 7, Section 5.5 and Figure 1 are in the replication folder of the repository; the remaining results come from the research archive, and Appendix C lists the script behind each result.

## 5.1 Data Without Genuine Heteroskedasticity

The first experiment asks what each regime rule returns when the shocks are independent over time and have constant variance, so that there is no genuine heteroskedasticity to find. A correct method should then either report that the shocks are not identified or, if the shocks are fat-tailed, identify them from their tails. The regimes were sorted on the first residual with a median split, using the current-date rule, a 21-date centered window and a 21-date lagged window. For each cell, 2,000 samples of 300 observations and 1,200 samples of 3,000 observations were generated. Table 3 reports the median column angle to the truth with the 90th percentile in brackets, the median angle to the Cholesky ordering with variable 1 first, the rejection rate of the LR test of equal regime covariance matrices, and, for comparison, the median angle to the truth of ICA, which does not use regimes. Monte Carlo standard errors, obtained by resampling the simulated samples, are at most about 1 degree for the medians and 1.7 degrees for the 90th percentiles.

Table: Data without genuine heteroskedasticity: two-regime estimator by rule, shock distribution and sample size (column angle; truth to Cholesky: 26.6 degrees)

| Shocks | Rule | n | Angle to truth, median [90%] | Angle to Cholesky, median | LR test rejects | ICA, angle to truth |
|---|---|---|---|---|---|---|
| normal | current date | 300 | 26.6 [30.5] | 2.4 | 1.00 | 23.7 |
| normal | centered | 300 | 25.8 [53.8] | 14.4 | 0.66 | 23.7 |
| normal | lagged | 300 | 23.8 [57.2] | 28.6 | 0.06 | 23.7 |
| normal | current date | 3,000 | 26.5 [27.7] | 0.7 | 1.00 | 23.3 |
| normal | centered | 3,000 | 26.3 [34.7] | 4.1 | 1.00 | 23.3 |
| normal | lagged | 3,000 | 21.7 [53.9] | 28.0 | 0.05 | 23.3 |
| t5 | current date | 300 | 25.1 [29.3] | 3.1 | 1.00 | 3.6 |
| t5 | centered | 300 | 15.5 [49.2] | 17.9 | 0.91 | 3.6 |
| t5 | lagged | 300 | 13.6 [48.5] | 27.3 | 0.29 | 3.6 |
| t5 | current date | 3,000 | 25.0 [26.3] | 1.6 | 1.00 | 1.1 |
| t5 | centered | 3,000 | 15.6 [23.9] | 11.1 | 1.00 | 1.1 |
| t5 | lagged | 3,000 | 12.5 [48.2] | 27.2 | 0.36 | 1.1 |
| t3 | current date | 300 | 24.3 [29.7] | 4.5 | 1.00 | 2.3 |
| t3 | centered | 300 | 9.9 [43.1] | 22.2 | 0.99 | 2.3 |
| t3 | lagged | 300 | 8.6 [40.8] | 27.1 | 0.63 | 2.3 |
| t3 | current date | 3,000 | 24.2 [26.0] | 2.7 | 1.00 | 0.7 |
| t3 | centered | 3,000 | 9.8 [24.3] | 17.5 | 1.00 | 0.7 |
| t3 | lagged | 3,000 | 5.6 [31.9] | 26.7 | 0.79 | 0.7 |

Four results stand out.

First, with normal shocks the current-date rule returns the Cholesky ordering almost exactly (2.4 and 0.7 degrees from it), and the LR test rejects equal regime covariances in every sample, as Proposition 2 predicts. The centered window gives the same answer more slowly: its median distance to the Cholesky ordering falls from 14.4 to 4.1 degrees as the sample grows, while the LR test rejects in 66 and 100 percent of samples. A researcher applying the usual test would conclude that the data contain strong heteroskedasticity and would report an estimate that is, in fact, a recursive ordering chosen by the sorting variable. The same pattern appears in the simulations of Lewis (2021) discussed in Section 3.3.

Second, the lagged rule behaves correctly with normal data. The LR test rejects in 6 and 5 percent of samples, close to the nominal level, which tells the researcher that the regimes carry no information. The estimate itself is then meaningless, as its very wide spread shows (90th percentiles of 57 and 54 degrees).

Third, with fat-tailed shocks the centered window moves the estimate toward the truth, in line with Section 3.4, but the remaining error is large: a median of about 16 degrees for $t_5$ shocks and 10 degrees for $t_3$ shocks, with long upper tails. A median split with the current-date rule helps hardly at all (24 to 25 degrees). The LR test is no guide here either. It assumes normality, and with fat tails it rejects too often even with lagged regimes that contain no heteroskedasticity (29 to 79 percent).

Fourth, ICA is far more accurate than the regime-based estimates of Table 3 whenever the shocks are fat-tailed, with median errors of 0.7 to 3.6 degrees. With normal shocks ICA fails, as it must, because a rotation of independent normal shocks is again a set of independent normal shocks. The comparison shows that the information the centered rule exploits in the fat-tailed designs is the non-normality of the shocks, which ICA uses much more efficiently.

## 5.2 Windows and Thresholds Under Fat Tails

The second experiment measures how much a rolling window and a stricter threshold reduce the rotation when the shocks are fat-tailed. To avoid simulation noise, the population values were computed semi-exactly. Conditional on the other $K-1$ dates of the window, a window rule is a current-date rule with a random threshold, so the exact integrals used for Table 2 were averaged over one million simulated draws of the rest of the window. Table 4 reports the rotation and compares the reduction at the strictest threshold with the rule of thumb $K^{-2/\alpha}$ of Section 3.5.

Table: Rotation angle away from the truth (degrees) for window rules of length K, Student-t shocks, population values

| Tail index | K | p = 0.5 | p = 0.15 | p = 0.05 | p = 0.01 | p = 0.001 | Ratio to K = 1 at p = 0.001 | Rule of thumb K^(-2/alpha) |
|---|---|---|---|---|---|---|---|---|
| 4 | 1 | 25.2 | 20.2 | 14.8 | 8.0 | 2.67 | 1.00 | 1.00 |
| 4 | 5 | 20.3 | 13.9 | 9.0 | 4.2 | 1.21 | 0.45 | 0.45 |
| 4 | 21 | 15.5 | 9.7 | 5.8 | 2.3 | 0.60 | 0.23 | 0.22 |
| 4 | 61 | 12.6 | 7.6 | 4.3 | 1.6 | 0.38 | 0.14 | 0.13 |
| 3 | 1 | 24.9 | 18.6 | 12.3 | 5.4 | 1.35 | 1.00 | 1.00 |
| 3 | 5 | 18.6 | 10.8 | 6.0 | 2.2 | 0.48 | 0.36 | 0.34 |
| 3 | 21 | 12.4 | 6.1 | 2.9 | 0.94 | 0.19 | 0.14 | 0.13 |
| 3 | 61 | 8.7 | 3.9 | 1.7 | 0.51 | 0.095 | 0.07 | 0.065 |

At strict thresholds the rule of thumb holds closely. At the thresholds used in practice, windows help much less: with $t_4$ shocks, a 21-date window and a median split, the rotation is still 15.5 degrees, more than half of the Cholesky error. In the column angle of Table 3, the population rotations for the 21-date window with a median split (15.5 degrees for $t_4$, 12.4 for $t_3$) correspond to 12.9 and 9.8 degrees, of the same order as the finite-sample medians of Table 3 for $t_5$ and $t_3$ shocks (15.6 and 9.8 degrees at 3,000 observations). An earlier simulation with very large samples confirmed the same pattern from the other side: with normal shocks the estimate stayed at the Cholesky ordering at every threshold and window.

## 5.3 Genuine Heteroskedasticity

Section 3.6 argued that genuine heteroskedasticity can make the estimate worse than the Cholesky ordering when the volatile shock is not the one that dominates the sorting variable. To check whether this is visible in samples of realistic size, normal shocks were simulated with a persistent volatility state (expected duration 20 periods) that changes the variance of one shock by the ratio shown; the volatile shock is scaled so that its average variance is one. The regimes were sorted on variable 1 with a 21-date window and a median split. Table 5 reports the median rotation over 300 samples, with the 90th percentile in brackets.

Table: Median rotation angle away from the truth (degrees) with genuine volatility changes; 90th percentile in brackets

| n | Volatile shock | Window | Ratio 1 | Ratio 2 | Ratio 4 | Ratio 8 | Ratio 32 |
|---|---|---|---|---|---|---|---|
| 3,000 | minor | centered | 27.2 [33.0] | 31.8 [39.2] | 39.8 [44.5] | 35.8 [44.2] | 23.4 [32.7] |
| 3,000 | minor | lagged | 22.4 [39.7] | 19.6 [39.8] | 10.3 [30.7] | 7.5 [20.9] | 4.3 [13.3] |
| 3,000 | dominant | centered | 27.2 [31.9] | 16.3 [20.7] | 6.7 [9.9] | 4.0 [6.0] | 2.7 [4.5] |
| 3,000 | dominant | lagged | 20.9 [40.7] | 9.5 [25.1] | 3.7 [8.8] | 2.9 [6.7] | 2.4 [5.6] |
| 300 | minor | centered | 30.1 [42.0] | 29.9 [43.4] | 31.1 [44.7] | 28.5 [44.0] | 23.5 [42.1] |
| 300 | minor | lagged | 23.6 [41.7] | 24.0 [42.3] | 16.9 [40.1] | 16.2 [38.9] | 14.8 [37.5] |
| 300 | dominant | centered | 26.0 [42.4] | 18.1 [35.2] | 8.2 [18.9] | 5.8 [13.6] | 4.7 [11.3] |
| 300 | dominant | lagged | 24.6 [41.1] | 20.6 [41.9] | 13.7 [32.9] | 10.5 [35.0] | 7.5 [23.5] |

With 3,000 observations, the tug of war of Section 3.6 is clearly visible when the volatile shock is the minor one: the median error of the centered estimate rises from 27 to 40 degrees before falling back to 23. With 300 observations the pattern is buried in sampling noise, but the centered estimate does not improve as long as the volatile shock is the minor one. The lagged window is unbiased but noisier. When the volatile shock dominates the sorting variable, the centered window is more accurate in small samples (8.2 against 13.7 degrees at n = 300 and a ratio of 4), because a window that contains the current date detects the volatility state more quickly. When the volatile shock is the minor one, the lagged window is better at every sample size. Since the researcher does not know which shock is volatile, neither window is safe on its own, which is why Section 4 recommends reporting both.

## 5.4 The Four-Regime Rule of Rigobon and Sack

Table 6 reports the four-regime rule of Rigobon and Sack (thirty-date rolling variance of each residual above its mean plus one standard deviation) applied to normal observations without heteroskedasticity, for three true structures, in six independent samples of two million observations each. The true structures are $u_1 = e_1 + b_{12} e_2$ and $u_2 = b_{21} e_1 + e_2$ with unit shock variances and $(b_{21}, b_{12}) = (0.40, -0.60)$, $(0.30, 0.50)$ and $(0.80, 0)$; the table reports them, and the estimates, as standardised coefficients, that is, in standard deviation units of the residuals.

Table: Four-regime rule without genuine heteroskedasticity: estimated standardised coefficients against the symmetric-root prediction (six samples of 2,000,000 observations; column angle)

| True structure (standardised coefficients) | Residual correlation | Prediction tan(0.5 arcsin rho) | Estimated coefficients, mean | Angle to symmetric root, mean (range), degrees | Angle to truth, mean (degrees) |
|---|---|---|---|---|---|
| +0.43 / -0.55 | -0.159 | -0.080 | -0.078 / -0.080 | 0.17 (0.09-0.31) | 26.0 |
| +0.32 / +0.47 | +0.686 | +0.397 | +0.391 / +0.396 | 0.41 (0.22-0.64) | 3.6 |
| +0.62 / 0.00 (recursive) | +0.625 | +0.351 | +0.350 / +0.346 | 0.38 (0.15-0.72) | 15.1 |

In all three cases the two estimated coefficients are equal up to sampling error and close to the symmetric-root prediction of Section 3.7: the angle to the symmetric root averages 0.2 to 0.4 degrees and never exceeds 0.8 degrees, against 3.6 to 26 degrees to the truth. A truly recursive system is returned as a symmetric one. The estimate depends only on the residual correlation and carries no information about the structure.

Table 7 adds genuine volatility. In the first block the shocks follow independent GARCH(1,1) processes with unit unconditional variance (weak: ARCH parameter 0.05 and GARCH parameter 0.85; strong: 0.10 and 0.88), the sample size is 3,700 as in a daily application, and medians over 200 samples are reported; samples in which a regime contains fewer than ten dates (at most 10 of 200) are skipped. In the second block, normal shocks have persistent volatility states (independent two-state Markov chains with expected duration 40, each shock scaled to unit average variance), and population values computed from two million dates are reported. The true coefficients are +0.40 and -0.60.

Table: Four-regime rule with genuine volatility changes (true raw coefficients +0.40 / -0.60; column angle)

| Design | Window | Coefficients | Angle to truth (degrees) |
|---|---|---|---|
| i.i.d. t5, no volatility clustering | centered | +0.21 / -0.41 | 10.0 |
| weak GARCH, normal innovations | centered | +0.12 / -0.31 | 15.2 |
| weak GARCH, t5 innovations | centered | +0.30 / -0.50 | 5.3 |
| strong GARCH, normal innovations | centered | +0.35 / -0.55 | 2.7 |
| strong GARCH, t5 innovations | centered | +0.38 / -0.58 | 1.5 |
| strong GARCH, t5 innovations | lagged | +0.40 / -0.60 | 1.3 |
| both shocks volatile, variance ratio 4 (population) | centered | +0.23 / -0.42 | 9.1 |
| both shocks volatile, variance ratio 16 (population) | centered | +0.28 / -0.47 | 6.1 |
| both shocks volatile, variance ratio 4 (population) | lagged | +0.40 / -0.60 | 0.1 |

The four-regime rule shows no tug of war, because it sorts on both variables, but its bias levels off instead of vanishing as the genuine volatility grows. With both shocks volatile and a variance ratio of 16, the coefficients are still 22 to 30 percent too small in absolute value. In the typical setting of daily financial data, with strong volatility clustering and fat-tailed innovations, the bias is small (3 to 5 percent; about 8 to 13 percent with normal innovations). With weak clustering and normal innovations it is large. Lagged windows give the truth in all designs with genuine volatility.

## 5.5 The Shuffle Placebo

The variance-ratio part of the placebo was evaluated with normal shocks, a 21-date centered window, a median split and 99 permutations per sample (Appendix C). Without genuine heteroskedasticity it rejected at the 5 percent level in 4 to 5 percent of samples of 300, 1,000 and 3,000 observations, whereas the usual LR test, applied to the same samples, rejected equal regime covariances in 72 percent of these samples of 300 observations (66 percent in the 2,000 samples of Table 3, which differ only by simulation error) and in all samples of 1,000 or 3,000 observations. With genuine heteroskedasticity in the shock that dominates the sorting variable (a two-state Markov chain with expected duration 20), the placebo detected it in 58 percent of samples of 300 observations with a variance ratio of 4 and in 66 percent of samples of 3,000 observations with a variance ratio of 2. When the volatile shock was the minor one, the placebo had almost no power (4 and 10 percent), because the volatility of that shock barely changes the variance of the sorting variable. A rejection by the placebo is therefore evidence of genuine volatility timing, but the absence of a rejection does not show that the data contain none. When a single break date is chosen by maximising the LR statistic over the middle 70 percent of the sample and the maximum is compared with the usual chi-square critical value, the test rejected in 43 percent (normal shocks) and 84 percent ($t_5$ shocks) of samples of 300 observations although no break existed; critical values that account for the search are available (Andrews, 1993).

Comparing the estimated coefficients in actual and shuffled data, on the other hand, is not informative when the shocks are fat-tailed. In the calibrated designs of Section 5.6 the true coefficient was recovered, yet the actual estimate fell inside the 10 to 90 percent range of its shuffled counterparts in 65 to 77 percent of samples, close to the 80 percent expected if actual and shuffled estimates had the same distribution. The reason is the partial rescue of Section 3.4: with fat tails, the shuffled data identify the shocks through their tails. Agreement between actual and shuffled coefficients therefore only shows that the timing of volatility adds little information beyond the tails. It does not show that the estimate is biased.

## 5.6 A Design Calibrated to Daily Financial Data

To compare estimators in a realistic setting, a stochastic volatility design was calibrated to the daily US data of Section 6. The structure was $i = \beta s + \varepsilon$ and $s = \alpha i + \eta$ with $\beta = 0.010$ and $\alpha = -3$, with shock standard deviations close to those of the real residuals. The log-variance of each shock follows a first-order autoregression with persistence 0.98 and standard deviation 0.5 or 0.8, and the innovations of the two log-variances have correlation $\rho_v$, which measures how much the two shocks share their volatility. The innovations are Student-t with five degrees of freedom. With a log-volatility standard deviation of 0.8, the model reproduces the stock-variance contrast of the real data (4.1 to 4.3 actual against 2.5 to 2.6 after shuffling; real data 3.9 to 4.0 against 2.3 to 2.5), and values of $\rho_v$ between 0.3 and 0.5 reproduce the observed co-movement of the two volatilities. The four-regime rule with QML was applied with centered and lagged windows. Table 8 reports results for samples of 3,000 days.

Table: Estimators in the calibrated daily design (true beta = 0.0100; 200 samples per cell)

| Log-vol s.d. | rho_v | Strength | Centered QML, median | Lagged QML, median | ICA, median | RMSE x 1000: centered / lagged / ICA |
|---|---|---|---|---|---|---|
| 0.5 | 0.00 | 0.30 | 0.0087 | 0.0104 | 0.0099 | 2.44 / 4.91 / 1.37 |
| 0.5 | 0.50 | 0.18 | 0.0082 | 0.0098 | 0.0098 | 3.32 / 11.94 / 1.49 |
| 0.5 | 0.85 | 0.11 | 0.0072 | 0.0086 | 0.0098 | 4.97 / 20.68 / 1.92 |
| 0.8 | 0.00 | 0.61 | 0.0091 | 0.0099 | 0.0100 | 1.81 / 2.58 / 1.10 |
| 0.8 | 0.50 | 0.28 | 0.0090 | 0.0107 | 0.0101 | 2.81 / 5.27 / 1.45 |
| 0.8 | 0.85 | 0.12 | 0.0082 | 0.0091 | 0.0100 | 4.51 / 16.07 / 1.86 |

Three results stand out. First, as the volatility becomes shared between the shocks, the identification strength (7) falls and the bias of the centered estimator grows, from 9 to 18 percent in the calibrated case. When two shocks have similar volatility paths, the regimes separate them only weakly, so the same mechanical correlation moves the estimate further. In very long samples with fully shared volatility, the centered bias reached 37 percent. Second, at the degree of shared volatility found in the real data the bias is only about 10 percent. Third, ICA is the most accurate of the three estimators in every cell, with an RMSE about half that of the centered estimator and far below that of the lagged estimator, which is unbiased but very noisy when the volatility is shared.

## 5.7 Monthly Sample Sizes

Monthly macroeconomic applications have much smaller samples. Table 9 reports results for samples of 300 months, two-regime rules based on a 12-month rolling variance with a median split, stochastic volatility with persistence 0.95, and $t_5$ innovations. Two structures were used: a near-recursive one, similar to the exchange rate and inflation residuals of Section 6, with $u_1 = e_1 + 0.05 e_2$ and $u_2 = 0.15 e_1 + e_2$, and a strongly simultaneous one with $u_1 = e_1 + 0.4 e_2$ and $u_2 = 0.3 e_1 + e_2$. The innovations of the two log-volatilities have correlation 0.5.

Table: Monthly-size samples (n = 300; 300 samples per cell): median angle to the truth (degrees)

| Structure | Volatility | Strength | Centered | Lagged | ICA |
|---|---|---|---|---|---|
| near-recursive | strong (s.d. 0.8) | 0.07 | 6.3 | 14.0 | 4.5 |
| near-recursive | weak (s.d. 0.4) | 0.04 | 7.3 | 17.7 | 4.7 |
| near-recursive | none | 0.03 | 6.9 | 18.2 | 4.6 |
| simultaneous | strong (s.d. 0.8) | 0.05 | 8.9 | 11.3 | 3.5 |
| simultaneous | weak (s.d. 0.4) | 0.04 | 11.6 | 13.2 | 3.6 |
| simultaneous | none | 0.03 | 13.5 | 15.9 | 3.8 |

At this sample size the estimated identification strength is very low (0.03 to 0.07), so the regimes contain little information; the estimate is biased upward in samples of this size, since it is 0.03 even in the designs without volatility, where the population value is zero. The lagged estimator, although unbiased in large samples, is the least accurate. ICA is the most accurate of the three estimators in every cell, by a factor of two to four in angle. When the true structure is near-recursive, the error of the centered estimator is bounded (six to seven degrees), because the artifact of the rule, the Cholesky ordering, lies close to the truth.

## 5.8 Summary

The simulations confirm the explanations of Section 3 and give four practical lessons. First, with normal or nearly normal data, data-chosen regimes reproduce the artifact of the rule, and the usual LR test does not reveal it. Second, with fat-tailed data the bias is smaller and decreases with the length of the window and the strictness of the threshold, but the decrease is slow at the settings used in practice. Third, genuine volatility changes help only when they affect the shock that dominates the sorting variable; otherwise they can make the estimate worse. Fourth, in every design with fat-tailed shocks, ICA was more accurate than the estimators based on data-chosen regimes (a Markov-switching likelihood is added in Section 7.3), and lagged windows, although unbiased, were too noisy in small samples to be a reliable alternative.

# 6. Applications


This section applies the analysis and the diagnostics to real data. Section 6.1 examines the regime moments published by Rigobon and Sack (2003). Section 6.2 re-estimates their model on publicly available daily data. Section 6.3 studies a monthly panel of 25 emerging market economies. Section 6.4 discusses the results.

## 6.1 Rigobon and Sack (2003): The Published Regime Moments

Rigobon and Sack (2003) estimate the reaction of the three-month Treasury bill rate to the S&P 500 index with daily data from March 1985 to December 1999 (2,733 observations in their working paper). The reduced form contains five lags of both variables, a constant and surprises in macroeconomic announcements. The regimes are defined by the thirty-day rolling variance of each residual, as described in Section 2.3. Table 10 reproduces the regime covariance matrices reported in Table 3 of their working paper (NBER Working Paper 8350), together with the variance ratios and correlations implied by them.

Table: Regime moments reported by Rigobon and Sack (2003), percentage points

| Regime | Share | Variance of rate residual | Variance of stock residual | Covariance | Correlation | Variance ratio, rate | Variance ratio, stocks |
|---|---|---|---|---|---|---|---|
| 1 both low | 0.902 | 0.00226 | 0.5238 | -0.00262 | -0.08 | 1.0 | 1.0 |
| 2 stocks high | 0.031 | 0.00374 | 2.4732 | 0.02757 | +0.29 | 1.7 | 4.7 |
| 3 both high | 0.026 | 0.02326 | 4.5422 | 0.03907 | +0.12 | 10.3 | 8.7 |
| 4 rate high | 0.041 | 0.01059 | 0.4659 | -0.02462 | -0.35 | 4.7 | 0.9 |

These moments allow a first check against the analysis of Section 3. If the four-regime rule had found no genuine heteroskedasticity, Section 3.7 and simulations with the same rule and no volatility states (Appendix C) imply variance ratios of about 1.5, a tranquil-regime share of about 0.71 to 0.75, correlations of the same sign in every regime, and a slightly negative estimate of the policy response (between -0.003 and -0.006). The published moments look very different: the variance ratios range from 4.7 to 10.3, the tranquil share is 0.90, and the correlation changes sign from +0.29 when stock shocks dominate to -0.35 when rate shocks dominate. This sign pattern is what a simultaneous system produces when the policy rate responds positively to stocks and stocks respond negatively to the rate. The positive policy response found by Rigobon and Sack is therefore not an artifact of the regime rule.

A calibrated simulation was used to estimate the size of the remaining bias. Persistent volatility states were chosen so that the regime rule reproduces the shares and variance ratios of Table 10 (simulated shares 0.905, 0.029, 0.031 and 0.035; stock variance ratios 5.0 and 8.3; rate variance ratios 9.6 and 4.9). With a true policy response of 0.0200, the estimator of Rigobon and Sack converged to 0.0187 to 0.0193 with a centered window, 0.0174 to 0.0184 with a trailing window, and 0.0200 to 0.0204 with a lagged window. At their sample size, the median estimate with a centered window was 9 to 16 percent below the truth. This attenuation is small compared with their bootstrap standard deviation of 0.0058. However, the bias was much larger when the volatility episodes were shorter than the window (a 45 percent loss with a trailing window) or when the genuine volatility changes were weak (a loss of 70 to 85 percent).

Two further observations come from the published tables. First, applying the quadratic equation of Rigobon and Sack to the moments of Table 10 gives a policy response of 0.0161 for regimes 1, 2 and 3, 0.0167 for regimes 1, 2 and 4, and 0.0221 for regimes 1, 3 and 4, while their paper reports 0.0214, 0.0211 and 0.0273: all three published values are about 0.005 higher. Rounding in Table 10 cannot explain differences of this size. The reported value equals the mean of their bootstrap distribution, and the appendix that derives their formula could not be read reliably, so the source of the gap remains open. Second, their own robustness checks move in the direction expected from Section 3. The estimate is 0.0095 with a threshold of half a standard deviation, 0.0214 with one standard deviation and 0.0318 with two. A looser threshold admits more ordinary dates into the high-variance regimes, which raises the mechanical part of the contrast and pulls the estimate toward the artifact. In the calibrated model, however, a rise as large as the published one between the thresholds of 0.5 and 2 standard deviations occurred by chance in 9 to 21 percent of samples across the calibrated designs, so this evidence is suggestive rather than conclusive.

## 6.2 Re-estimation With Daily Data

### 6.2.1 Data

The raw data of Rigobon and Sack are not publicly available. The replication file of Ehrmann, Fratzscher and Rigobon (2011), available from the Journal of Applied Econometrics data archive under a Creative Commons licence, contains daily series of a US three-month interest rate and the S&P 500 index, together with 29 series of macroeconomic news surprises. The file has no column labels, so the role of each column was inferred from its values (for example, the S&P 500 closes at 911.29 on 13 November 2008, the known value). The interest rate change is measured in percentage points and the stock return as 100 times the log change. The sample period of Rigobon and Sack contains 3,751 trading days in this file, compared with 2,733 observations in their paper, so the data set is similar but not identical to theirs.

The reduced form follows Rigobon and Sack: five lags of both variables, a constant and the news surprises. The residual standard deviations are 5.8 basis points and 1.01 percent, and their correlation is +0.02. With the regime rule of Rigobon and Sack and a centered window, the regime shares are 0.918, 0.014, 0.020 and 0.048, close to the published 0.902, 0.031, 0.026 and 0.041, and the rate variances are close to those of Table 10. The stock variances in the high regimes are considerably larger, because this sample contains the stock market crash of October 1987.

### 6.2.2 Estimates

Table 11 reports the policy response for different windows, thresholds and samples, using the estimator of Rigobon and Sack (regimes 1, 2 and 3).

Table: Estimated policy response beta at thresholds of 0.5 / 1 / 2 standard deviations ("n.a.": a regime is empty)

| Sample | Centered window | Trailing window | Lagged window |
|---|---|---|---|
| 1985:3-1999:12 | 0.011 / 0.013 / n.a. | 0.008 / 0.008 / n.a. | 0.026 / 0.025 / n.a. |
| Same, without October-December 1987 | 0.009 / 0.005 / 0.008 | 0.007 / 0.011 / 0.011 | 0.008 / 0.015 / 0.015 |
| 1988-1999 | 0.006 / 0.006 / 0.012 | 0.006 / 0.012 / 0.013 | 0.007 / 0.014 / 0.015 |
| 2000-2008:11 (out of sample) | 0.005 / 0.007 / 0.009 | 0.001 / 0.005 / 0.009 | 0.003 / 0.004 / 0.011 |

The sign of the response is positive in every specification, which confirms the qualitative conclusion of Rigobon and Sack. Its size, however, varies considerably. At their threshold of one standard deviation the estimate ranges from 0.005 to 0.025 in their sample period (0.004 to 0.007 in 2000 to 2008), against the published 0.021. The published value is reached only with a lagged window on the sample that includes the 1987 crash. Removing only 19 and 20 October 1987 reduces that estimate from 0.025 to 0.016, an example of the influence of single dates discussed in Appendix B. The estimate tends to increase with the threshold, as in the published robustness table, although not uniformly. Without the news-surprise controls the centered estimate is 0.011 instead of 0.013.

![Estimated policy response to the stock market across specifications. The diamond marks the published estimate of Rigobon and Sack (2003).](figures/fig4_rigobon_sack_specifications.png)

### 6.2.3 Uncertainty and the Shuffle Placebo

Table 12 reports a stationary block bootstrap (mean block length 60 days, 300 draws) in which the regimes are recomputed in every draw, so that the uncertainty of the regime classification is included.

Table: Block bootstrap of beta at a threshold of one standard deviation: median [10th, 90th percentile]

| Sample | Centered | Lagged | Lagged minus centered | Share of draws with lagged > centered |
|---|---|---|---|---|
| 1985:3-1999:12 | 0.007 [0.001, 0.016] | 0.022 [0.003, 0.037] | +0.012 [-0.004, +0.028] | 0.84 |
| Without October-December 1987 | 0.007 [0.001, 0.011] | 0.013 [0.004, 0.023] | +0.006 [-0.001, +0.015] | 0.86 |
| 1988-1999 | 0.007 [0.001, 0.012] | 0.010 [0.002, 0.020] | +0.004 [-0.002, +0.011] | 0.83 |
| 2000-2008:11 | 0.006 [0.003, 0.010] | 0.005 [-0.012, 0.012] | -0.001 [-0.016, +0.007] | 0.37 |

Before 2000, the lagged estimate exceeds the centered one in 83 to 86 percent of the draws, as the attenuation argument predicts, but the 10 to 90 percent intervals of the difference contain zero. The pattern is absent in 2000 to 2008. The 10 to 90 percent intervals for the lagged window (widths 0.018 to 0.034) are wider than the range of 0.015 implied, under normality, by the bootstrap standard deviation of 0.0058 reported by Rigobon and Sack, whose bootstrap keeps the regimes fixed; those for the centered window (0.007 to 0.015) are not. The bootstrap medians also differ from the point estimates of Table 11 (for example 0.007 against 0.013 for the centered estimate in the full sample), a sign that the distribution of the estimator is far from normal. The validity of a block bootstrap for this non-smooth estimator with heavy-tailed data is not established, so the intervals are indicative.

The shuffle placebo gives a clearer picture of the regime contrast. Without October to December 1987, the actual variance ratios of the four series of high-variance regimes are between 2.9 and 6.0, while the rule produces ratios of 2.2 to 2.5 in shuffled data. Computed series by series, the mechanical share is between 0.25 and 0.50 with a centered window and between 0.24 and 0.68 with a trailing window, so between about a quarter and two thirds of the measured contrast is mechanical. With the crash included, the stock-variance contrast of the regime in which both variances are high is entirely mechanical (18.1 in the actual data against 18.7 in shuffled data), because it is dominated by one extreme day. In 2000 to 2008 the actual contrasts are far above the mechanical ones.

### 6.2.4 Shared Volatility, Identification Strength and a Regime-Free Benchmark

The volatilities of the two residuals move together: the correlation of the logarithms of their thirty-day rolling variances is between 0.31 and 0.52 depending on the period, and the share of days on which both are high is 2 to 10 times larger than it would be under independence. By the lemma of Milunovich (2026), shared volatility weakens identification, and the simulations of Section 5.6 show that it increases the bias. The identification strength measured with lagged regimes is 0.38 to 0.49 in the samples without the crash. Taken at face value, in the calibrated design of Section 5.6 this level corresponds to a bias of the centered estimator of about ten percent; since the estimated strength is biased upward in small samples (Section 5.7) and no standard error is available for it, the comparison is only indicative.

Table 13 compares the four-regime QML estimator with the regime-free ICA estimator.

Table: QML and ICA estimates of beta (threshold of one standard deviation where relevant)

| Sample | QML centered | QML lagged | ICA | ICA, bootstrap [10th, 90th] |
|---|---|---|---|---|
| 1985:3-1999:12 | 0.0078 | 0.0360 | 0.0128 | [0.002, 0.019] |
| Without October-December 1987 | 0.0030 | 0.0073 | 0.0040 | [0.001, 0.008] |
| 1988-1999 | 0.0046 | 0.0075 | 0.0050 | [0.002, 0.008] |
| 2000-2008:11 | 0.0038 | 0.0049 | 0.0021 | [0.000, 0.004] |

Without the crash, the centered QML and ICA estimates agree on values between 0.003 and 0.005, about a quarter of the published estimate. ICA assumes independent shocks, which shared volatility violates, so this agreement is indicative rather than conclusive. In the calibrated simulations of Section 5.6, however, ICA was the most accurate estimator.

## 6.3 A Monthly Panel of Emerging Market Economies

### 6.3.1 Data and Specification

The second application uses monthly data on the exchange rate against the US dollar and the consumer price index for 25 emerging market economies from 2000 to 2025, about 298 months per country, obtained from public World Bank sources. The variables are the monthly log changes of the exchange rate and of the price index, adjusted for seasonality by removing monthly means. A bivariate VAR is estimated for each country, with the lag order chosen by the Bayesian information criterion. The regimes are defined by the twelve-month rolling variance of the exchange rate residual, with a median split, using a centered (thirteen-month) or a lagged (twelve-month) window. The quantity of economic interest is the exchange rate pass-through, the response of inflation per unit response of the exchange rate to an exchange rate shock.

### 6.3.2 Results

Table 14 summarises the results across countries, and Figure 5 shows the actual and shuffled variance contrasts country by country.

Table: Emerging market panel: medians over 25 countries

| Quantity | Value |
|---|---|
| Excess kurtosis of the residuals, exchange rate / inflation | 11.8 / 6.9 |
| Variance contrast, actual / shuffled | 4.10 / 3.29 |
| Mechanical share of the contrast | 1.02 (above 0.5 in 21 of 25 countries) |
| Identification strength, lagged / centered regimes | 0.19 / 0.57 |
| Angle to Cholesky (exchange rate first): centered / ICA (degrees) | 4.0 / 4.1 |
| Pass-through: centered / lagged / ICA | 0.043 / 0.002 / 0.025 |

![Variance contrast of the regime rule in the actual data against the contrast after shuffling the dates, by country. Points near the 45-degree line indicate that the rule finds no more contrast than in data without volatility clustering.](figures/fig5_em_panel_shuffle.png)

Four results emerge. First, the identification strength is low, with a median of 0.19 against 0.38 to 0.49 in the daily US data. Measured with centered regimes the strength appears larger (0.57), because the mechanical part of the contrast inflates it. Second, the regime contrast is almost entirely mechanical: in the median country the rule finds as much contrast in shuffled data as in the actual data, and the mechanical share exceeds one half in 21 of 25 countries. The median of the country-level shares (1.02) exceeds the share computed from the median contrasts ((3.29 - 1)/(4.10 - 1) = 0.74), because the share is a ratio that becomes large in countries with little actual contrast; a share above one means that the shuffled data produce more contrast than the actual data. Only a few countries, such as Ghana and Mozambique, show an actual contrast far above its shuffled value. A permutation test with donut regimes (Section 7.4), which tests the full regime contrast of the covariance matrix rather than the size of the variance ratios compared by the placebo, finds a significant contrast in 11 of the 25 countries; in the others, the heteroskedasticity-based estimate contains little information from the timing of volatility. Third, the centered estimate is 4.0 degrees from the Cholesky ordering with the exchange rate first, which is the artifact of a rule that sorts on the exchange rate (Section 3.3), but the regime-free ICA estimate is equally close to that ordering (4.1 degrees). Because the residuals of the two variables are only weakly correlated, the two Cholesky orderings lie close to each other. This does not by itself bound the distance to the truth: a structure such as $u_1 = e_1 + e_2$, $u_2 = -e_1 + e_2$ has uncorrelated residuals and lies 45 degrees from both orderings. The evidence that the truth is near the artifact is the agreement with ICA, which does not use the regimes but can be moved by single extreme dates (Appendix B). Fourth, the pass-through, a ratio of two small impact coefficients, remains sensitive to small rotations: the medians range from 0.002 to 0.043 across estimators.

The residuals are strongly fat-tailed, which is why ICA performs well in this panel. The simulations of Section 5.7 confirm that at this sample size ICA is more accurate than the regime-based estimators considered there.

## 6.4 Discussion

The two applications show the mechanism of the paper at work in real data, with different consequences. In daily US data, between about a quarter and two thirds of the regime contrast is mechanical, the bias implied by the identification strength in the calibrated simulations is roughly ten percent, and the main threats to the estimate of Rigobon and Sack are the influence of a few extreme days and the choice of estimator. In the monthly emerging market panel, almost the entire contrast is mechanical, and the regime-based estimates are close to the regime-free ICA estimates on average, which suggests that the harm to the estimated structure is limited, provided ICA is close to the truth. Country by country, however, the centered and donut windows disagree in sign in several countries (Section 7.4). These findings support the conclusion of Section 3 that the damage done by data-chosen regimes depends on two factors: the mechanical share of the contrast and the distance between the truth and the artifact. The case in which both factors are large, near-normal data with strongly correlated residuals, is expected from Section 3 to be the most harmful. Such an application was not examined in this paper and is left for future work.

# 7. The donut window: a consistent data-chosen rule

## 7.1 Where the bias comes from, and how to remove it

Every rule whose window contains the classified date uses $u_{1t}^2$. With $u_{1t} = a_1 e_{1t} + a_2 e_{2t}$,

$$u_{1t}^2 = a_1^2 e_{1t}^2 + a_2^2 e_{2t}^2 + 2 a_1 a_2 |e_{1t}|\,|e_{2t}|\, s_{1t} s_{2t}, \qquad (14)$$

where $s_{it}$ is the sign of $e_{it}$. Only the last term depends on whether the two shocks have the same sign, and selecting on it is what makes independent shocks positively correlated in the turbulent regime and negatively correlated in the calm regime when $a_1 a_2 > 0$ (Table 1). A **donut window** removes the classified date from its own window: the rolling variance at $t$ is the average of $u_{1s}^2$ over the $K-1$ dates $s \neq t$ of a centered window of length $K$. The idea is the same as in jackknife instrumental variables (Angrist, Imbens and Krueger, 1999), where the first stage for an observation leaves that observation out.

**Assumption S (conditional sign symmetry).** For every $t$, conditional on the shocks at all other dates and on $|e_{1t}|$ and $|e_{2t}|$, the signs $s_{1t}$ and $s_{2t}$ are independent and each equals $+1$ or $-1$ with probability one half.

Assumption S holds when $e_{it} = \sigma_{it} z_{it}$, where the $z_{it}$ are independent over $i$ and $t$ and symmetric, their signs are independent of their absolute values and of the volatility process, and the volatility process responds to past shocks only through their squares or absolute values. It covers symmetric GARCH. It excludes volatility that responds to the sign of past shocks, such as leverage effects. When the volatility process is exogenous, as with Markov-switching or stochastic volatility (including volatility shared between the shocks), symmetry is not needed: $w_t$ then depends on date $t$ only through the volatility path, and independent mean-zero $z_{it}$ give the same conclusion. The assumption is stated for two shocks; with more shocks it applies to every pair.

**Proposition 6 (donut rule).** Suppose the regime indicator $w_t$ is a function only of the residuals at dates $s \neq t$ and of a fixed threshold, and the conditions of Proposition 1 hold. Under Assumption S, $E(e_{1t} e_{2t} \mid w_t) = 0$, so the regime contrast $\Delta$ is diagonal, and the two-regime estimator is consistent up to sign, order and scale whenever the eigenvalues of $\Delta$ are distinct. The same holds for any number of regimes: all $C_r$ are then diagonal, and Proposition 4 gives consistency whenever the variance paths of the shocks are distinct.

*Proof.* $w_t$ is a function of the shocks at dates $s \neq t$. Let $\mathcal{G}_t$ collect the shocks at all dates $s \neq t$ together with $|e_{1t}|$ and $|e_{2t}|$. By Assumption S, $E(s_{1t} s_{2t} \mid \mathcal{G}_t) = E(s_{1t})E(s_{2t}) = 0$, and therefore

$$E(e_{1t}e_{2t} \mid w_t) = E\left[\, |e_{1t}|\,|e_{2t}|\; E(s_{1t}s_{2t} \mid \mathcal{G}_t) \mid w_t \right] = 0.$$

Hence every $C_r$ is diagonal, and Propositions 1 and 4 apply. $\square$

With a threshold estimated from the whole sample, $w_t$ also depends on date $t$ through the threshold, and the cross moment is not exactly zero in a finite sample. Because the threshold converges to a fixed value under the conditions of Proposition 1, the cross moment vanishes asymptotically and the estimator is consistent.

A lagged window satisfies the same condition but detects a volatility episode about $K/2$ dates later than a centered window; the donut window is centered and detects it as early as the centered window does. Without genuine heteroskedasticity the donut regimes carry no information, so the shocks are not identified, but the estimator does not manufacture a spurious identification: there is no Cholesky in disguise.

## 7.2 Inference

The regime of a date does not depend on its own shocks (under Assumption S, on their signs), but the regimes of its neighbours do, so the observations are not independent given the regimes, and the Gaussian LR test of equal regime covariances is invalid even with donut regimes. Three procedures account for this dependence. The first is a HAC Wald test of the moment condition $E[(w_t - p)\,\mathrm{vech}(u_tu_t' - \Sigma)] = 0$, with a Bartlett kernel (Newey and West, 1987) and a lag length of about twice the window; under the null of no regime contrast it is asymptotically chi-square with three degrees of freedom. The second is a permutation test that shuffles the dates of the residual matrix and recomputes the regimes and the HAC statistic; it is exact under the null of independent and identically distributed residuals. The third, for intervals, is a stationary block bootstrap (Politis and Romano, 1994) that recomputes the regimes in every draw. The asymptotic distribution of the donut estimator is not derived here, and the three procedures are supported by simulation only.

Without genuine heteroskedasticity, the Gaussian LR test with donut regimes rejected in 10 to 15 percent of samples of 1,000 and 3,000 normal observations and in 38 to 46 percent with $t_5$ shocks, at a nominal 5 percent. The HAC test rejected in 7 to 9 percent at these sample sizes, but in 19 to 29 percent with 300 observations. With 290 observations, close to the number of monthly residuals per country in the emerging market panel, the HAC test with chi-square critical values rejected in 14 to 17 percent of independent and identically distributed samples (normal and $t_5$), and the permutation test in 3 to 5 percent. Ninety percent bootstrap intervals (mean block length 50, 199 draws; 200 samples of 1,000 and 120 samples of 3,000 observations) for $b_{12}$, the impact of the second shock on the first variable relative to its impact on the second, covered the truth in 94 to 100 percent of samples in four designs with genuine volatility (Markov volatility in the minor or the dominant shock, GARCH and shared stochastic volatility); they are therefore conservative. The same intervals built around the centered estimator covered it in only 6 to 86 percent, because they are centered on a biased estimate.

## 7.3 Simulations

Table 15 compares the centered, lagged and donut windows for the design of Section 2.5 (21-date windows, median split on variable 1), with the error also reported in economic units, the absolute error of $b_{12}$ (true value 0.5). The last column uses one sample of 400,000 observations to approximate the limit.

Table: Centered, lagged and donut windows: median column angle to the truth in degrees and median absolute error of $b_{12}$ (150 samples of 3,000 observations), and the angle in one sample of 400,000 observations. Entries are centered / lagged / donut

| Design | Angle, n = 3,000 | Error of $b_{12}$, n = 3,000 | Angle, n = 400,000 |
|---|---|---|---|
| i.i.d. normal | 26.9 / 20.6 / 23.0 | 0.51 / 0.34 / 0.39 | not computed |
| i.i.d. $t_5$ | 15.7 / 10.5 / 13.1 | 0.31 / 0.18 / 0.22 | not computed |
| Markov, minor shock | 50.0 / 9.1 / 6.9 | 0.90 / 0.16 / 0.13 | 54.0 / 0.66 / 0.65 |
| Markov, dominant shock | 4.8 / 3.4 / 2.1 | 0.10 / 0.06 / 0.04 | 4.5 / 0.49 / 0.11 |
| GARCH, $t_5$ | 5.1 / 2.8 / 2.3 | 0.10 / 0.05 / 0.03 | 5.7 / 0.86 / 0.57 |
| GJR leverage, $t_5$ | 5.0 / 1.8 / 1.8 | 0.09 / 0.03 / 0.03 | 4.4 / 0.13 / 0.05 |
| Shared SV, $t_5$ | 6.4 / 4.7 / 4.9 | 0.13 / 0.08 / 0.09 | 6.9 / 0.24 / 0.33 |

The first two designs have no genuine heteroskedasticity. In the Markov designs a two-state chain with expected duration 20 multiplies the variance of one shock by 4 between states; GARCH has parameters (0.10, 0.88), so that with $t_5$ innovations the shocks have no finite fourth moment ($0.88^2 + 2 \cdot 0.10 \cdot 0.88 + 9 \cdot 0.10^2 > 1$) so the moment conditions usually assumed for HAC and bootstrap inference are not met; consistency (Proposition 1) needs only second moments; the GJR design adds a leverage term (0.02 plus 0.16 for negative shocks, with 0.88), which violates Assumption S; shared SV is the stochastic volatility process of Section 5.6 with volatility correlation 0.5.

In the large samples the donut and lagged windows are within 0.05 to 0.9 degrees of the truth in every design with genuine volatility, including the leverage design that violates Assumption S, where the remaining cross moment is negligible; the within-regime correlation of the true shocks under the donut window is below 0.004 in absolute value in all five large samples. The centered window stays far from the truth: when the minor shock is the volatile one it converges to an estimate 54 degrees away, with $b_{12} = -0.52$ against a true $+0.50$, a reversal of the sign of the economic coefficient. In samples of 3,000 the donut window is the most accurate of the three in the Markov and GARCH designs. With 300 observations (archive r55/sim2.txt) the donut and lagged windows are similar except when the dominant shock is volatile, where the donut window is more accurate (9.0 against 13.2 degrees); the centered window is the most accurate in that design (6.4 degrees) but fails badly when the minor shock is volatile.

Table 16 adds two estimators that do not choose regimes from the data: a two-state Markov-switching Gaussian SVAR estimated by maximum likelihood (the state changes the variances of both shocks; best of three starting values), which is correctly specified only in the Markov designs, and the logcosh ICA estimator.

Table: Horse race: median absolute error of $b_{12}$ (true value 0.5); 150 samples of 300 and 100 samples of 1,000 observations

| n | Design | Centered | Lagged | Donut | Markov-switching ML | ICA |
|---|---|---|---|---|---|---|
| 300 | i.i.d. $t_5$ | 0.256 | 0.234 | 0.217 | 0.112 | 0.055 |
| 300 | Markov, minor shock | 0.416 | 0.291 | 0.254 | 0.068 | 0.116 |
| 300 | Markov, dominant shock | 0.119 | 0.191 | 0.120 | 0.064 | 0.110 |
| 300 | GARCH, $t_5$ | 0.113 | 0.126 | 0.120 | 0.057 | 0.042 |
| 300 | shared SV, $t_5$ | 0.157 | 0.201 | 0.191 | 0.121 | 0.047 |
| 1,000 | i.i.d. $t_5$ | 0.304 | 0.194 | 0.264 | 0.133 | 0.026 |
| 1,000 | Markov, minor shock | 0.717 | 0.238 | 0.209 | 0.043 | 0.050 |
| 1,000 | Markov, dominant shock | 0.093 | 0.114 | 0.058 | 0.029 | 0.052 |
| 1,000 | GARCH, $t_5$ | 0.094 | 0.056 | 0.071 | 0.035 | 0.023 |
| 1,000 | shared SV, $t_5$ | 0.137 | 0.087 | 0.103 | 0.101 | 0.025 |

In these designs, all with fat-tailed or Markov-switching shocks, ICA beats every data-chosen rule, by a factor of up to about seven, although in the Markov design with a volatile dominant shock its advantage is small (0.110 against 0.119 with 300 observations and 0.052 against 0.058 with 1,000). Markov switching beats every data-chosen rule in all but one design, even where its volatility model is misspecified; the exception is shared stochastic volatility with 1,000 observations, where it is less accurate than the lagged window (0.101 against 0.087). ICA is the most accurate whenever the shocks are fat-tailed, and Markov switching when its model is true. Data-chosen regimes are therefore not the method of choice. Where a researcher uses them anyway, for transparency or for comparison with published work, the donut window is a consistent version that detects volatility as early as a centered window, and the gap between the centered and donut estimates is an estimate, subject to sampling error, of the mechanical bias in the units of the economic parameter.

## 7.4 The applications revisited

Table 17 re-estimates the policy response of Section 6.2 with the donut window, together with the Markov-switching estimator and ICA.

Table: Policy response beta in daily US data: estimator of Rigobon and Sack (regimes 1, 2 and 3) and four-regime QML with centered and donut 30-day windows, threshold of one standard deviation, Markov-switching ML and ICA

| Sample | RS, centered | RS, donut | QML, centered | QML, donut | Markov-switching ML | ICA |
|---|---|---|---|---|---|---|
| 1985:3-1999:12 | 0.0131 | 0.0155 | 0.0078 | 0.0062 | -0.0400 | 0.0128 |
| Without October-December 1987 | 0.0054 | 0.0093 | 0.0030 | 0.0056 | -0.0067 | 0.0040 |
| 1988-1999 | 0.0062 | 0.0058 | 0.0046 | 0.0025 | -0.0090 | 0.0050 |
| 2000-2008:11 | 0.0065 | 0.0067 | 0.0038 | 0.0047 | -0.0001 | 0.0021 |

The donut window leaves the positive policy response of Rigobon and Sack in place, and it agrees with ICA in sign and order of magnitude: in this application the mechanical bias is small compared with the sampling uncertainty of Table 12. The closed-form estimator of Rigobon and Sack is not covered by Propositions 4 and 6, but it is consistent when the regime covariance matrices of the shocks are diagonal, which the donut window delivers under Assumption S. The two-state Markov-switching estimator gives a negative or zero response in every sample. Its single state changes the variances of both shocks together, whereas Table 10 shows regimes in which only the stock or only the interest rate is volatile; with a volatility model that does not fit, the likelihood estimator is not robust either.

Table 18 repeats the emerging market panel of Section 6.3 with all five estimators, country by country; the full list is in the replication archive.

Table: Exchange rate pass-through in the emerging market panel: selected countries and medians over 25 countries (last column: permutation p-value of the regime contrast with donut regimes, 999 permutations)

| Country | Centered | Lagged | Donut | Markov-switching ML | ICA | Permutation p-value |
|---|---|---|---|---|---|---|
| Brazil | -0.072 | -0.047 | +0.032 | +0.035 | +0.023 | 0.015 |
| Indonesia | -0.024 | +0.019 | +0.018 | +0.025 | +0.025 | 0.025 |
| Egypt | +0.052 | +0.041 | -0.223 | +0.034 | +0.048 | 0.048 |
| Turkey | -0.266 | -0.001 | +0.037 | -0.135 | +0.033 | 0.080 |
| Jordan | -0.693 | -0.630 | +0.698 | +0.397 | +0.295 | 0.425 |
| Kazakhstan | +0.033 | +0.123 | -0.023 | +0.047 | +0.035 | 0.389 |
| Median, 25 countries | +0.043 | +0.002 | +0.042 | +0.035 | +0.025 | 11 below 0.05 |

The panel medians hide large country-level differences. The centered and donut windows give pass-through estimates of opposite sign in 6 of the 25 countries. The permutation test finds a significant contrast with donut regimes in 11 countries, and in three of them the sign changes. In Brazil and Indonesia the centered window gives a negative pass-through, which would mean that a depreciation lowers consumer prices, while the donut window gives a positive one that agrees with both ICA and the Markov-switching estimate. In Egypt the opposite happens: the donut estimate is negative and far from all the other estimators. Where the test does not reject, the donut estimate rests on little information and can be far from the other estimators, as in Jordan and Kazakhstan; in Turkey it is close to ICA. Overall the donut estimate has the same sign as ICA in 9 of the 11 countries with a significant contrast, the centered estimate in 8, so the panel gives two clear cases of a sign reversal rather than systematic evidence; the simulations of Section 7.3 remain the main evidence for the donut window.

# 8. Conclusion and recommendations

Identification through heteroskedasticity with regimes chosen from the residuals estimates, in general, a rotation of the truth determined by the regime contrast of the true shocks. With normal shocks and a one-variable rule it estimates exactly a Cholesky ordering, and the usual test cannot tell. Fat tails, genuine volatility changes affecting the right shock, and a truth close to the artifact of the rule limit the damage; shared volatility and a volatile minor shock amplify it. In fat-tailed data, ICA uses the same information that rescues the regime estimator, and uses it more efficiently. Leaving the classified date out of its own window, the donut window, removes the mechanical bias whenever the shocks are sign-symmetric.

The results suggest the following practice when identification through heteroskedasticity is used with regimes chosen from the data.

1. Prefer estimators that do not choose regimes from the data: ICA when the residuals are fat-tailed, which was the most accurate in our designs, or a likelihood whose volatility model fits the data. The two-state Markov-switching likelihood was accurate in our simulations but failed in the daily US application, where its single state forces both shocks to change variance together (Section 7.4); GARCH and stochastic-volatility likelihoods were not compared.
2. If regimes are chosen from the data, do not let a date enter its own window: use the donut window (or a lagged one), test the regime contrast with a permutation test (or, in large samples, the HAC test), build intervals with a block bootstrap that recomputes the regimes in every draw, and report the centered estimate alongside. The gap between the centered and donut estimates is an estimate, subject to sampling error, of the mechanical bias in the units of the economic parameter.
3. Report the mechanical share of the regime contrast, obtained by repeating the analysis on date-shuffled residuals. A share close to one indicates that the rule finds no more heteroskedasticity than in data without volatility clustering.
4. When the residuals are close to normal and the mechanical share is high, the data contain no statistical identifying information under the chosen rule, and an estimate based on centered windows should be interpreted as a recursive ordering.
5. Check the influence of single extreme dates, for example by re-estimating without the largest observations.

**Limitations.** Proposition 4 does not establish the existence or uniqueness of the QML limit when the regime covariance matrices are not jointly diagonalisable; the symmetric-root result for the four-regime rule is an approximation, and Proposition 5 is a first-order result. The shuffle placebo has little power when the volatile shock does not dominate the sorting variable. The Markov-switching competitor in Section 7.3 uses a single two-state chain; richer volatility models were not compared. Proposition 6 requires sign-symmetric shocks unless the volatility process is exogenous, and the asymptotic distribution of the donut estimator is not derived, so its inference rests on simulations. The review of applied practice in Section 1 is targeted, not a census. Proposition 3 covers the current-date rule; for rolling windows only a heuristic scaling and semi-exact calculations are available. The analysis of genuine heteroskedasticity uses normal shocks and one type of volatility process, and most simulations use two variables. The daily data set of Section 6.2 is not identical to that of Rigobon and Sack, and its column definitions were inferred from the values; their common shock is not included in the QML estimator; and the gap between their published estimate and the value implied by their published moments remains unexplained.

**Future work.** The analysis predicts that the damage is largest when the shocks are close to normal and the residuals strongly correlated; an application with these features, for example quarterly US output and unemployment with the Great Moderation as an external regime date, would allow a direct comparison of data-chosen and external regimes. The fat-tail rate could be extended to rolling windows and more than two shocks, and the diagnostics combined with the weak-identification-robust inference of Lewis (2022) and the tests of Lutkepohl et al. (2021).

# Data and code availability

The repository accompanying this paper contains: a small Python package (`ddregimes`) with the estimators, regime rules, accuracy measures and the shuffle placebo; scripts that reproduce Tables 1, 3 and 6, the first block of Table 7, the results of Section 5.5 and Figure 1 with fixed seeds; the scripts behind Section 7 (archive folder r55); the original research scripts behind all other tables (archive folder); and the World Bank Global Economic Monitor series used in Section 6.3 (CC BY 4.0). The daily data of Section 6.2 are the replication data of Ehrmann, Fratzscher and Rigobon (2011), available from the Journal of Applied Econometrics data archive; they are not redistributed.

# Statement on the use of AI tools

This paper was produced with substantial assistance from an AI system (Anthropic's Claude). The system was used to search and read the literature, to derive and check the propositions, to write and run the simulation code, and to draft the text. The author directed the research, reviewed the results and reran the reproducible scripts, and is solely responsible for the content and for any errors. No AI system is an author of this paper.

# References

Akbal, O. F. and Dovi, M.-S. (2026). Robust inference via heteroskedasticity in linear models. Econometrics Journal, doi 10.1093/ectj/utag013. Working paper version: IMF Working Paper 2026/100.

Andrews, D. W. K. (1993). Tests for parameter instability and structural change with unknown change point. Econometrica, 61(4), 821-856.

Angelini, G., Bacchiocchi, E., Caggiano, G. and Fanelli, L. (2018). Uncertainty across volatility regimes. Journal of Applied Econometrics (published online 2018). doi:10.1002/jae.2672.

Angrist, J. D., Imbens, G. W. and Krueger, A. B. (1999). Jackknife instrumental variables estimation. Journal of Applied Econometrics, 14(1), 57-67.

Bacchiocchi, E., Bastianin, A., Kitagawa, T. and Mirto, E. (2024). Partially identified heteroskedastic SVARs. arXiv preprint 2403.06879.

Bertsche, D. and Braun, R. (2022). Identification of structural vector autoregressions by stochastic volatility. Journal of Business and Economic Statistics, 40, 328-341.

Bingham, N. H., Goldie, C. M. and Teugels, J. L. (1987). Regular Variation. Cambridge: Cambridge University Press.

Bohl, M. T., Siklos, P. L. and Werner, T. (2007). Do central banks react to the stock market? The case of the Bundesbank. Journal of Banking and Finance, 31(3), 719-733. doi:10.1016/j.jbankfin.2006.04.003.

Boyer, B. H., Gibson, M. S. and Loretan, M. (1997). Pitfalls in tests for changes in correlations. International Finance Discussion Papers 597, Board of Governors of the Federal Reserve System. doi:10.17016/IFDP.1997.597.

Bua, G. and Trecroci, C. (2018). International equity markets interdependence: Bigger shocks or contagion in the 21st century? Review of World Economics. doi:10.1007/s10290-018-0325-5.

Cigna, M. (2026). Masking weak identification: Omitted variables in models identified by heteroskedasticity. LEM Working Paper 2026/31, Scuola Superiore Sant'Anna, Pisa.

Comon, P. (1994). Independent component analysis, a new concept? Signal Processing, 36(3), 287-314.

Ehrmann, M., Fratzscher, M. and Rigobon, R. (2011). Stocks, bonds, money markets and exchange rates: Measuring international financial transmission. Journal of Applied Econometrics, 26(6), 948-974.

Forbes, K. J. and Rigobon, R. (2002). No contagion, only interdependence: Measuring stock market comovements. Journal of Finance, 57(5), 2223-2261.

Furlanetto, F. (2011). Does monetary policy react to asset prices? Some international evidence. International Journal of Central Banking, 7(3). Working paper version: Norges Bank Working Paper 2008/7.

Gourieroux, C., Monfort, A. and Renne, J.-P. (2017). Statistical inference for independent component analysis: Application to structural VAR models. Journal of Econometrics, 196(1), 111-126.

Herwartz, H., Lange, A. and Maxand, S. (2022). Data-driven identification in SVARs: When and how can statistical characteristics be used to unravel causal relationships? Economic Inquiry, 60(2), 668-693. doi:10.1111/ecin.13035.

Kolesar, M. and Plagborg-Moller, M. (2025). Dynamic causal effects in a nonlinear world: The good, the bad, and the ugly. Journal of Business and Economic Statistics, doi 10.1080/07350015.2025.2539478.

Lanne, M., Lutkepohl, H. and Maciejowska, K. (2010). Structural vector autoregressions with Markov switching. Journal of Economic Dynamics and Control, 34(2), 121-131.

Lanne, M., Meitz, M. and Saikkonen, P. (2017). Identification and estimation of non-Gaussian structural vector autoregressions. Journal of Econometrics, 196(2), 288-304.

Lawley, D. N. (1944). A note on Karl Pearson's selection formulae. Proceedings of the Royal Society of Edinburgh, Section A, 62(1), 28-30.

Lewis, D. J. (2018). Essays in Time Series Econometrics. PhD dissertation, Harvard University.

Lewis, D. J. (2021). Identifying shocks via time-varying volatility. Review of Economic Studies, 88(6), 3086-3124. Online supplement, Section 6.2. Working paper version: Federal Reserve Bank of New York Staff Report 871.

Lewis, D. J. (2022). Robust inference in models identified via heteroskedasticity. Review of Economics and Statistics, 104(3), 510-524.

Lewis, D. J. (2025). Identification based on higher moments in macroeconometrics. Annual Review of Economics, 17, 665-693.

Lutkepohl, H., Meitz, M., Netsunajev, A. and Saikkonen, P. (2021). Testing identification via heteroskedasticity in structural vector autoregressive models. Econometrics Journal, 24(1), 1-22.

Macaulay, A. (2026). Identification via heteroskedasticity when attention is endogenous. SSRN Working Paper 6350358.

Milunovich, G. (2026). Identification through heteroskedasticity in one lemma: Partial identification, an eigenvalue construction, and a caution on rank tests. arXiv preprint 2610.41361.

Moneta, A. and Pallante, G. (2022). Identification of structural VAR models via independent component analysis: A performance evaluation study. Journal of Economic Dynamics and Control, 144, 104530. doi:10.1016/j.jedc.2022.104530.

Montiel Olea, J. L., Plagborg-Moller, M. and Qian, E. (2022). SVAR identification from higher moments: Has the simultaneous causality problem been solved? AEA Papers and Proceedings, 112, doi 10.1257/pandp.20221047.

Nagaev, S. V. (1979). Large deviations of sums of independent random variables. Annals of Probability, 7(5), 745-789.

Newey, W. K. and West, K. D. (1987). A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix. Econometrica, 55(3), 703-708.

Pearson, K. (1903). Mathematical contributions to the theory of evolution. XI. On the influence of natural selection on the variability and correlation of organs. Philosophical Transactions of the Royal Society of London, Series A, 200, 1-66.

Pham, D.-T. and Cardoso, J.-F. (2001). Blind separation of instantaneous mixtures of nonstationary sources. IEEE Transactions on Signal Processing, 49(9), 1837-1848.

Politis, D. N. and Romano, J. P. (1994). The stationary bootstrap. Journal of the American Statistical Association, 89(428), 1303-1313.

Rahman, S. (2025). The effects of conventional and unconventional monetary policy shocks on the stock market. Journal of Economics and Finance. doi:10.1007/s12197-025-09705-1.

Ravn, S. H. (2012). Has the Fed reacted asymmetrically to stock prices? B.E. Journal of Macroeconomics, doi 10.1515/1935-1690.2452.

Rigobon, R. (2003). Identification through heteroskedasticity. Review of Economics and Statistics, 85(4), 777-792.

Rigobon, R. and Sack, B. (2003). Measuring the reaction of monetary policy to the stock market. Quarterly Journal of Economics, 118(2), 639-669. Working paper version: NBER Working Paper 8350.

Sentana, E. and Fiorentini, G. (2001). Identification, estimation and testing of conditionally heteroskedastic factor models. Journal of Econometrics, 102(2), 143-164.

Shang, F. and Wozniak, T. (2026). Identification verification for structural vector autoregressions with sparse heterogeneous Markov switching heteroskedasticity. arXiv preprint 2603.16035.

Sims, C. A. (1980). Macroeconomics and reality. Econometrica, 48(1), 1-48.

# Appendix A. Proofs

## A.1 Proof of Proposition 1

Let $C_r = E(e_t e_t' \mid w_t = r)$ for $r = 0, 1$. Under the conditions of Proposition 1, the sample regime covariance matrices of the residuals converge to $\Sigma_r = B_0 C_r B_0'$. The two-regime estimator is a continuous function of $(\Sigma_0, \Sigma_1)$ wherever the generalised eigenvalues of the pair are distinct, so it converges to the population solution: a matrix $B = B_0 G$ with $C_0 = G G'$ and $C_1 = G \Lambda G'$ for a diagonal $\Lambda$.

Let $h$ be a column of $G^{-T}$. Then $G' h$ is a unit vector, and the two equations give $C_1 h = \lambda C_0 h$ for the corresponding diagonal element $\lambda$ of $\Lambda$. Since $E(e_t e_t') = I$, the law of total expectation gives $p C_1 + (1-p) C_0 = I$. With $\Psi = C_1 - C_0$ it follows that

$$C_0 = I - p \Psi, \qquad C_1 = I + (1-p) \Psi. \qquad (A.1)$$

Substituting (A.1) into $C_1 h = \lambda C_0 h$ gives $h + (1-p) \Psi h = \lambda h - \lambda p \Psi h$, that is,

$$\Psi h \left[ (1-p) + \lambda p \right] = (\lambda - 1) h. \qquad (A.2)$$

Since $C_0$ is positive definite, $1 - p\, m > 0$ for every eigenvalue $m$ of $\Psi$, and the bracket in (A.2) is positive. Hence $h$ is an eigenvector of $\Psi$ with eigenvalue $m = (\lambda - 1)/((1-p) + \lambda p)$, which solves to $\lambda = (1 + (1-p) m)/(1 - p m)$. This map is strictly increasing in $m$ (its derivative is $1/(1 - pm)^2$), so distinct eigenvalues of $\Psi$ correspond to distinct variance ratios. Because $\Delta = p(1-p) \Psi$, the eigenvectors of $\Psi$ and $\Delta$ coincide. If these eigenvalues are distinct, the eigenvectors are orthogonal and unique up to scale, so $G^{-T} = Q \Gamma^{-1}$ for the orthogonal matrix $Q$ of eigenvectors and some positive diagonal $\Gamma$. Then $G = Q \Gamma$ and $B = B_0 Q \Gamma$. For two shocks, the eigenvectors of a symmetric $2 \times 2$ matrix are rotated by the angle $\theta$ with $\tan 2\theta = 2\Delta_{12}/(\Delta_{11} - \Delta_{22})$, which gives (8), with $\theta$ determined up to multiples of 90 degrees. $\square$

## A.2 Proof of Proposition 3

The proof uses three facts about a density $f$ that is regularly varying with index $-(\alpha+1)$, with tail probability $\bar F(y) = P(|e| > y)$.

- (T1) Uniform convergence theorem (Bingham et al., 1987, Theorem 1.5.2): if $h$ is regularly varying with index $\rho$, then $h(ty)/h(y) \to t^\rho$ uniformly in $t$ on compact subsets of $(0, \infty)$.
- (T2) Karamata's theorem (Bingham et al., 1987, Proposition 1.5.10): $y f(y) \sim (\alpha/2) \bar F(y)$ for a symmetric density, and $E(e^2; |e| > y) \sim \frac{\alpha}{\alpha - 2} y^2 \bar F(y)$.
- (T3) Finite variance implies $y^2 \bar F(y) \to 0$.

By tail equivalence, $\bar F_1(x/a_1) \sim l_1 \bar F_1(x)$ and $\bar F_2(x/a_2) \sim l_2 \bar F_1(x)$, so all tail probabilities below are of exact order $\bar F_1(x)$. Write $M_{ij}(x) = E(e_i e_j; T)$ with $T = \{|a_1 e_1 + a_2 e_2| > x\}$. Fix $\varepsilon \in (0, 1/4)$ and split the sample space into

$$O_1 = \{|e_2| \leq \varepsilon x / a_2\}, \quad O_2 = \{|e_2| > \varepsilon x/a_2, |e_1| \leq \varepsilon x/a_1\}, \quad O_3 = \{|e_2| > \varepsilon x/a_2, |e_1| > \varepsilon x/a_1\}.$$

*Step 1: $O_3$ is negligible.* By independence, (T2) and (T3), $|E(e_1 e_2; O_3)| \leq E(|e_1|; |e_1| > \varepsilon x/a_1) \, E(|e_2|; |e_2| > \varepsilon x/a_2) = O(x \bar F_1(x))^2 = o(\bar F_1(x))$. Similarly $E(e_1^2; O_3) = O(x^2 \bar F_1(x)) \, O(\bar F_1(x)) = o(x^2 \bar F_1(x))$, and $P(O_3) = o(\bar F_1(x))$.

*Step 2: the cross moment.* Condition on $e_2 = z$ with $0 \leq z \leq \varepsilon x/a_2$. With $y_\pm = (x \pm a_2 z)/a_1$, symmetry of $e_1$ gives

$$g(z) = E(e_1; |a_1 e_1 + a_2 z| > x) = \int_{y_-}^{y_+} t f_1(t) \, dt, \qquad (A.3)$$

and $g(-z) = -g(z)$. The interval $[y_-, y_+]$ has length $2a_2 z / a_1$ and lies in $[(1-\varepsilon)x/a_1, (1+\varepsilon)x/a_1]$. By (T1) applied to $t f_1(t)$, which is regularly varying with index $-\alpha$, $g(z) = (2 a_2 z/a_1)(x/a_1) f_1(x/a_1) R(z)$ with $R(z)$ between $(1+\varepsilon)^{-\alpha} - \eta$ and $(1-\varepsilon)^{-\alpha} + \eta$ for large $x$. Integrating over $z$,

$$E(e_1 e_2; T \cap O_1) = \frac{a_2}{a_1} \frac{x}{a_1} f_1\!\left(\frac{x}{a_1}\right) \cdot 2 E(e_2^2; O_1) \cdot \bar R = \alpha \frac{a_2}{a_1} \bar F_1\!\left(\frac{x}{a_1}\right) \bar R \, (1 + o(1)), \qquad (A.4)$$

using (T2) and $E(e_2^2; O_1) \to 1$, with $\bar R$ in the same interval as $R$. By symmetry, $E(e_1 e_2; T \cap O_2) = \alpha (a_1/a_2) \bar F_2(x/a_2) \bar R' (1 + o(1))$. Letting $\eta \to 0$ and then $\varepsilon \to 0$ gives

$$M_{12}(x) \sim \alpha \left[ \frac{a_2}{a_1} \bar F_1\!\left(\frac{x}{a_1}\right) + \frac{a_1}{a_2} \bar F_2\!\left(\frac{x}{a_2}\right) \right]. \qquad (A.5)$$

*Step 3: the own moments.* On $O_1$, the event $T$ lies between $\{|e_1| > (1+\varepsilon)x/a_1\}$ and $\{|e_1| > (1-\varepsilon)x/a_1\}$, so by (T2) $E(e_1^2; T \cap O_1)$ lies between $\frac{\alpha}{\alpha-2} (x/a_1)^2 \bar F_1(x/a_1)(1 \pm \varepsilon)^{2-\alpha}(1 + o(1))$. On $O_2$, $e_1^2 \leq (\varepsilon x/a_1)^2$ and $P(T \cap O_2) = O(\bar F_1(x))$, so the contribution is at most a constant times $\varepsilon^2 x^2 \bar F_1(x)$. Letting $\varepsilon \to 0$,

$$M_{ii}(x) \sim \frac{\alpha}{\alpha - 2} \left( \frac{x}{a_i} \right)^2 \bar F_i\!\left( \frac{x}{a_i} \right), \qquad i = 1, 2. \qquad (A.6)$$

*Step 4: the rotation.* By definition $\Delta_{ij} = M_{ij} - p\,\delta_{ij}$, where $\delta_{ij}$ is the Kronecker delta. The share $p(x)$ is of order $\bar F_1(x)$, which is of smaller order than $M_{ii}$, so the subtraction of $p$ does not affect the leading terms. By (A.5), (A.6) and tail equivalence,

$$\tan 2\theta = \frac{2 M_{12}}{M_{11} - M_{22}} = \frac{2 (\alpha - 2)}{x^2} \cdot \frac{(a_2/a_1) l_1 + (a_1/a_2) l_2}{l_1/a_1^2 - l_2/a_2^2} (1 + o(1)). \qquad (A.7)$$

The denominator has a non-zero limit by assumption. Dividing numerator and denominator by $l_1 + l_2$ gives $2K_0/x^2$. The right-hand side tends to zero, so $\tan 2\theta \sim 2\theta$ and $x^2 \theta(x) \to K_0$. The eigenvalues of $\Delta$ are distinct for large $x$, so Proposition 1 applies. Finally, the same decomposition gives $p(x) \sim \bar F_1(x/a_1) + \bar F_2(x/a_2) \sim (l_1 + l_2)\bar F_1(x)$, which is regularly varying with index $-\alpha$. Inverting it expresses $x$ as a regularly varying function of $p$ with index $-1/\alpha$, so $\theta$ is proportional to $p^{2/\alpha}$ up to a slowly varying factor. $\square$

## A.3 Derivation of equation (11)

Condition on the volatility state $s$, in which $e_t \sim N(0, D_s)$ and $u_{1t} = a' e_t \sim N(0, \sigma_s^2)$ with $\sigma_s^2 = a' D_s a$. Decompose $e_t = (D_s a / \sigma_s) z_t + v_t$ with $z_t = a' e_t/\sigma_s$ standard normal and $v_t$ independent of $z_t$. For the turbulent regime $\{|z_t| > c_s\}$, $c_s = x/\sigma_s$,

$$E\left(e_t e_t' \, 1\{|z_t| > c_s\} \mid s\right) = P_s D_s + \frac{D_s a a' D_s}{\sigma_s^2} \, E\left[(z^2 - 1) 1\{|z| > c_s\}\right], \qquad (A.8)$$

where $P_s = P(|z| > c_s)$. Integration by parts gives $E[(z^2 - 1)1\{|z| > c\}] = 2 c \phi(c)$. Averaging over the states with probabilities $\pi_s$ and subtracting $p\, E(e_t e_t') = p \sum_s \pi_s D_s$ gives (11). $\square$

## A.4 Proof of Proposition 4 and derivation of Proposition 5

*Proposition 4.* The regime covariance matrices of the residuals converge to $B_0 C_r B_0'$. Writing a candidate inverse impact matrix as $A = W B_0^{-1}$, the concentrated criterion (4) equals $J(W)$ in (12) plus the constant $\log|\det B_0|$, so the estimator converges to $B_0 W^{-1}$ with $W$ the minimiser of $J$. For any positive definite matrix $M$, Hadamard's inequality gives $\sum_i \log M_{ii} \geq \log \det M$, with equality if and only if $M$ is diagonal. Applied to $M_r = W C_r W'$,

$$J(W) \geq \sum_r p_r \frac{1}{2} \log\det(W C_r W') - \log|\det W| = \frac{1}{2}\sum_r p_r \log \det C_r, \qquad (A.9)$$

with equality if and only if every $W C_r W'$ is diagonal. If the $C_r$ are jointly diagonalisable, $W = G^{-1}$ attains the bound, and uniqueness up to order, sign and scale follows from distinct variance paths (Pham and Cardoso, 2001; Lanne, Lutkepohl and Maciejowska, 2010). When the $C_r$ are not jointly diagonalisable the bound is not attained, and the argument gives no existence or uniqueness result; Proposition 4 then assumes a unique minimiser. For $R = 2$, two symmetric matrices with $C_0$ positive definite are always jointly diagonalisable, and Appendix A.1 shows that the diagonaliser is orthogonal up to scale. $\square$

*Proposition 5.* The first-order conditions of (12) are $\sum_r p_r M_r[i,j]/M_r[i,i] = 0$ for all $i \neq j$, with $M_r = W C_r W'$. Write $W = I + \Omega$ with $\Omega$ off-diagonal and small, and $C_r = D_r + E_r$. To first order, $M_r[i,j] \approx E_r[i,j] + \Omega_{ij} d_{rj} + \Omega_{ji} d_{ri}$ and $M_r[i,i] \approx d_{ri}$. Substituting,

$$\sum_r p_r \left( \frac{E_r[i,j]}{d_{ri}} + \Omega_{ij} \frac{d_{rj}}{d_{ri}} + \Omega_{ji} \right) = m_{ij} + \kappa_{ij} \Omega_{ij} + \Omega_{ji} = 0, \qquad (A.10)$$

and the same condition with $i$ and $j$ exchanged. These two equations form the system (13). Its determinant is $\kappa_{ij}\kappa_{ji} - 1$. $\square$

# Appendix B. The influence of single dates

Before the analysis of data-chosen regimes, this project studied how much a single observation can influence statistically identified SVARs. The results are summarised here because they explain the strong influence of the October 1987 crash in Section 6, and because they show that the two families of statistical identification fail in opposite ways.

**Definitions.** At the estimate, compute the structural shocks for every date. A date is called clean if one shock is large and the other is small, and mixed if both are large. A date is called pivotal if removing it from the sample changes the estimate so much that the shocks are no longer identified, that is, if the estimate depends on that single date.

**Main findings.** Three results were obtained in earlier rounds of this project, mainly by simulation; they are reported here as findings without proofs, and the scripts behind them are not part of the repository.

1. For the heteroskedasticity-based estimator with two regimes, a date can be pivotal only if it is mixed: the product of its two estimated shocks must be large compared with the rest of the sample. Clean dates are never pivotal, however large they are.
2. Pivotal dates are not rare at macroeconomic sample sizes. With 300 observations and a variance ratio of 2, the probability that some date was pivotal was 30 percent for a tail index of 2.5, 24 percent for 3, 13 percent for 4, 4 percent for 6 and 0.2 percent for normal shocks. The probability falls as the sample grows, more quickly when the tails are thinner.
3. For ICA with the logcosh contrast the opposite holds. A date that is large in every estimated source has almost no influence on the ICA estimate, because the logcosh function grows only linearly. Only clean dates, on which one source is close to zero, can carry or break the ICA estimate.

The two methods therefore fail in opposite ways. The heteroskedasticity-based estimator is vulnerable to mixed extreme dates, while ICA rotates its axes so that isolated extreme dates become clean and is then captured by them. A single data error of fifteen standard deviations in one variable raised the ICA error from 3.1 to 11.4 degrees in simulations with $t_5$ shocks. With fat-tailed shocks, on the other hand, ICA rarely had pivotal dates (none in 60 samples with $t_3$ shocks), because its identifying information is spread over many moderately large observations. These results also help to explain why, in Table 3, the lagged rule sometimes comes close to the truth with fat-tailed data although its regimes contain no information: the sample regime covariances are then dominated by a few extreme clean dates.

# Appendix C. Computational details

All computations were carried out in Python 3 with the NumPy and SciPy libraries. The main procedures are the following.

- **Two-regime estimator.** Cholesky factor of the calm-regime covariance matrix and symmetric eigendecomposition of the transformed turbulent-regime matrix (Section 2.2).
- **QML estimator.** Maximisation of the criterion (4), after the regime variances are concentrated out, with the BFGS algorithm and analytical gradients, using three to eight starting values (the identity and random rotations of the Cholesky solution). The solution with the lowest criterion value was kept.
- **Estimator of Rigobon and Sack.** Their quadratic equation in $\beta$, built from the differences of the regime covariance matrices of regimes 2 and 3 relative to regime 1; the root of smaller absolute value was taken as the policy response.
- **ICA.** Whitening by the symmetric inverse square root of the sample covariance matrix and a grid search over rotation angles in $[0, \pi/2]$ (91 angles with a bounded one-dimensional refinement of the best angle in Sections 5.6 and 5.7 and Section 6; 181 angles in Section 5.1). The constant $E\log\cosh Z = 0.3743$ was computed from four million standard normal draws.
- **Exact population values (Table 2).** One-dimensional numerical integration over the second shock, with the conditional moments of the first shock in closed form. For a Student-t shock with $\nu$ degrees of freedom, the partial moments $E(e; e > y)$ and $E(e^2; e > y)$ have closed forms in terms of the t density and distribution function with $\nu$ and $\nu - 2$ degrees of freedom. The closed forms were checked against direct numerical integration and against four million simulated draws.
- **Window rules (Table 4).** The exact current-date moments were tabulated on a grid of 700 thresholds and interpolated with cubic splines. Their average over one million simulated draws of the other $K-1$ dates of the window gives the window moments.
- **Within-regime moments (Table 1) and Table 3.** Two million simulated dates for Table 1. For Table 3, 2,000 samples of 300 and 1,200 samples of 3,000 observations per cell, with bootstrap Monte Carlo standard errors; the LR statistic is $n \log\det\hat\Sigma - n_0 \log\det\hat\Sigma_0 - n_1 \log\det\hat\Sigma_1$, compared with the 95 percent quantile of the chi-square distribution with 3 degrees of freedom.
- **Bootstrap.** Stationary block bootstrap with geometrically distributed block lengths of mean 60 days. The regime rule was re-applied in every draw.
- **Simulation conventions.** Residuals are simulated as $u_t = B_0 e_t$ without estimating a VAR (Section 5); Student-t shocks are scaled to unit variance. A centered window of $K$ dates covers dates $t - \lfloor K/2 \rfloor$ to $t - \lfloor K/2 \rfloor + K - 1$ (ten dates on each side for $K = 21$), a trailing window ends at $t$ and a lagged window at $t - 1$; dates without a complete window are dropped. In a median split a date is turbulent if its rolling variance exceeds the sample median. Regime covariance matrices are demeaned sample covariance matrices. In designs with genuine volatility states, a two-state Markov chain multiplies the volatile shock by $\sqrt{2r/(1+r)}$ or $\sqrt{2/(1+r)}$, so that its average variance is one and the variance ratio between the states is $r$; the expected duration is 20 dates (Table 5, Figure 3, Section 5.5) or 40 dates (second block of Table 7, the population values for Proposition 5).
- **Calibrated model of Section 6.1.** The structure is $i = \beta s + \varepsilon$ and $s = \alpha i + \eta$ with $\beta = 0.020$ and $\alpha = -6$ (design B; $-3$ in design A). A joint four-state Markov chain (tranquil, stock high, both high, rate high) with shares 0.905, 0.030, 0.025 and 0.040 and expected durations of 400, 40, 40 and 40 days multiplies the variance of the stock shock by 1, 5.5, 10 and 1 and that of the rate shock by 1, 1, 12 and 5.5; the variances in the tranquil state are set so that the residual variances match regime 1 of Table 10. Further designs use $t_5$ innovations (C), states one quarter as long (D), weaker multipliers (E), no volatility states (F) and, in r43/t8.py only, a true response of 0.035 with variance multipliers of 3 and 5 and states half as long (H).
- **Source of each result.** Replication folder: Table 1 (t1), Table 3 (t2), Table 6 and the null benchmarks of Section 6.1 for the tranquil share (t4), Section 5.5 except the coefficient comparison (t6), first block of Table 7 (t7), Figure 1 (f1). Research archive: Table 2 and the rate checks of Section 3.4 (r40/g1.py, r42/p1.py), Table 4 (r40/g3.py and g3b.py), Figure 3 and Section 3.6 (r40/g4.py), Table 5 (r40/g5.py), the cases checking Proposition 1 in Section 3.2 (r40/g2.py), the second block of Table 7 and the population values for Proposition 5 (r41/h2.py), the coefficient comparison of Section 5.5 and Table 8 (r46/s12.py), Table 9 and the panel of Section 6.3 (r47/m2.py and r47/m1.py), Section 6.1 (r43/t3.py for the published moments and the regime triplets, r43/c1.py for the calibrated simulations and the null benchmarks of the policy response, r43/t7.py for the threshold sensitivity in the calibrated model and r43/t8.py for the frequency of a rise as large as the published one), Section 6.2 (r45, which needs the separately available daily data), Section 7: Table 15 and the test sizes (r55/sim2.py and r55/bign.py), the bootstrap coverage (r55/coverage.py), Table 16 (r55/horse.py), Table 17 (r55/app_rs.py, which needs the daily data) and Table 18 (r55/app_em.py and r55/app_em_perm.py for the permutation test and its size). Figures 2 to 5 plot values produced by the scripts named for the corresponding tables and sections; the plotting code for those figures is not included.
- **Shuffle placebo.** Random permutations of the dates of the residual matrix (both residuals permuted together), with the regime rule and the estimators re-applied. Between 30 and 300 permutations were used per data set.

Random seeds were fixed for every experiment so that the results can be reproduced. The code is organised by experiment and is available in the accompanying repository.
