# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Section 5.5: size and power of the shuffle placebo, the LR test on the same samples, and a break-date search.

Design: residuals u = B0 e with B0 of Section 2.5 (no VAR is estimated). Regimes: 21-date centered rolling
variance of u1, median split, incomplete windows dropped. Placebo: 99 joint permutations of the dates per sample,
statistic = variance ratio of u1 (turbulent / calm), reject if the permutation p-value is below 0.05.
Genuine heteroskedasticity: a two-state Markov chain with switching probability 1/20 per date (expected duration
20); the volatile shock is multiplied by sqrt(2r/(1+r)) in the high state and sqrt(2/(1+r)) in the low state,
so that its average variance stays one and the variance ratio between states is r.
Break search: no break in the data; the break date maximises the LR statistic of equal covariance matrices
before and after the date, over dates between 15 percent and 85 percent of the sample; the maximum is compared
with the 95 percent chi-square(3) quantile, as a researcher who ignores the search would do."""
import _setup  # noqa: F401
import numpy as np
from ddregimes import one_variable_regimes, two_regime, lr_equal_covariances, shuffle_placebo, student_t

B0 = np.array([[1.0, 0.5], [0.3, 1.0]])
rule = lambda X: one_variable_regimes(X, 0, "centered", K=21)


def markov_scale(rng, n, r, dur=20):
    s = (np.cumsum(rng.random(n) < 1 / dur) + rng.integers(2)) % 2
    return np.where(s == 1, np.sqrt(2 * r / (1 + r)), np.sqrt(2 / (1 + r)))


def cell(rng, n, reps, volatile=None, r=1.0, df=None):
    pl, lr = [], []
    for i in range(reps):
        e = student_t(rng, n, 2, df)
        if volatile is not None:
            e[:, volatile] *= markov_scale(rng, n, r)
        U = e @ B0.T
        w, ok = rule(U); _, S0, S1, n0, n1 = two_regime(U, w, ok)
        lr.append(lr_equal_covariances(S0, S1, n0, n1)[1])
        pl.append(shuffle_placebo(U, rule, n_perm=99, seed=int(rng.integers(1 << 30)))["p_value"] < 0.05)
    return np.mean(pl), np.mean(lr)


def sup_lr(U, trim=0.15):
    n = len(U); best = 0.0
    for b in range(int(trim * n), int((1 - trim) * n) + 1):
        S0 = np.cov(U[:b].T); S1 = np.cov(U[b:].T)
        best = max(best, lr_equal_covariances(S0, S1, b, n - b)[0])
    return best


def main(seed=4906):
    rng = np.random.default_rng(seed)
    print("A. No genuine heteroskedasticity, normal shocks: rejection rates at 5 percent")
    for n, reps in [(300, 300), (1000, 200), (3000, 200)]:
        p, l = cell(rng, n, reps)
        print(f"  n = {n:5d} ({reps} samples) | placebo {p:.3f} | LR test {l:.3f}", flush=True)
    print("B. Genuine heteroskedasticity (Markov state, expected duration 20): placebo / LR rejection rates")
    for n, r, reps in [(300, 4.0, 200), (3000, 2.0, 200)]:
        for name, j in [("dominant shock (e1) volatile", 0), ("minor shock (e2) volatile", 1)]:
            p, l = cell(rng, n, reps, volatile=j, r=r)
            print(f"  n = {n:5d}, variance ratio {r:.0f}, {name:28s} | placebo {p:.3f} | LR test {l:.3f}", flush=True)
    print("C. Break-date search with no break (n = 300, trimming 15 percent, 500 samples): rejection rate")
    from scipy.stats import chi2
    crit = chi2.ppf(0.95, 3)
    for name, df in [("normal", None), ("t5", 5)]:
        rej = np.mean([sup_lr(student_t(rng, 300, 2, df) @ B0.T) > crit for _ in range(500)])
        print(f"  {name:6s} | {rej:.3f}", flush=True)


if __name__ == "__main__":
    main()
