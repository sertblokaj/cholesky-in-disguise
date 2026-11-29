# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""r55: permutation test of a regime contrast with donut regimes in the emerging market panel.
For each country: the statistic is the HAC Wald statistic of E[(w_t - p) vech(u_t u_t' - Sigma)] = 0 with donut
regimes (12-month donut window, median split on the FX residual); its null distribution is obtained by permuting the
dates of the residual matrix jointly (999 permutations) and recomputing the regimes and the statistic. Under the null of
independent and identically distributed residuals the test is exact. Also reports the size of both tests in simulated
i.i.d. data of the panel's length (n = 290, t5 and normal residuals). Run from the archive folder: python3 r55/app_em_perm.py"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(HERE, "..")
for p in ("cases", "r11", "r12", "r47"): sys.path.insert(0, os.path.join(S, p))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from ddregimes import hac_contrast_test, student_t
import emPool, two
def donut_regimes(U):
    v = two.rollvar(U[:, 0], 13, "centered"); ok = np.isfinite(v); v[ok] = (v[ok] * 13 - U[ok, 0] ** 2) / 12
    w = np.zeros(len(U), int); w[ok] = v[ok] > np.median(v[ok]); return w, ok
def stat(U):
    w, ok = donut_regimes(U); return hac_contrast_test(U, w, ok, lags=24)[0]
def perm_p(U, rng, B=999):
    s0 = stat(U); sb = np.array([stat(U[rng.permutation(len(U))]) for _ in range(B)]); return (1 + np.sum(sb >= s0)) / (B + 1), s0
def lagmat(y, p):
    T = len(y); return np.column_stack([np.ones(T - p)] + [y[p - 1 - j: T - 1 - j] for j in range(p)])
if __name__ == "__main__":
    rng = np.random.default_rng(5540)
    print("A. size in simulated i.i.d. data, n = 290, 300 samples (permutation test with 199 permutations)")
    from scipy.stats import chi2
    for name, df in (("normal", None), ("t5", 5)):
        rh, rp = [], []
        for _ in range(300):
            U = student_t(rng, 290, 2, df) @ np.array([[1.0, 0.1], [0.2, 1.0]]).T
            rh.append(stat(U) > chi2.ppf(0.95, 3)); rp.append(perm_p(U, rng, 199)[0] < 0.05)
        print(f"  {name:6s} | HAC chi-square test {np.mean(rh):.3f} | permutation test {np.mean(rp):.3f}", flush=True)
    print("B. countries: permutation p-value of the donut regime contrast (999 permutations)")
    out = []
    for cty, y, regc, SD in emPool.countries():
        p = emPool.bic_p(y); X = lagmat(y, p); Y = y[p:]; U = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
        pv, s0 = perm_p(U, rng); out.append((cty, pv)); print(f"  {cty:4s} | statistic {s0:7.2f} | permutation p-value {pv:.3f}", flush=True)
    sig = [c for c, pv in out if pv < 0.05]
    print(f"countries with p < 0.05: {len(sig)} of {len(out)}: {' '.join(sig)}")
