# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""r55 application 2: monthly emerging-market panel (25 countries, FX change and CPI inflation, 2000-2025).
Exchange-rate pass-through (CPI response per unit FX response to an FX shock) by the two-regime estimator with
regimes from the 12/13-month rolling variance of the FX residual (median split): centered (13 months, includes t),
lagged (12 months before t) and donut (the centered window without t, 12 months); plus two-state Markov-switching ML
and ICA. Also the HAC Wald test of a regime contrast with donut regimes."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(HERE, "..")
for p in ("cases", "r11", "r12", "r47"): sys.path.insert(0, os.path.join(S, p))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import emPool, two
from horse import ms_fit
from sim2 import hac_wald
def rollvar(x, K, mode):
    if mode != "donut": return ROLL(x, K, mode)
    v = ROLL(x, 13, "centered"); ok = np.isfinite(v); v[ok] = (v[ok] * 13 - x[ok] ** 2) / 12; return v
ROLL = two.rollvar; two.rollvar = rollvar
def lagmat(y, p):
    T = len(y); return np.column_stack([np.ones(T - p)] + [y[p - 1 - j: T - 1 - j] for j in range(p)])
rng = np.random.default_rng(5520); R = []
print("cty | pass-through: centered / lagged / donut / MS-ML / ICA | HAC test (donut regimes) rejects")
for cty, y, regc, SD in emPool.countries():
    p = emPool.bic_p(y); X = lagmat(y, p); Y = y[p:]; U = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
    pts = [two.pt(two.est(U, m)[0], SD) for m in ("centered", "lagged", "donut")]
    sd = U.std(0); Bms = np.diag(sd) @ ms_fit(U / sd, rng); pts.append(two.pt(Bms, SD)); pts.append(two.pt(two.ica_B(U)[0], SD))
    reg = two.regime(U, "donut"); ok = reg >= 0; h = hac_wald(U, np.where(ok, reg, 0), ok, L=24)
    R.append(pts + [h]); print(f"{cty:4s} | " + " / ".join(f"{x:+.3f}" for x in pts) + f" | {bool(h)}", flush=True)
R = np.array(R, float); names = ["centered", "lagged", "donut", "MS-ML", "ICA"]
print("median pass-through: " + ", ".join(f"{n} {np.median(R[:, i]):+.3f}" for i, n in enumerate(names)))
print("median |centered - donut| %.3f; countries where centered and donut differ in sign: %d of %d; HAC rejections (donut): %d" % (
    np.median(abs(R[:, 0] - R[:, 2])), int(np.sum(np.sign(R[:, 0]) != np.sign(R[:, 2]))), len(R), int(R[:, 5].sum())))
print("median |donut - ICA| %.3f, median |centered - ICA| %.3f, median |MS-ML - ICA| %.3f" % (np.median(abs(R[:, 2] - R[:, 4])), np.median(abs(R[:, 0] - R[:, 4])), np.median(abs(R[:, 3] - R[:, 4]))))
