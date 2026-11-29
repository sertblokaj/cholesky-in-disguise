# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""r55: coverage of 90 percent stationary-block-bootstrap intervals for b12 (true 0.5) with donut regimes recomputed
in every draw (mean block length 50, 199 draws), versus the same interval for the centered window."""
import sys, numpy as np
from sim2 import draw, regimes, b12, two_regime
def sb_index(rng, n, L=50):
    idx = np.empty(n, int); t = 0
    while t < n:
        s = rng.integers(n); l = rng.geometric(1 / L); k = min(l, n - t); idx[t:t + k] = (s + np.arange(k)) % n; t += k
    return idx
def est(U, m):
    w, ok = regimes(U, m); return b12(two_regime(U, w, ok)[0])
designs = sys.argv[1].split(","); n = int(sys.argv[2]); reps = int(sys.argv[3]); rng = np.random.default_rng(5530 + n)
for d in designs:
    cov = {"centered": [], "donut": []}; wid = {"centered": [], "donut": []}
    for _ in range(reps):
        U = draw(rng, d, n)
        for m in cov:
            bs = [est(U[sb_index(rng, n)], m) for _ in range(199)]; lo, hi = np.percentile(bs, [5, 95])
            cov[m].append(lo <= 0.5 <= hi); wid[m].append(hi - lo)
    print(f"n={n} {d:18s} | " + " | ".join(f"{m}: coverage {np.mean(cov[m]):.2f}, median width {np.median(wid[m]):.3f}" for m in cov), flush=True)
