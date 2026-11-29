# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
import numpy as np, sys
from sim2 import *
rng = np.random.default_rng(77)
for d in ["Markov minor x4", "Markov dominant x4", "GARCH t5", "GJR leverage t5", "SV shared t5"]:
    U = draw(rng, d, 400_000); row = []
    for m in ["centered", "lagged", "donut"]:
        w, ok = regimes(U, m); B, *_ = two_regime(U, w, ok); row.append(f"{m} {max_angle(B, B0):5.2f}deg b12 {b12(B):+.3f}")
        # within-regime correlation of the TRUE shocks
    E = U @ np.linalg.inv(B0).T; w, ok = regimes(U, "donut"); ww = w.astype(bool)
    c = [np.corrcoef(E[ok & s].T)[0, 1] for s in (~ww, ww)]
    print(f"{d:18s} n=400k | " + " | ".join(row) + f" | donut within-regime corr(e1,e2) {c[0]:+.4f} / {c[1]:+.4f}", flush=True)
