# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""r55 horse race: data-chosen two-regime rules (centered, lagged, donut) vs a two-state Markov-switching Gaussian
SVAR estimated by maximum likelihood (Hamilton filter; u_t = B e_t, e_t ~ N(0, I) in state 0 and N(0, diag(l1, l2))
in state 1; parameters B, l1, l2, p00, p11; best of 3 starts) and logcosh ICA. Metric: |b12 - 0.5| (impact of
shock 2 on variable 1 relative to its impact on variable 2) and column angle to the truth."""
import sys, os, numpy as np
from scipy.optimize import minimize
from sim2 import B0, regimes, draw, b12, two_regime, max_angle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src")); from ddregimes import ica
def negll(th, U):
    B = th[:4].reshape(2, 2); dB = np.linalg.det(B)
    if not np.isfinite(dB) or abs(dB) < 1e-10: return 1e12
    l = np.exp(th[4:6]); p00, p11 = 1 / (1 + np.exp(-th[6:8]))
    E = U @ np.linalg.inv(B).T
    lf0 = -0.5 * (E ** 2).sum(1); lf1 = -0.5 * (E[:, 0] ** 2 / l[0] + E[:, 1] ** 2 / l[1]) - 0.5 * np.log(l[0] * l[1])
    mx = np.maximum(lf0, lf1); f0 = np.exp(lf0 - mx); f1 = np.exp(lf1 - mx)
    P = np.array([[p00, 1 - p00], [1 - p11, p11]]); xi = np.array([(1 - p11), (1 - p00)]) / (2 - p00 - p11); ll = 0.0
    for t in range(len(U)):
        pr = xi @ P; d = pr * np.array([f0[t], f1[t]]); s = d.sum()
        if not s > 0: return 1e12
        ll += np.log(s) + mx[t]; xi = d / s
    v = -(ll - len(U) * np.log(abs(dB)))
    return v if np.isfinite(v) else 1e12
def ms_fit(U, rng):
    S = np.cov(U.T); L = np.linalg.cholesky(S); best = None
    for k in range(3):
        a = rng.uniform(0, np.pi) if k else 0.0; R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        B = L @ R; th0 = np.concatenate([B.ravel(), [np.log(2.0), np.log(0.7)], [3.0, 3.0]])
        bnds = [(None, None)] * 4 + [(-4.0, 4.0)] * 2 + [(-6.0, 8.0)] * 2
        r = minimize(negll, th0, args=(U,), method="L-BFGS-B", bounds=bnds, options={"maxiter": 300})
        if best is None or r.fun < best.fun: best = r
    return best.x[:4].reshape(2, 2)
if __name__ == "__main__":
    designs = sys.argv[1].split(","); n = int(sys.argv[2]); reps = int(sys.argv[3]); rng = np.random.default_rng(5503 + n)
    for d in designs:
        res = {m: ([], []) for m in ["centered", "lagged", "donut", "MS-ML", "ICA"]}
        for _ in range(reps):
            U = draw(rng, d, n)
            for m in ["centered", "lagged", "donut"]:
                w, ok = regimes(U, m); B = two_regime(U, w, ok)[0]; res[m][0].append(abs(b12(B) - 0.5)); res[m][1].append(max_angle(B, B0))
            B = ms_fit(U, rng); res["MS-ML"][0].append(abs(b12(B) - 0.5)); res["MS-ML"][1].append(max_angle(B, B0))
            B = ica(U); res["ICA"][0].append(abs(b12(B) - 0.5)); res["ICA"][1].append(max_angle(B, B0))
        print(f"n={n:5d} {d:18s} | " + " | ".join(f"{m}: b12err {np.median(e):.3f} ang {np.median(a):4.1f}" for m, (e, a) in res.items()), flush=True)
