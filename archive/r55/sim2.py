# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""r55 sim2: donut window vs centered / lagged, consistency and a HAC-robust test of the regime contrast.
Metrics: median column angle to truth, median |b12 error| (economic unit: impact of shock 2 on variable 1, true 0.5),
rejection rate of the Gaussian LR test and of a HAC Wald test of E[(w_t - p) vech(u_t u_t' - Sigma)] = 0
(Bartlett kernel, lag 2K). Designs include a leverage (GJR) GARCH that violates sign symmetry."""
import sys, os, numpy as np
from scipy.stats import chi2
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src"))
from ddregimes import two_regime, max_angle, lr_equal_covariances, student_t, sv_shocks
B0 = np.array([[1.0, 0.5], [0.3, 1.0]]); K = 21
def roll(q, mode):
    n = len(q); c = np.concatenate([[0.0], np.cumsum(q)]); t = np.arange(n); v = np.full(n, np.nan)
    if mode == "centered" or mode == "donut": a, b = t - K // 2, t - K // 2 + K
    else: a, b = t - K, t
    ok = (a >= 0) & (b <= n); v[ok] = (c[b[ok]] - c[a[ok]]) / K
    if mode == "donut": v[ok] = (v[ok] * K - q[ok]) / (K - 1)
    return v
def regimes(U, mode):
    v = roll(U[:, 0] ** 2, mode); ok = np.isfinite(v); w = np.zeros(len(v), int); w[ok] = v[ok] > np.median(v[ok]); return w, ok
def hac_wald(U, w, ok, L=2 * K):
    X = U[ok]; ww = w[ok].astype(float); p = ww.mean()
    Q = np.column_stack([X[:, 0] ** 2, X[:, 1] ** 2, X[:, 0] * X[:, 1]]); Q = Q - Q.mean(0)
    m = (ww - p)[:, None] * Q; n = len(m); mb = m.mean(0); mc = m - mb
    V = mc.T @ mc / n
    for l in range(1, L + 1):
        G = mc[l:].T @ mc[:-l] / n; V += (1 - l / (L + 1)) * (G + G.T)
    stat = n * mb @ np.linalg.solve(V, mb); return stat > chi2.ppf(0.95, 3)
def markov(rng, n, r, dur=20):
    s = (np.cumsum(rng.random(n) < 1 / dur) + rng.integers(2)) % 2; return np.where(s == 1, np.sqrt(2 * r / (1 + r)), np.sqrt(2 / (1 + r)))
def garch(rng, n, a, g, b, df, burn=500):
    z = student_t(rng, n + burn, 2, df); e = np.zeros_like(z); h = np.ones(2); om = 1 - a - g / 2 - b
    for t in range(n + burn): e[t] = np.sqrt(h) * z[t]; h = om + (a + g * (e[t] < 0)) * e[t] ** 2 + b * h
    return e[burn:]
def b12(B):
    j2 = int(np.argmax(np.abs(B[1] / B[0]))); return B[0, j2] / B[1, j2]
def draw(rng, d, n):
    if d == "iid normal": e = rng.standard_normal((n, 2))
    elif d == "iid t5": e = student_t(rng, n, 2, 5)
    elif d == "Markov minor x4": e = rng.standard_normal((n, 2)); e[:, 1] *= markov(rng, n, 4)
    elif d == "Markov dominant x4": e = rng.standard_normal((n, 2)); e[:, 0] *= markov(rng, n, 4)
    elif d == "GARCH t5": e = garch(rng, n, 0.10, 0.0, 0.88, 5)
    elif d == "GJR leverage t5": e = garch(rng, n, 0.02, 0.16, 0.88, 5)
    elif d == "SV shared t5": e, _ = sv_shocks(rng, n, rho_v=0.5, sd_logv=0.8, phi=0.98, df=5.0)
    return e @ B0.T
if __name__ == "__main__":
    designs = sys.argv[1].split(",") if len(sys.argv) > 1 else ["iid normal", "iid t5", "Markov minor x4", "Markov dominant x4", "GARCH t5", "GJR leverage t5", "SV shared t5"]
    rng = np.random.default_rng(5502)
    for n, reps in [(300, 300), (1000, 200), (3000, 150)]:
        for d in designs:
            out = {m: ([], [], [], []) for m in ["centered", "lagged", "donut"]}
            for _ in range(reps):
                U = draw(rng, d, n)
                for m in out:
                    w, ok = regimes(U, m); B, S0, S1, n0, n1 = two_regime(U, w, ok)
                    out[m][0].append(max_angle(B, B0)); out[m][1].append(abs(b12(B) - 0.5))
                    out[m][2].append(lr_equal_covariances(S0, S1, n0, n1)[1]); out[m][3].append(hac_wald(U, w, ok))
            print(f"n={n:5d} {d:18s} | " + " | ".join(f"{m}: {np.median(a):4.1f}deg b12err {np.median(e):.3f} LR {np.mean(l):.2f} HAC {np.mean(h):.2f}" for m, (a, e, l, h) in out.items()), flush=True)
