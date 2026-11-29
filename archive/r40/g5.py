"""G5. Finite-sample check of the G4 hump. Gaussian shocks, persistent state (duration 20) multiplies ONE shock's
variance by `ratio`; regimes = 21-date rolling variance of variable 1 above its median. Median over 300 samples of
the shock-space angle between the estimate and the truth (0 = truth, 45 = worst)."""
import numpy as np
from lib import *
rng = np.random.default_rng(45); a = np.array([1.0, 0.5]); B0 = np.array([[1.0, 0.5], [0.3, 1.0]]); A0 = np.linalg.inv(B0); I2 = np.eye(2)
def sim(n, ratio, h):
    s = (np.cumsum(rng.random(n) < 1 / 20) % 2).astype(bool); lo, hi = 2 / (1 + ratio), 2 * ratio / (1 + ratio)
    e = rng.standard_normal((n, 2)); e[:, h] *= np.where(s, np.sqrt(hi), np.sqrt(lo)); return e @ B0.T
def est(U, mode):
    v = rollmean(U[:, 0] ** 2, 21, mode); ok = np.isfinite(v); B, w = rigobon(U[ok], (v[ok] > np.median(v[ok])).astype(int))
    return dist(A0 @ B, I2), w[1] / w[0]
for n in (300, 3000):
    for h, nm in ((1, "shock 2 (minor)"), (0, "shock 1 (dominant)")):
        for mode in ("centered", "lagged"):
            out = []
            for ratio in (1.0, 2.0, 4.0, 8.0, 32.0):
                R = np.array([est(sim(n, ratio, h), mode) for _ in range(300)]); out.append((np.median(R[:, 0]), np.quantile(R[:, 0], 0.9), np.median(R[:, 1])))
            print("n=%4d | het. in %-18s | %-8s | " % (n, nm, mode) + " | ".join("ratio %2.0f: %4.1f [90%%: %4.1f] contrast %.2f" % (r, *o) for r, o in zip((1, 2, 4, 8, 32), out)), flush=True)
