"""M2. Monthly-size check (n = 300). Does the correction (or anything) beat the centered rule when strength is low?
Shocks: stochastic volatility (log-vol s.d. 0.8 or 0.4, persistence 0.95, vol correlation 0.5), t5 innovations, or
no volatility at all. Two structures: near-recursive (like the EM FX-CPI residuals, correlation about 0.1-0.2) and
strongly simultaneous. Regimes: 12-month rolling variance of variable 1, median split. 300 samples per cell.
Reported: median angle to the truth (deg) and mean |pass-through error| (pass-through = B[1,c]/B[0,c], column c = FX shock)."""
import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
from core import sv_shocks
from two import *
from lib import dist
rng = np.random.default_rng(472); REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
def ptB(B): c = fx_col(B); return B[1, c] / B[0, c]
print("structure | volatility | strength (lagged, median) | angle to truth: centered, lagged, corrected, ICA | mean |pass-through error|: centered, lagged, corrected, ICA | true pass-through")
for snm, B0 in (("near-recursive", np.array([[1.0, 0.05], [0.15, 1.0]])), ("simultaneous", np.array([[1.0, 0.4], [0.3, 1.0]]))):
    for vnm, sdv in (("strong (s.d. 0.8)", 0.8), ("weak (s.d. 0.4)", 0.4), ("none", 0.0)):
        R = []
        for _ in range(REPS):
            if sdv > 0: e, _ = sv_shocks(rng, 300, 0.5, sd_logv=sdv, phi=0.95)
            else: e = rng.standard_t(5, (300, 2)) / np.sqrt(5 / 3)
            U = e @ B0.T
            try:
                Bc, w, reg = est(U, "centered"); Bl, wl, regl = est(U, "lagged"); Bk, _, sc = corrected(U, "centered", rng, nshuf=20); Bi, ng = ica_B(U)
                El = U @ np.linalg.inv(Bl).T; ok = regl >= 0; Ml = moments(El[ok], regl[ok])
                sl = sum(q * C[1, 1] / C[0, 0] for q, C in Ml) * sum(q * C[0, 0] / C[1, 1] for q, C in Ml) - 1
                R.append([sl] + [dist(B, B0) for B in (Bc, Bl, Bk, Bi)] + [abs(ptB(B) - ptB(B0)) for B in (Bc, Bl, Bk, Bi)])
            except Exception: pass
        R = np.array(R); m = np.median(R[:, :5], 0); a = np.mean(np.minimum(R[:, 5:], 5), 0)
        print("%-14s | %-17s | %.2f | %4.1f %4.1f %4.1f %4.1f | %.3f %.3f %.3f %.3f | %.2f (n = %d)" % (snm, vnm, m[0], *m[1:], *a, ptB(B0), len(R)), flush=True)
