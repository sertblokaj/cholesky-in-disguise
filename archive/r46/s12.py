"""S1 + S2 in finite samples (n = 3,000 days, like 1988-1999). True beta = 0.010, alpha = -3, t5 innovations.
Per sample: QML beta with centered and lagged windows; regime 1-2-3 beta (centered); ICA; the shuffle placebo
(30 shuffles, regime 1-2-3 beta, centered); the mechanical-bias corrected QML (20 shuffles).
Also the stock variance ratio (regime 2 / regime 1) actual and shuffled, to compare with real data (actual
3.5-4.0, shuffled 2.3-2.5 in 1988-1999)."""
import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
from core import *
REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 200; rng = np.random.default_rng(462); B0 = 0.010
def vr(U, mode="centered"):
    reg, ok = regimes(U, mode); S, P = covs(U[ok], reg[ok]); return S[2][1, 1] / S[1][1, 1] if 2 in S else np.nan
print("sd log-vol | rho_v | stock var. ratio actual / shuffled | median beta [10th, 90th]: centered QML | lagged QML | ICA | corrected | RMSE x1000: centered, lagged, ICA, corrected | share of samples with actual E1 inside shuffle 10-90 | median strength k12k21-1")
for sdv in (0.5, 0.8):
    for rho in (0.0, 0.5, 0.85):
        R = []
        for _ in range(REPS):
            e, lv = sv_shocks(rng, 3000, rho, sd_logv=sdv); U = make_U(e, -3.0, B0)
            try:
                bc_corr, bc, strength, m = corrected(U, "centered", nshuf=20, rng=rng); bl = qml(U, "lagged")[0]; bi = ica(U)
                b1 = e1(U, "centered"); sh = np.array([e1(U[rng.permutation(3000)], "centered") for _ in range(30)])
                inside = float(np.nanpercentile(sh, 10) <= b1 <= np.nanpercentile(sh, 90))
                vs = np.nanmedian([vr(U[rng.permutation(3000)]) for _ in range(5)])
                R.append((bc, bl, bi, bc_corr, inside, strength, vr(U), vs))
            except Exception as ex: pass
        R = np.array(R); q = lambda c: (np.nanmedian(R[:, c]), np.nanpercentile(R[:, c], 10), np.nanpercentile(R[:, c], 90))
        rm = lambda c: 1000 * np.sqrt(np.nanmean((R[:, c] - B0) ** 2))
        print("%.1f | %.2f | %.2f / %.2f | %+.4f [%+.4f, %+.4f] | %+.4f [%+.4f, %+.4f] | %+.4f [%+.4f, %+.4f] | %+.4f [%+.4f, %+.4f] | %.2f %.2f %.2f %.2f | %.2f | %.3f (n = %d)" % (
            sdv, rho, np.nanmedian(R[:, 6]), np.nanmedian(R[:, 7]), *q(0), *q(1), *q(2), *q(3), rm(0), rm(1), rm(2), rm(3), np.nanmean(R[:, 4]), np.nanmedian(R[:, 5]), len(R)), flush=True)
