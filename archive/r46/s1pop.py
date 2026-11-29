"""S1 (population). Shared volatility: correlation rho_v of the two shocks' log-volatility innovations.
n = 1,000,000; t5 innovations; log-vol sd 0.8, persistence 0.98; true beta = 0.010, alpha = -3.
Reported: corr of log 30-day rolling variances of the two residuals (to place real data: 0.31-0.52),
'both high' share, regime 1-2-3 beta and QML beta for each window, ICA beta."""
import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
from core import *
from rs import roll
rng = np.random.default_rng(461); N = 1_000_000
print("rho_v | corr(log rolling var) | P(both high) / independent | E1 beta: centered, trailing, lagged | QML beta: centered, trailing, lagged | ICA beta")
for rho in (0.0, 0.3, 0.5, 0.7, 0.85, 0.95, 1.0):
    e, lv = sv_shocks(rng, N, rho); U = make_U(e, -3.0, 0.010)
    v = [roll(U[:, j] ** 2, 30, "lagged") for j in (0, 1)]; ok = np.isfinite(v[0]); r = np.corrcoef(np.log(v[0][ok]), np.log(v[1][ok]))[0, 1]
    reg, ok2 = regimes(U, "lagged"); rr = reg[ok2]; both = (rr == 3).mean(); ind = np.isin(rr, (3, 4)).mean() * np.isin(rr, (2, 3)).mean()
    b1 = [e1(U, m) for m in ("centered", "trailing", "lagged")]; b2 = [qml(U, m)[0] for m in ("centered", "trailing", "lagged")]
    print("%.2f | %+.2f | %.3f / %.3f | %+.4f %+.4f %+.4f | %+.4f %+.4f %+.4f | %+.4f" % (rho, r, both, ind, *b1, *b2, ica(U[:200000])), flush=True)
