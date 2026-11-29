"""P0. Sample, regime covariances against the paper's Table 3, and the headline beta (their sample 1985:3-1999:12)."""
import sys, numpy as np
from data import load, reduced_form
from rs import estimate, beta_triple
ymd, di, ds, Z, sel = load(sys.argv[1])
print("trading days in 1985:3-1999:12: %d (paper: 2,733)" % sel.sum())
T3 = {1: (0.00226, 0.5238, -0.00262, 0.902), 2: (0.00374, 2.4732, 0.02757, 0.031), 3: (0.02326, 4.5422, 0.03907, 0.026), 4: (0.01059, 0.4659, -0.02462, 0.041)}
for ctrl in (True, False):
    U, rows = reduced_form(di, ds, Z, sel, controls=ctrl)
    print("\nREDUCED FORM: 5 lags + constant%s; n = %d; residual sd: i %.2f bp, s %.3f %%; correlation %+.3f" % (
        " + 29 news-surprise controls" if ctrl else "", len(U), 100 * U[:, 0].std(), U[:, 1].std(), np.corrcoef(U.T)[0, 1]))
    for mode in ("centered", "trailing", "lagged"):
        e = estimate(U, mode)
        print("  window %-8s | beta: regimes 1-2-3 %+.4f, 1-2-4 %+.4f, 1-3-4 %+.4f | four-regime QML beta %+.4f, alpha %+.2f" % (
            mode, e["b123"], beta_triple(e["S"], (1, 2, 4)) if all(r in e["S"] for r in (1, 2, 4)) else np.nan,
            beta_triple(e["S"], (1, 3, 4)) if all(r in e["S"] for r in (1, 3, 4)) else np.nan, e["bqml"], e["aqml"]))
        for r in (1, 2, 3, 4):
            S = e["S"][r]; t = T3[r]
            print("     regime %d | share %.3f (paper %.3f) | var i %.5f (%.5f) | var s %.4f (%.4f) | cov %+.5f (%+.5f)" % (r, e["P"][r], t[3], S[0, 0], t[0], S[1, 1], t[1], S[0, 1], t[2]))
