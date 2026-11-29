"""Q1. Quick check: do the two residuals' volatilities move together (shared variance path = weak identification)?"""
import sys, numpy as np
from data import load, reduced_form
from rs import roll, regimes
P = sys.argv[1]
for nm, a, b, drop in (("1985:3-1999:12", (1985, 3, 1), (1999, 12, 31), None), ("without Oct-Dec 1987", (1985, 3, 1), (1999, 12, 31), (19871001, 19871231)),
                       ("1988-1999", (1988, 1, 1), (1999, 12, 31), None), ("2000-2008:11", (2000, 1, 1), (2008, 11, 30), None)):
    ymd, di, ds, Z, sel = load(P, a, b); U, rows = reduced_form(di, ds, Z, sel); d = ymd[rows]
    if drop: U = U[~((d >= drop[0]) & (d <= drop[1]))]
    out = []
    for mode in ("lagged", "centered"):
        v = [roll(U[:, j] ** 2, 30, mode) for j in (0, 1)]; ok = np.isfinite(v[0]) & np.isfinite(v[1])
        r = np.corrcoef(np.log(v[0][ok]), np.log(v[1][ok]))[0, 1]
        reg, ok2 = regimes(U, mode); rr = reg[ok2]; hi_i = np.isin(rr, (3, 4)); hi_s = np.isin(rr, (2, 3))
        both = (rr == 3).mean(); indep = hi_i.mean() * hi_s.mean()
        out.append("%s: corr(log rolling var) %+.2f, P(both high) %.3f vs %.3f if independent" % (mode, r, both, indep))
    print("%-22s | %s" % (nm, " | ".join(out)))
