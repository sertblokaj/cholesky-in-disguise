"""P1. Grid: sample x window x threshold. beta from regimes 1-2-3 (their equation 11) and four-regime QML.
Samples: their period; their period without Oct-Dec 1987 (the crash); 1988-1999; out of sample 2000-2008:11.
Residuals from the full-period reduced form with controls; the excluded quarter is removed after the reduced form."""
import sys, numpy as np
from data import load, reduced_form
from rs import estimate
P = sys.argv[1]
SAMPLES = (("1985:3-1999:12 (their period)", (1985, 3, 1), (1999, 12, 31), None),
           ("same, without Oct-Dec 1987", (1985, 3, 1), (1999, 12, 31), (19871001, 19871231)),
           ("1988-1999", (1988, 1, 1), (1999, 12, 31), None),
           ("2000-2008:11 (out of sample)", (2000, 1, 1), (2008, 11, 30), None))
print("sample | window | regimes 1-2-3 beta at 0.5 / 1 / 2 s.d. | four-regime QML beta at 0.5 / 1 / 2 s.d. | n")
for nm, a, b, drop in SAMPLES:
    ymd, di, ds, Z, sel = load(P, a, b); U, rows = reduced_form(di, ds, Z, sel)
    if drop: keep = ~((ymd[rows] >= drop[0]) & (ymd[rows] <= drop[1])); U = U[keep]
    for mode in ("centered", "trailing", "lagged"):
        E = [estimate(U, mode, k) for k in (0.5, 1.0, 2.0)]
        print("%-32s | %-8s | %+.4f %+.4f %+.4f | %+.4f %+.4f %+.4f | %d" % (nm, mode, *[e["b123"] for e in E], *[e["bqml"] for e in E], len(U)), flush=True)
