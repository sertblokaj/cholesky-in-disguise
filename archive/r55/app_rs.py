# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""r55 application 1: Rigobon and Sack (2003) on daily US data (Ehrmann-Fratzscher-Rigobon 2011 replication file).
Policy response beta of the 3-month rate to the stock market (percentage points per percent), threshold 1 s.d.,
30-day windows: centered (as Rigobon-Sack), trailing, lagged, and the donut window (centered, excluding date t).
Estimators: RS regimes 1-2-3 closed form, four-regime QML, two-state Markov-switching ML (MS-ML), ICA (regime-free).
Usage: python3 -I app_rs.py <path to ecbdata.csv>"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); R45 = os.path.join(HERE, "..", "r45")
sys.path.insert(0, R45); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import numpy as np
import rs as RS
from data import load, reduced_form
from horse import ms_fit
from ddregimes import ica
def roll(q, K, mode):
    if mode != "donut": return RS_roll(q, K, mode)
    v = RS_roll(q, K, "centered"); ok = np.isfinite(v); v[ok] = (v[ok] * K - q[ok]) / (K - 1); return v
RS_roll = RS.roll; RS.roll = roll
def beta_from_B(B):
    js = int(np.argmax(np.abs(B[1] / B[0]))); return B[0, js] / B[1, js]
path = sys.argv[1]; rng = np.random.default_rng(5510)
samples = [("1985:3-1999:12", (1985, 3, 1), (1999, 12, 31), None), ("without Oct-Dec 1987", (1985, 3, 1), (1999, 12, 31), (19871001, 19871231)),
           ("1988-1999", (1988, 1, 1), (1999, 12, 31), None), ("2000-2008:11", (2000, 1, 1), (2008, 11, 30), None)]
print("sample | RS 1-2-3 beta: centered / trailing / lagged / donut | QML beta: centered / trailing / lagged / donut | MS-ML beta | ICA beta")
for name, a, b, drop in samples:
    ymd, di, ds, Z, sel = load(path, a, b)
    U, rows = reduced_form(di, ds, Z, sel)
    if drop: keep = ~((ymd[rows] >= drop[0]) & (ymd[rows] <= drop[1])); U = U[keep]   # as in r45/p1.py
    r1, r2 = [], []
    for m in ("centered", "trailing", "lagged", "donut"):
        e = RS.estimate(U, m); r1.append(e["b123"]); r2.append(e["bqml"])
    Us = U / U.std(0)                                   # scale for the MS likelihood, map back
    bms = beta_from_B(np.diag(U.std(0)) @ ms_fit(Us, rng)); bica = beta_from_B(ica(U))
    f = lambda x: "  n.a. " if not np.isfinite(x) else f"{x:+.4f}"
    print(f"{name:22s} | " + " / ".join(f(x) for x in r1) + " | " + " / ".join(f(x) for x in r2) + f" | {f(bms)} | {f(bica)}", flush=True)
