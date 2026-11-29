import numpy as np
from mc import *
rng = np.random.default_rng(4902); n = 2_000_000
print("dist rule | corr(e1,e2) calm, turb | slope u2~u1 calm, turb | resid var calm, turb | var u1 calm, turb")
for dist in ["normal", "t5", "t3"]:
    e = shocks(n, dist, rng); U = e @ B0.T
    for rule in ["current", "centered", "lagged"]:
        w, ok = regimes(U[:, 0], rule)
        out = []
        for m in [ok & ~w, ok & w]:
            E = e[m]; X = U[m]
            c = np.corrcoef(E.T)[0, 1]; S = np.cov(X.T); b = S[0, 1] / S[0, 0]; rv = S[1, 1] - b * S[0, 1]
            out.append((c, b, rv, S[0, 0]))
        print(f"{dist:6s} {rule:8s} | {out[0][0]:+.3f} {out[1][0]:+.3f} | {out[0][1]:.3f} {out[1][1]:.3f} | {out[0][2]:.3f} {out[1][2]:.3f} | {out[0][3]:.3f} {out[1][3]:.3f}")
