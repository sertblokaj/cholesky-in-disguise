"""M1. Monthly emerging-market panel (FX change and CPI inflation, 2000-2025; r12 loader; 25 countries).
Regimes: 12-month rolling variance of the FX residual above its median (centered 13 / lagged 12 months).
Per country: identification strength, mechanical share of the variance contrast, kurtosis, and the FX pass-through
(CPI response per unit of FX response, FX shock) by centered, lagged, corrected and ICA; angle to Cholesky(FX first)."""
import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
S = "."
for p in (S + "/cases", S + "/r11", S + "/r12"): sys.path.insert(0, p)
import emPool
from two import *
from lib import dist, chol_order
rng = np.random.default_rng(471)
def lagmat(y, p):
    T = len(y); return np.column_stack([np.ones(T - p)] + [y[p - 1 - j: T - 1 - j] for j in range(p)])
rows = []
print("cty | n | kurt FX, CPI | var. ratio actual / shuffled (mech. share) | strength (lagged) | strength (centered) | pass-through: centered, lagged, corrected, ICA | angle to Chol(FX first): centered, corrected, ICA | ICA non-Gaussianity")
for cty, y, regc, SD in emPool.countries():
    p = emPool.bic_p(y); X = lagmat(y, p); Y = y[p:]; U = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]; n = len(U)
    k = [np.mean((x - x.mean()) ** 4) / np.var(x) ** 2 - 3 for x in U.T]
    Bc, wc, regc_ = est(U, "centered"); Bl, wl, regl = est(U, "lagged")
    vs = np.median([est(U[rng.permutation(n)], "centered")[1][1] / est(U[rng.permutation(n)], "centered")[1][0] for _ in range(1)])
    sh = [];
    for _ in range(40):
        Us = U[rng.permutation(n)]; ws = est(Us, "centered")[1]; sh.append(ws[1] / ws[0])
    va, vsh = wc[1] / wc[0], np.median(sh); mech = (vsh - 1) / (va - 1)
    El = U @ np.linalg.inv(Bl).T; okl = regl >= 0; Ml = moments(El[okl], regl[okl])
    sl = sum(q * C[1, 1] / C[0, 0] for q, C in Ml) * sum(q * C[0, 0] / C[1, 1] for q, C in Ml) - 1
    Bcorr, _, sc = corrected(U, "centered", rng)
    Bi, ng = ica_B(U); C0 = chol_order(np.cov(U.T), [0, 1])
    r = dict(cty=cty, n=n, k=k, va=va, vsh=vsh, mech=mech, sl=sl, sc=sc, pc=pt(Bc, SD), pl=pt(Bl, SD), pk=pt(Bcorr, SD), pi=pt(Bi, SD),
             ac=dist(Bc, C0), ak=dist(Bcorr, C0), ai=dist(Bi, C0), ng=ng, dck=dist(Bc, Bcorr), dci=dist(Bc, Bi), dcl=dist(Bc, Bl))
    rows.append(r)
    print("%s | %d | %4.1f %4.1f | %.2f / %.2f (%.2f) | %.2f | %.2f | %+.3f %+.3f %+.3f %+.3f | %4.1f %4.1f %4.1f | %.4f" % (
        cty, n, *k, va, vsh, mech, sl, sc, r["pc"], r["pl"], r["pk"], r["pi"], r["ac"], r["ak"], r["ai"], ng), flush=True)
g = lambda key: np.array([r[key] for r in rows])
print("\nMEDIANS over %d countries:" % len(rows))
print("  excess kurtosis FX %.1f, CPI %.1f" % (np.median([r["k"][0] for r in rows]), np.median([r["k"][1] for r in rows])))
print("  variance ratio actual %.2f, shuffled %.2f, mechanical share %.2f (share of countries with mech. share > 0.5: %.2f)" % (np.median(g("va")), np.median(g("vsh")), np.median(g("mech")), np.mean(g("mech") > 0.5)))
print("  identification strength: lagged regimes %.2f, centered regimes %.2f (daily US data: 0.38-0.49)" % (np.median(g("sl")), np.median(g("sc"))))
print("  angle to Chol(FX first): centered %.1f, corrected %.1f, ICA %.1f deg" % (np.median(g("ac")), np.median(g("ak")), np.median(g("ai"))))
print("  angle between centered and: corrected %.1f, ICA %.1f, lagged %.1f deg" % (np.median(g("dck")), np.median(g("dci")), np.median(g("dcl"))))
print("  pass-through: centered %.3f, lagged %.3f, corrected %.3f, ICA %.3f" % tuple(np.median(g(x)) for x in ("pc", "pl", "pk", "pi")))
print("  Spearman across countries: strength (lagged) vs |centered - corrected| angle: %.2f; mech. share vs same: %.2f" % (
    __import__("scipy.stats", fromlist=["spearmanr"]).spearmanr(g("sl"), g("dck"))[0], __import__("scipy.stats", fromlist=["spearmanr"]).spearmanr(g("mech"), g("dck"))[0]))
np.save("m1.npy", np.array([[r[k_] for k_ in ("n", "va", "vsh", "mech", "sl", "sc", "pc", "pl", "pk", "pi", "ac", "ak", "ai", "ng", "dck", "dci", "dcl")] for r in rows]))
