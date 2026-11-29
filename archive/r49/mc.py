import numpy as np, sys
from scipy.stats import chi2
B0 = np.array([[1.0, 0.5], [0.3, 1.0]])
CH = np.linalg.cholesky(B0 @ B0.T)

def ang(B, R):
    """largest angle (deg) between matched columns, ignoring sign/scale/order"""
    def a(x, y):
        c = abs(x @ y) / np.linalg.norm(x) / np.linalg.norm(y); return np.degrees(np.arccos(min(1, c)))
    d1 = max(a(B[:, 0], R[:, 0]), a(B[:, 1], R[:, 1])); d2 = max(a(B[:, 0], R[:, 1]), a(B[:, 1], R[:, 0]))
    return min(d1, d2)

def shocks(n, dist, rng):
    if dist == "normal": return rng.standard_normal((n, 2))
    nu = {"t5": 5, "t3": 3}[dist]
    return rng.standard_t(nu, (n, 2)) / np.sqrt(nu / (nu - 2))

def regimes(u1, rule, K=21):
    s = u1 ** 2; n = len(s); c = np.concatenate([[0], np.cumsum(s)])
    if rule == "current": v = s.copy(); ok = np.ones(n, bool)
    elif rule == "centered":
        h = K // 2; v = np.full(n, np.nan)
        v[h:n - h] = (c[K:] - c[:n - K + 1]) / K
    elif rule == "lagged":
        v = np.full(n, np.nan); v[K:] = (c[K:n] - c[:n - K]) / K
    ok = ~np.isnan(v); w = np.zeros(n, bool); w[ok] = v[ok] > np.median(v[ok])
    return w, ok

def two_regime(U, w, ok):
    S0 = np.cov(U[ok & ~w].T); S1 = np.cov(U[ok & w].T)
    L = np.linalg.cholesky(S0); Li = np.linalg.inv(L)
    _, V = np.linalg.eigh(Li @ S1 @ Li.T); return L @ V, S0, S1, (ok & ~w).sum(), (ok & w).sum()

def lr(S0, S1, n0, n1):
    S = (n0 * S0 + n1 * S1) / (n0 + n1)
    st = (n0 + n1) * np.log(np.linalg.det(S)) - n0 * np.log(np.linalg.det(S0)) - n1 * np.log(np.linalg.det(S1))
    return st > chi2.ppf(0.95, 3)

TH = np.linspace(0, np.pi / 2, 181, endpoint=False); C0 = 0.3743
def ica(U):
    S = np.cov(U.T); ev, E = np.linalg.eigh(S); W = E @ np.diag(ev ** -0.5) @ E.T; Z = (U - U.mean(0)) @ W.T
    best, bt = -1, 0
    for t in TH:
        R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]); Y = Z @ R
        g = ((np.log(np.cosh(Y)).mean(0) - C0) ** 2).sum()
        if g > best: best, bt = g, t
    R = np.array([[np.cos(bt), -np.sin(bt)], [np.sin(bt), np.cos(bt)]])
    return np.linalg.inv(W) @ R

if __name__ == "__main__":
    rng = np.random.default_rng(4901)
    print("dist rule n | med ang truth | med ang chol | LR reject | ICA med ang truth")
    for n, reps in [(300, 500), (3000, 300)]:
        for dist in ["normal", "t5", "t3"]:
            icas = None
            for rule in ["current", "centered", "lagged"]:
                at, ac, rj, ai = [], [], [], []
                for r in range(reps):
                    e = shocks(n, dist, rng); U = e @ B0.T
                    w, ok = regimes(U[:, 0], rule)
                    B, S0, S1, n0, n1 = two_regime(U, w, ok)
                    at.append(ang(B, B0)); ac.append(ang(B, CH)); rj.append(lr(S0, S1, n0, n1))
                    if rule == "current": ai.append(ang(ica(U), B0))
                if rule == "current": icas = np.median(ai)
                print(f"{dist:6s} {rule:8s} {n:5d} | {np.median(at):6.1f} [{np.percentile(at,90):5.1f}] | {np.median(ac):6.1f} | {np.mean(rj):5.2f} | {icas:5.1f}", flush=True)
