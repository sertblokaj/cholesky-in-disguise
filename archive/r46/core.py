"""r46 core: stochastic-volatility DGP with correlated volatility, estimators, ICA, and the mechanical-bias correction."""
import numpy as np
from scipy.optimize import minimize_scalar
from rs import regimes, covs, beta_triple
from multi import pham
G0 = 0.37433   # E log cosh(Z), Z standard normal (4,000,000 draws)
def sv_shocks(rng, n, rho_v, sd_logv=0.8, phi=0.98, tdf=5.0, burn=500):
    """two shocks with log-variance AR(1) processes whose innovations have correlation rho_v; t innovations"""
    m = n + burn; sv = sd_logv * np.sqrt(1 - phi ** 2)
    nu = rng.standard_normal((m, 2)); nu[:, 1] = rho_v * nu[:, 0] + np.sqrt(max(1 - rho_v ** 2, 0.0)) * nu[:, 1]
    lv = np.zeros((m, 2))
    for t in range(1, m): lv[t] = phi * lv[t - 1] + sv * nu[t]
    lv = lv[burn:]; h = np.exp(lv); h /= h.mean(0)
    z = rng.standard_normal((n, 2)) if tdf is None else rng.standard_t(tdf, (n, 2)) / np.sqrt(tdf / (tdf - 2))
    return z * np.sqrt(h), lv
def make_U(e, alpha, beta, sd_eps=0.057, sd_eta=1.0):
    eps, eta = e[:, 0] * sd_eps, e[:, 1] * sd_eta; d = 1 - alpha * beta
    return np.column_stack([(eps + beta * eta) / d, (alpha * eps + eta) / d])
def qml(U, mode, k=1.0):
    reg, ok = regimes(U, mode, k); S, P = covs(U[ok], reg[ok]); rs_ = sorted(S)
    W, f = pham([S[r] for r in rs_], [P[r] for r in rs_], starts=3); B = np.linalg.inv(W)
    js = int(np.argmax(np.abs(B[1] / B[0]))); return B[0, js] / B[1, js], B, S
def e1(U, mode, k=1.0):
    reg, ok = regimes(U, mode, k); S, P = covs(U[ok], reg[ok])
    return beta_triple(S) if all(r in S for r in (1, 2, 3)) else np.nan
def ica(U):
    U = U - U.mean(0); w, V = np.linalg.eigh(np.cov(U.T)); Wh = V @ np.diag(w ** -0.5) @ V.T; Z = U @ Wh.T
    def J(th):
        c, s = np.cos(th), np.sin(th); Y = Z @ np.array([[c, s], [-s, c]]).T; return -np.sum((np.mean(np.log(np.cosh(Y)), 0) - G0) ** 2)
    g = np.linspace(0, np.pi / 2, 91); t0 = g[np.argmin([J(t) for t in g])]; th = minimize_scalar(J, bounds=(t0 - .03, t0 + .03), method="bounded").x
    c, s = np.cos(th), np.sin(th); B = np.linalg.inv(np.array([[c, s], [-s, c]]) @ Wh); js = int(np.argmax(np.abs(B[1] / B[0]))); return B[0, js] / B[1, js]
def regime_moments(E, U, mode, k=1.0):
    """second-moment matrices of shocks E inside the regimes defined on residuals U"""
    reg, ok = regimes(U, mode, k); E, reg = E[ok], reg[ok]
    out = {}
    for r in (1, 2, 3, 4):
        m = reg == r
        if m.sum() >= 10: out[r] = (m.mean(), E[m].T @ E[m] / m.sum())
    return out
def corrected(U, mode="centered", k=1.0, nshuf=20, rng=None):
    """Mechanical-bias correction. In the coordinates of the estimated shocks e_hat = A_hat u:
    kappa from the actual regimes (diagonals), m_mech from regimes recomputed on date-shuffled data (off-diagonals),
    then solve [[k12, 1], [1, k21]] (O12, O21) = (m12, m21) and rotate: A_corr = (I + O) A_hat."""
    b, B, S = qml(U, mode, k); A = np.linalg.inv(B); E = U @ A.T
    Ma = regime_moments(E, U, mode, k)
    k12 = sum(p * C[1, 1] / C[0, 0] for p, C in Ma.values()); k21 = sum(p * C[0, 0] / C[1, 1] for p, C in Ma.values())
    m12 = m21 = 0.0
    for _ in range(nshuf):
        idx = rng.permutation(len(U)); Ms = regime_moments(E[idx], U[idx], mode, k)
        m12 += sum(p * C[0, 1] / C[0, 0] for p, C in Ms.values()) / nshuf; m21 += sum(p * C[0, 1] / C[1, 1] for p, C in Ms.values()) / nshuf
    O = np.linalg.solve(np.array([[k12, 1.0], [1.0, k21]]), np.array([m12, m21]))
    Ac = (np.eye(2) + np.array([[0, O[0]], [O[1], 0]])) @ A; Bc = np.linalg.inv(Ac)
    js = int(np.argmax(np.abs(Bc[1] / Bc[0]))); return Bc[0, js] / Bc[1, js], b, (k12 * k21 - 1), (m12, m21)
