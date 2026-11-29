# Direction A, general lag order p: simulation, VAR(p) estimation, echo test for VAR(p), Rigobon,
# and a Bayesian SVAR(p) with Student-t structural shocks, optional variance regimes and an additive-outlier (AO) layer.
#
# Echo for VAR(p): an additive error d in the observed vector at date s adds +d to the residual at s and -A_j d to
# the residual at s+j (j = 1..p), because the contaminated value enters as the j-th lag. A real shock (IO) only moves
# the residual at s. The AO-vs-IO comparison:
#   S_AO = min_d (u_s - d)'W_s(u_s - d) + sum_j (u_{s+j} + A_j d)'W_{s+j}(u_{s+j} + A_j d)
#   S_IO = sum_j u_{s+j}'W_{s+j}u_{s+j}       (the IO explains u_s fully, no echo expected)
#   flag as AO if S_IO - S_AO > chi2_k(level)
import numpy as np
from itertools import permutations
from scipy.stats import chi2


# ----------------------------------------------------------------------------- simulation
def simulate(rng, A_list, B, T, lam=None, n_ao=0, n_io=0, size=5.0, tails="normal", nu=5.0, where="calm"):
    k = B.shape[0]; p = len(A_list)
    reg = (np.arange(T + 1) >= (T + 1) // 2).astype(int) if lam is not None else np.zeros(T + 1, int)
    e = rng.standard_normal((T + 1, k)) if tails == "normal" else rng.standard_t(nu, (T + 1, k)) / np.sqrt(nu / (nu - 2))
    if lam is not None:
        e *= np.where(reg[:, None] == 1, np.sqrt(np.array(lam)), 1.0)
    half = (T + 1) // 2
    pool = np.arange(p + 5, half - p - 3) if (lam is not None and where == "calm") else np.arange(p + 5, T - p - 3)
    pos = rng.choice(pool, n_ao + n_io, replace=False)
    ao, io = np.sort(pos[:n_ao]), np.sort(pos[n_ao:])
    for t in io:
        j = rng.integers(k)
        sc = np.sqrt(lam[j]) if (lam is not None and reg[t]) else 1.0
        e[t, j] = size * sc * rng.choice([-1, 1])
    y = np.zeros((T + 1, k))
    for t in range(p, T + 1):
        y[t] = sum(A_list[j] @ y[t - 1 - j] for j in range(p)) + B @ e[t]
    yo = y.copy(); sd = y.std(0)
    for t in ao:
        j = rng.integers(k)
        yo[t, j] += size * sd[j] * rng.choice([-1, 1])
    return yo, y, reg, ao, io


# ----------------------------------------------------------------------------- VAR(p)
def lagmat(y, p):
    T = len(y)
    return np.column_stack([np.ones(T - p)] + [y[p - 1 - j: T - 1 - j] for j in range(p)])


def var_p(y, p, w=None):
    X = lagmat(y, p); Y = y[p:]
    if w is None:
        b = np.linalg.lstsq(X, Y, rcond=None)[0]
    else:
        sw = np.sqrt(w)[:, None]
        b = np.linalg.lstsq(X * sw, Y * sw, rcond=None)[0]
    k = y.shape[1]
    A_list = [b[1 + j * k: 1 + (j + 1) * k].T for j in range(p)]
    return A_list, Y - X @ b, b


def t_cov(u, nu=4.0, it=30):
    S = np.cov(u.T)
    for _ in range(it):
        q = np.einsum("ij,jk,ik->i", u, np.linalg.inv(S), u)
        w = (nu + u.shape[1]) / (nu + q)
        S = (u * w[:, None]).T @ u / len(u)
    return S


def robust_var_p(y, p, nu=4.0, it=10):
    A_list, U, b = var_p(y, p)
    for _ in range(it):
        q = np.einsum("ij,jk,ik->i", U, np.linalg.inv(np.cov(U.T)), U)
        w = (nu + U.shape[1]) / (nu + q)
        w2 = w.copy()
        for j in range(1, p + 1):              # a row is contaminated if any of its p lags is an outlier
            w2[j:] = np.minimum(w2[j:], w[:-j])
        A_list, U, b = var_p(y, p, w2)
    return A_list, U, b


def echo_clean_p(y, reg, p, alpha=0.001, level=0.95, max_iter=4):
    y = y.copy(); k = y.shape[1]
    thr_big, thr_echo = chi2.ppf(1 - alpha, k), chi2.ppf(level, k)
    flagged = set()
    for _ in range(max_iter):
        A_list, U, _ = robust_var_p(y, p)
        rr = reg[p:]
        W = {r: np.linalg.inv(t_cov(U[rr == r])) for r in np.unique(rr)}
        new = False
        n = len(U)
        for i in range(n - 1):                 # residual i belongs to date s = i + p
            s = i + p
            if s in flagged:
                continue
            Ws = W[rr[i]]
            if U[i] @ Ws @ U[i] < thr_big:
                continue
            Q = Ws.copy(); bvec = Ws @ U[i]; S_io = 0.0
            for j in range(1, p + 1):
                if i + j >= n:
                    break
                Wj = W[rr[i + j]]; Aj = A_list[j - 1]
                Q += Aj.T @ Wj @ Aj; bvec -= Aj.T @ Wj @ U[i + j]
                S_io += U[i + j] @ Wj @ U[i + j]
            d = np.linalg.solve(Q, bvec)
            S_ao = (U[i] - d) @ Ws @ (U[i] - d)
            for j in range(1, p + 1):
                if i + j >= n:
                    break
                r_ = U[i + j] + A_list[j - 1] @ d
                S_ao += r_ @ W[rr[i + j]] @ r_
            if S_io - S_ao > thr_echo:
                y[s] = y[s] - d; flagged.add(s); new = True
        if not new:
            break
    return y, flagged


def rigobon(S1, S2):
    Lc = np.linalg.cholesky(S1); Li = np.linalg.inv(Lc)
    d, V = np.linalg.eigh(Li @ S2 @ Li.T)
    return Lc @ V[:, ::-1]


def match(B, Bh):
    k = B.shape[1]
    Bn = B / np.linalg.norm(B, axis=0); Hn = Bh / np.linalg.norm(Bh, axis=0)
    best, bp = 1e9, None
    for p in permutations(range(k)):
        a = np.mean([np.degrees(np.arccos(min(1.0, abs(Bn[:, j] @ Hn[:, p[j]])))) for j in range(k)])
        if a < best:
            best, bp = a, p
    M = Bh[:, list(bp)]
    M = M * np.sign(np.diag(M))[None, :]
    return best, M


# ----------------------------------------------------------------------------- Bayesian SVAR(p) with AO layer
def gibbs_svar_p(x, reg, p, iters=3000, burn=1000, use_ao=True, nu=5.0, hetero=True, seed=0, psi_mult=6.0,
                 p_prior=(1.0, 30.0)):
    rng = np.random.default_rng(seed)
    T1, k = x.shape
    m_ = 1 + k * p
    r = reg[p:]
    sd = x.std(0)
    Psi = np.diag((psi_mult * sd) ** 2); Psi_inv = np.linalg.inv(Psi); ld_psi = np.linalg.slogdet(Psi)[1]
    y = x.copy(); a = np.zeros_like(x); delta = np.zeros(T1, bool)
    A_list, U, beta = var_p(y, p)
    if hetero:
        Bi = rigobon(np.cov(U[r == 0].T), np.cov(U[r == 1].T))
        Lc = np.linalg.cholesky(np.cov(U[r == 0].T)); Li = np.linalg.inv(Lc)
        d_ = np.sort(np.linalg.eigvalsh(Li @ np.cov(U[r == 1].T) @ Li.T))[::-1]
        lam = np.vstack([np.ones(k), d_])
    else:
        Bi = np.linalg.cholesky(np.cov(U.T)); lam = np.ones((2, k))
    A0 = np.linalg.inv(Bi)
    nT = len(r)
    omega = np.ones((nT, k)); pr = 0.02; step = 0.05; acc = 0
    keepB, keepP, keepA = [], np.zeros(T1), []
    for it in range(iters):
        D = 1.0 / (lam[r] * omega)
        P = np.einsum("ji,tj,jl->til", A0, D, A0)
        Z = lagmat(y, p)
        prec = np.einsum("tij,ta,tb->iajb", P, Z, Z).reshape(k * m_, k * m_) + np.eye(k * m_) / 10.0
        rhs = np.einsum("tij,tj,ta->ia", P, y[p:], Z).reshape(k * m_)
        L = np.linalg.cholesky(prec)
        bvec = np.linalg.solve(prec, rhs) + np.linalg.solve(L.T, rng.standard_normal(k * m_))
        beta = bvec.reshape(k, m_).T
        c = beta[0]; A_list = [beta[1 + j * k: 1 + (j + 1) * k].T for j in range(p)]
        U = y[p:] - Z @ beta

        def lp(A0_):
            E = U @ A0_.T
            return nT * np.linalg.slogdet(A0_)[1] - 0.5 * (E ** 2 * D).sum() - 0.5 * (A0_ ** 2).sum() / 10.0
        cur = lp(A0)
        for _ in range(5):
            prop = A0 + step * rng.standard_normal((k, k))
            lpp = lp(prop)
            if np.log(rng.random()) < lpp - cur:
                A0, cur = prop, lpp; acc += 1
        if it < burn and it % 50 == 49:
            rate = acc / 250; acc = 0
            step *= 1.3 if rate > 0.35 else (0.7 if rate < 0.15 else 1.0)
        E = U @ A0.T
        if hetero:
            for j in range(k):
                e2 = (E[r == 1, j] ** 2 / omega[r == 1, j]).sum()
                lam[1, j] = 1 / rng.gamma(2 + (r == 1).sum() / 2, 1 / (1 + 0.5 * e2))
            order = np.argsort(-lam[1])
            A0 = A0[order]; lam = lam[:, order]; E = E[:, order]; omega = omega[:, order]
        Bi = np.linalg.inv(A0)
        sgn = np.sign(np.diag(Bi)); A0 = A0 * sgn[:, None]; E = E * sgn[None, :]
        omega = 1 / rng.gamma((nu + 1) / 2, 1 / ((nu + E ** 2 / lam[r]) / 2))
        if use_ao:
            D = 1.0 / (lam[r] * omega)
            P = np.einsum("ji,tj,jl->til", A0, D, A0)
            for blk in range(p + 1):
                for s in range(p, T1):
                    if (s - p) % (p + 1) != blk:
                        continue
                    i = s - p
                    ys = y[s].copy(); y[s] = x[s]
                    e0 = x[s] - c - sum(A_list[j] @ y[s - 1 - j] for j in range(p))
                    Q = P[i] + Psi_inv; bb = P[i] @ e0
                    for j in range(1, p + 1):
                        if i + j >= nT:
                            break
                        t2 = s + j
                        ej = y[t2] - c - sum(A_list[q] @ y[t2 - 1 - q] for q in range(p))
                        Aj = A_list[j - 1]
                        Q += Aj.T @ P[i + j] @ Aj; bb -= Aj.T @ P[i + j] @ ej
                    m = np.linalg.solve(Q, bb)
                    lbf = 0.5 * m @ bb - 0.5 * np.linalg.slogdet(Q)[1] - 0.5 * ld_psi
                    z = np.log(pr) - np.log(1 - pr) + lbf
                    prob = 1 / (1 + np.exp(-np.clip(z, -50, 50)))
                    if rng.random() < prob:
                        aa = m + np.linalg.cholesky(np.linalg.inv(Q)) @ rng.standard_normal(k)
                        a[s] = aa; delta[s] = True; y[s] = x[s] - aa
                    else:
                        a[s] = 0.0; delta[s] = False; y[s] = x[s]
                    if it >= burn:
                        keepP[s] += prob
            pr = rng.beta(p_prior[0] + delta[p:].sum(), p_prior[1] + nT - delta[p:].sum())
        if it >= burn:
            keepB.append(np.linalg.inv(A0)); keepA.append(np.array(A_list))
    return np.array(keepB), keepP / max(iters - burn, 1), np.array(keepA)
