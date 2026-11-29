"""T3. Rigobon and Sack (2003), Table 3 (NBER WP 8350): regime covariance matrices of the reduced-form residuals
(interest rate i in percentage points, stock return s in percent) and regime shares. Everything here uses ONLY these
published moments."""
import numpy as np
from multi import *
V = {1: (0.00226, 0.5238, -0.00262, 0.902), 2: (0.00374, 2.4732, 0.02757, 0.031), 3: (0.02326, 4.5422, 0.03907, 0.026), 4: (0.01059, 0.4659, -0.02462, 0.041)}
S = {r: np.array([[v[0], v[2]], [v[2], v[1]]]) for r, v in V.items()}; P = {r: v[3] for r, v in V.items()}
if __name__ == "__main__":
    print("regime | share | sd(i) bp | sd(s) % | correlation | variance ratio to regime 1: i, s")
    for r in S:
        print("  %d | %.3f | %5.2f | %.3f | %+.3f | %5.2f, %5.2f" % (r, P[r], 100 * np.sqrt(S[r][0, 0]), np.sqrt(S[r][1, 1]), S[r][0, 1] / np.sqrt(S[r][0, 0] * S[r][1, 1]), S[r][0, 0] / S[1][0, 0], S[r][1, 1] / S[1][1, 1]))
    Sp = sum(P[r] * S[r] for r in S) / sum(P.values()); rho = Sp[0, 1] / np.sqrt(Sp[0, 0] * Sp[1, 1])
    print("pooled: var(i) %.5f, var(s) %.4f, cov %+.5f, correlation %+.3f; OLS slope of i on s %+.5f; OLS slope of s on i %+.3f" % (Sp[0, 0], Sp[1, 1], Sp[0, 1], rho, Sp[0, 1] / Sp[1, 1], Sp[0, 1] / Sp[0, 0]))
    print("\nReplication of their estimator from the published moments (two shocks change variance across three regimes):")
    print("joint diagonalisation of the two covariance differences; the two roots are the candidate values of beta")
    for trio in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)):
        D1 = S[trio[1]] - S[trio[0]]; D2 = S[trio[2]] - S[trio[0]]; w, Vv = np.linalg.eig(np.linalg.solve(D1, D2)); Vc = D1 @ Vv   # columns of V: D1 h = V-direction
        roots = sorted((Vc[0, j] / Vc[1, j]).real for j in range(2))
        print("  regimes %s: roots (i-response per unit of s) %+.5f and %+.5f   [paper: 1-2-3 0.021386; 1-2-4 0.021051; 1-3-4 0.027292]" % ("-".join(map(str, trio)), *roots))
    print("\nTwo-regime (no common shock) estimates, columns of B as (i, s) impact vectors:")
    for pair in ((1, 2), (1, 3), (1, 4)):
        L = np.linalg.cholesky(S[pair[0]]); Li = np.linalg.inv(L); w, Vv = np.linalg.eigh(Li @ S[pair[1]] @ Li.T); B = L @ Vv
        print("  regimes %d-%d: variance ratios %.2f, %.2f | i per unit s (stock-type shock) %+.5f | s per unit i (rate-type shock) %+.3f" % (*pair, w[0], w[1], *sorted([B[0, j] / B[1, j] for j in range(2)], key=abs)[:1], sorted([B[1, j] / B[0, j] for j in range(2)], key=abs)[0]))
    Cs = [S[r] for r in S]; ps = [P[r] for r in S]; W, f = pham(Cs, ps, starts=12); B = np.linalg.inv(W)
    print("\nFour-regime Gaussian quasi-ML on the published moments (two shocks, no common shock):")
    for j in range(2): print("  shock %d: impact (i, s) direction: i per unit s %+.5f ; s per unit i %+.3f ; variance by regime %s" % (j + 1, B[0, j] / B[1, j], B[1, j] / B[0, j], " ".join("%.2f" % ((W[j] @ S[r] @ W[j]) / (W[j] @ S[1] @ W[j])) for r in S)))
    SR = symroot(Sp); print("Artifact benchmarks from the pooled covariance: symmetric root: i per unit s %+.5f, s per unit i %+.3f; OLS (Cholesky) slopes above" % (SR[0, 1] / SR[1, 1], SR[1, 0] / SR[0, 0]))
