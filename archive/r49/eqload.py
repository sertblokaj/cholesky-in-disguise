import numpy as np
from mc import ang, shocks
rng = np.random.default_rng(4904); n = 2_000_000
for B in [np.array([[1, 1], [0.3, 1]]), np.array([[1, 0.5], [0.3, 1]])]:
    CH = np.linalg.cholesky(B @ B.T)
    for dist in ["t3", "t5"]:
        e = shocks(n, dist, rng); U = e @ B.T; s = U[:, 0] ** 2
        for q in [0.5, 0.95, 0.99]:
            w = s > np.quantile(s, q)
            S0 = np.cov(U[~w].T); S1 = np.cov(U[w].T); L = np.linalg.cholesky(S0); Li = np.linalg.inv(L)
            _, V = np.linalg.eigh(Li @ S1 @ Li.T); Bh = L @ V
            print(B[0], dist, "top", round(1 - q, 2), "ang truth %.1f ang chol %.1f" % (ang(Bh, B), ang(Bh, CH)))
