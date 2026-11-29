# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Table 6: four-regime rule of Rigobon and Sack without genuine heteroskedasticity. QML estimate against the
symmetric-root prediction tan(0.5 * arcsin(rho)). Normal shocks, no VAR estimated, 30-date centered windows,
threshold mean + 1 s.d., n = 2,000,000 per sample, six independent samples per structure. True structures in raw
units, u1 = e1 + b12 e2, u2 = b21 e1 + e2, with unit shock variances: (b21, b12) = (0.40, -0.60), (0.30, 0.50) and
(0.80, 0.00). Angles are the column angle d of Section 2.5."""
import _setup  # noqa: F401
import numpy as np
from ddregimes import rigobon_sack_regimes, qml, max_angle, symmetric_root


def std_coefs(B, S):
    d = np.sqrt(np.diag(S)); Bs = B / d[:, None]
    c1 = int(np.argmax(np.abs(Bs[0]))); c2 = 1 - c1
    return Bs[1, c1] / Bs[0, c1], Bs[0, c2] / Bs[1, c2]


def main(n=2_000_000, seeds=range(4904, 4910)):
    designs = [("(0.40, -0.60)", np.array([[1.0, -0.6], [0.4, 1.0]])), ("(0.30, 0.50)", np.array([[1.0, 0.5], [0.3, 1.0]])),
               ("(0.80, 0.00)", np.array([[1.0, 0.0], [0.8, 1.0]]))]
    for name, B0 in designs:
        rows = []
        for seed in seeds:
            rng = np.random.default_rng(seed)
            U = rng.standard_normal((n, 2)) @ B0.T; S = np.cov(U.T); rho = S[0, 1] / np.sqrt(S[0, 0] * S[1, 1])
            reg, ok = rigobon_sack_regimes(U, "centered", K=30, k=1.0)
            covs = [np.cov(U[ok & (reg == r)].T) for r in (1, 2, 3, 4)]; shares = [np.mean(reg[ok] == r) for r in (1, 2, 3, 4)]
            B, _ = qml(covs, shares, starts=4)
            c = std_coefs(B, S)
            rows.append((rho, np.tan(0.5 * np.arcsin(rho)), c[0], c[1], max_angle(B, symmetric_root(S)), max_angle(B, B0), shares[0]))
        r = np.array(rows)
        ct = std_coefs(B0, B0 @ B0.T)
        print(f"truth raw {name}, standardised {ct[0]:+.2f} / {ct[1]:+.2f} | rho {r[:, 0].mean():+.3f} | prediction "
              f"{r[:, 1].mean():+.3f} | coefficients, mean of 6 {r[:, 2].mean():+.3f} / {r[:, 3].mean():+.3f} | angle to "
              f"symmetric root mean {r[:, 4].mean():.2f} (range {r[:, 4].min():.2f}-{r[:, 4].max():.2f}) | angle to truth "
              f"{r[:, 5].mean():.1f} | tranquil share {r[:, 6].mean():.3f}", flush=True)


if __name__ == "__main__":
    main()
