# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Figure 1 of the paper: regression invariance under selection on u1 (normal shocks, current-date median split)."""
import _setup  # noqa: F401
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ddregimes import one_variable_regimes

B0 = np.array([[1.0, 0.5], [0.3, 1.0]])


def main(out=os.path.join(os.path.dirname(__file__), "..", "paper", "figures", "fig1_regression_invariance.png")):
    rng = np.random.default_rng(4903); n = 4000
    e = rng.standard_normal((n, 2)); U = e @ B0.T; w, ok = one_variable_regimes(U, 0, "current"); w = w.astype(bool)
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.2))
    for m, col, lab, ls in [(~w, "0.65", "calm", "-"), (w, "black", "turbulent", "--")]:
        ax[0].plot(U[m, 0], U[m, 1], ".", ms=1.5, color=col, label=lab)
        b = np.polyfit(U[m, 0], U[m, 1], 1); xs = np.linspace(U[m, 0].min(), U[m, 0].max(), 2)
        ax[0].plot(xs, np.polyval(b, xs), ls, color="tab:red" if lab == "calm" else "tab:blue", lw=1.6, label=f"slope {lab}: {b[0]:.2f}")
        ax[1].plot(e[m, 0], e[m, 1], ".", ms=1.5, color=col, label=f"{lab}: corr {np.corrcoef(e[m].T)[0, 1]:+.2f}")
    ax[0].set_xlabel("residual u1 (sorting variable)"); ax[0].set_ylabel("residual u2"); ax[0].set_title("(a) Observed residuals", fontsize=10)
    ax[1].set_xlabel("true shock e1"); ax[1].set_ylabel("true shock e2"); ax[1].set_title("(b) True structural shocks", fontsize=10)
    for a in ax:
        a.legend(frameon=False, fontsize=7.5, markerscale=5, loc="upper left")
    fig.tight_layout(); fig.savefig(out, dpi=220); print("saved", os.path.abspath(out))


if __name__ == "__main__":
    main()
