import numpy as np, matplotlib, sys
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
from mc import B0, regimes
rng = np.random.default_rng(4903); n = 4000
e = rng.standard_normal((n, 2)); U = e @ B0.T; w, ok = regimes(U[:, 0], "current")
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.2))
for m, col, lab in [(~w, "0.65", "calm"), (w, "black", "turbulent")]:
    ax[0].plot(U[m, 0], U[m, 1], ".", ms=1.5, color=col, label=lab)
    b = np.polyfit(U[m, 0], U[m, 1], 1); xs = np.linspace(U[m, 0].min(), U[m, 0].max(), 2)
    ax[0].plot(xs, np.polyval(b, xs), "-" if lab == "calm" else "--", color="tab:red" if lab == "calm" else "tab:blue", lw=1.6, label=f"slope {lab}: {b[0]:.2f}")
    ax[1].plot(e[m, 0], e[m, 1], ".", ms=1.5, color=col, label=f"{lab}: corr {np.corrcoef(e[m].T)[0,1]:+.2f}")
ax[0].set_xlabel("residual u1 (sorting variable)"); ax[0].set_ylabel("residual u2"); ax[0].set_title("(a) Observed residuals", fontsize=10)
ax[1].set_xlabel("true shock e1"); ax[1].set_ylabel("true shock e2"); ax[1].set_title("(b) True structural shocks", fontsize=10)
for a in ax: a.legend(frameon=False, fontsize=7.5, markerscale=5, loc="upper left")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=220)
