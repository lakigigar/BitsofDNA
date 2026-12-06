"""Figure: type I error of DESeq2's LRT against ~1, as implemented vs. the exact reduced-model MLE."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from colors import COLORS, MARKERS, RESULTS, wilson, HERE

plt.style.use(f"{HERE}/figures.mplstyle")
d = pd.read_csv(f"{RESULTS}/fig_lrt_typeI.csv")
sigma = d["sf_log_sd"].to_numpy()
n = d["n_genes"].to_numpy()

fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.4))
for ax, alpha, letter in ((axes[0], 0.05, "A"), (axes[1], 0.01, "B")):
    tag = "t05" if alpha == 0.05 else "t01"
    for name, col, ls, dx in (("As implemented", f"{tag}_buggy", "-", -0.012),
                              ("Exact MLE", f"{tag}_exact", "--", 0.012)):
        rate = d[col].to_numpy()
        lo, hi = wilson(np.round(rate * n), n)
        ax.errorbar(sigma + dx, rate, yerr=[rate - lo, hi - rate], color=COLORS[name],
                    marker=MARKERS[name], linestyle=ls, capsize=2, label=name)
    ax.axhline(alpha, color=COLORS["Reference"], linestyle=":", linewidth=1)
    ax.text(1.28, alpha, f"nominal {alpha:g}", va="bottom", ha="right", color="#333333")
    ax.set_xlim(0.2, 1.3)
    ax.set_ylim(0, {0.05: 0.08, 0.01: 0.025}[alpha])
    ax.set_xticks(sigma)
    ax.set_xlabel("SD of log size factors (dimensionless)")
    ax.set_ylabel(f"Type I error at {alpha:g} (proportion)")
    ax.set_title(letter, loc="left", fontweight="bold")
axes[0].legend(loc="lower left", frameon=False)
fig.savefig(f"{HERE}/lrt_typeI.pdf")
