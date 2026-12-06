"""Figure: edgeR 5's estimateDisp() drops the design, so glmQLFit(y) loses the batch term."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from colors import COLORS, RESULTS, HERE

plt.style.use(f"{HERE}/figures.mplstyle")
d = pd.read_csv(f"{RESULTS}/fig_edger_design.csv")
x = -np.log10(d["p_explicit"].to_numpy())
y = -np.log10(d["p_implicit"].to_numpy())
both = d["sig_explicit"].to_numpy() & d["sig_implicit"].to_numpy()
lost = d["sig_explicit"].to_numpy() & ~d["sig_implicit"].to_numpy()
neither = ~d["sig_explicit"].to_numpy() & ~d["sig_implicit"].to_numpy()

fig, ax = plt.subplots(figsize=(3.4, 3.0))
ax.scatter(x[neither], y[neither], s=3, color=COLORS["Reference"], alpha=0.35, linewidths=0,
           rasterized=True)  # not DE: unlabeled background, gray
ax.scatter(x[both], y[both], s=4, color=COLORS["edgeR QL"], marker="v", linewidths=0,
           label=f"DE either way ({both.sum()})", rasterized=True)
ax.scatter(x[lost], y[lost], s=4, color=COLORS["As implemented"], linewidths=0,
           label=f"DE only with the design ({lost.sum()})", rasterized=True)
lim = max(x.max(), y.max()) * 1.05
ax.axline((0, 0), slope=1, color="black", linestyle="--", linewidth=0.8)
ax.set_xlim(0, lim)
ax.set_ylim(0, lim)
ax.set_xlabel("-log10 p, full design (dimensionless)")
ax.set_ylabel("-log10 p, design dropped (dimensionless)")
ax.legend(loc="upper left", frameon=False, markerscale=2.5)
fig.savefig(f"{HERE}/edger_design.pdf")
