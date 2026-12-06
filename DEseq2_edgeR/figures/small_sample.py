"""Figure: the local dispersion trend is biased low; small-experiment calibration in simulation and in real null splits with and without batch."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.special import digamma

from colors import COLORS, MARKERS, RESULTS, wilson, HERE

plt.style.use(f"{HERE}/figures.mplstyle")
fig, axd = plt.subplot_mosaic([["A", "B"], ["A", "C"]], figsize=(6.5, 3.6), width_ratios=[1.0, 1.25])
axes = [axd["A"], axd["B"], axd["C"]]

# A: fitted trend / true dispersion by residual df (simulation, true dispersion 0.1)
ax = axes[0]
t = pd.read_csv(f"{RESULTS}/fig_trend_bias.csv")
for name, col, dx in (("DESeq2 parametric", "parametric", -0.25), ("DESeq2 mean", "mean", 0.0),
                      ("DESeq2 local", "local", 0.25)):
    ax.scatter(t["df"] + dx, t[col] / 0.1, color=COLORS[name], marker=MARKERS[name], s=14,
               label=name.replace("DESeq2 ", ""), zorder=3)
k = np.linspace(3.5, 19, 200)
ax.plot(k, np.exp(digamma(k / 2) - np.log(k / 2)), color=COLORS["Reference"], linestyle="--",
        linewidth=1, label="theory")
ax.axhline(1, color=COLORS["Reference"], linestyle=":", linewidth=1)
ax.set_ylim(0, 1.15)
ax.set_xlabel("Residual degrees of freedom (count)")
ax.set_ylabel("Fitted trend / true dispersion (ratio)")
ax.legend(loc="lower right", frameon=False, handletextpad=0.3)
ax.set_title("A", loc="left", fontweight="bold")

# B: DE calls per Bottomly null split (3 vs 3 within strain), without and with batch in the design
ax = axes[1]
s = pd.read_csv(f"{RESULTS}/a9_null_batch.csv")
rows = [("DESeq2_parametric", "~g", "DESeq2 parametric", "parametric, ~g"),
        ("DESeq2_parametric", "~batch+g", "DESeq2 parametric", "parametric, ~batch+g"),
        ("DESeq2_local", "~g", "DESeq2 local", "local, ~g"),
        ("DESeq2_local", "~batch+g", "DESeq2 local", "local, ~batch+g"),
        ("edgeR_QL", "~g", "edgeR QL", "edgeR QL, ~g"),
        ("edgeR_QL", "~batch+g", "edgeR QL", "edgeR QL, ~batch+g")]
rng = np.random.default_rng(1)
for i, (key, des, name, _) in enumerate(rows):
    v = s.loc[(s["method"] == key) & (s["design"] == des), "DE"].to_numpy()
    open_marker = des != "~g"
    ax.scatter(v, i + rng.uniform(-0.2, 0.2, v.size), marker=MARKERS[name], s=12, alpha=0.85, zorder=3,
               facecolors="none" if open_marker else COLORS[name], edgecolors=COLORS[name], linewidths=0.8)
    ax.plot([v.mean()] * 2, [i - 0.32, i + 0.32], color="black", linewidth=1.2)
ax.set_xscale("symlog", linthresh=1)
ax.set_xlim(-0.3, 2000)
ax.set_yticks(range(len(rows)), [r[3] for r in rows])
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_ylabel("Method, design")
ax.set_xlabel("DE calls per split (count)")
ax.set_title("B", loc="left", fontweight="bold")

# C: proportion of null genes with p < 0.01 (simulated 3 vs 3, 8000 genes)
ax = axes[2]
c = pd.read_csv(f"{RESULTS}/fig_null_calibration.csv")
cmap = {"DESeq2 parametric": "DESeq2 parametric", "DESeq2 local": "DESeq2 local",
        "DESeq2 parametric + useT": "DESeq2 + useT", "DESeq2 local + useT": "DESeq2 + useT",
        "edgeR QL": "edgeR QL"}
N = 8000
for i, row in enumerate(c.itertuples()):
    name = cmap[row.method]
    lo, hi = wilson(round(row.p01 * N), N)
    ax.errorbar(row.p01, i, xerr=[[row.p01 - lo], [hi - row.p01]], color=COLORS[name],
                marker=MARKERS[name], capsize=2, linestyle="none")
ax.axvline(0.01, color=COLORS["Reference"], linestyle=":", linewidth=1)
ax.set_yticks(range(len(c)), ["DESeq2 parametric", "DESeq2 local", "parametric + useT", "local + useT", "edgeR QL"])
ax.set_ylabel("Method")
ax.set_ylim(len(c) - 0.5, -0.5)
ax.set_xlim(0, 0.03)
ax.set_xticks([0, 0.01, 0.02, 0.03])
ax.set_xlabel("Null p < 0.01 (proportion)")
ax.set_title("C", loc="left", fontweight="bold")
fig.savefig(f"{HERE}/small_sample.pdf")
