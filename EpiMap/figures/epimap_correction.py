"""Figure 1 of the Bits of DNA post on the EpiMap Author Correction: what the
correction changed, and what the authors' own FDR estimates say about the
original results.

The numbers are quoted from the original article, the corrected full text,
Extended Data Fig. 10b (DNase with H3K27ac, the like-for-like baseline for the
flat analysis), and the EpiMap website (https://compbio.mit.edu/epimap/).
Writes epimap_correction.pdf and .png next to this script.

Usage:  python3 figures/epimap_correction.py
"""
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
plt.style.use(HERE / "figures.mplstyle")

# One color, line style and marker per analysis (Okabe-Ito palette).
STYLE = {
    "Module": dict(color="#009E73", linestyle=":", marker="s"),
    "Tree (abstract)": dict(color="#D55E00", linestyle="--", marker="^"),
    "Flat (reported)": dict(color="#0072B2", linestyle="-", marker="o"),
    "DNase + H3K27ac": dict(color="#CC79A7", linestyle="-.", marker="D"),
}
# Traits enriched at FDR < 1% (of 803 GWAS): original 2021, corrected 2025.
TRAITS = {
    "Module": (717, 93),
    "Tree (abstract)": (540, 232),
    "Flat (reported)": (245, 226),
    "DNase + H3K27ac": (164, 196),
}
# Empirical FDR of the original analyses, from the EpiMap website (%).
EMPIRICAL = {"Flat": 38, "Tree": 55, "Module": 80}
CLAIMED = 1.0

fig, (ax_a, ax_b) = plt.subplots(
    1, 2, figsize=(6.5, 2.9), gridspec_kw={"width_ratios": [1.05, 1]}
)

# Panel A: slope chart of trait counts before and after the correction.
label_y = {"Module": 93, "Tree (abstract)": 262, "Flat (reported)": 212,
           "DNase + H3K27ac": 166}
for name, (before, after) in TRAITS.items():
    st = STYLE[name]
    ax_a.plot([0, 1], [before, after], color=st["color"],
              linestyle=st["linestyle"], marker=st["marker"], markersize=5,
              linewidth=1.5)
    ax_a.annotate(f"{before}", (0, before), xytext=(-6, 0),
                  textcoords="offset points", ha="right", va="center",
                  color=st["color"])
    ax_a.annotate(f"{after}  {name}", (1, label_y[name]), xytext=(6, 0),
                  textcoords="offset points", ha="left", va="center",
                  color=st["color"])
ax_a.set_xlim(-0.35, 1.0)
ax_a.set_xticks([0, 1], ["2021\noriginal", "2025\ncorrected"])
ax_a.set_ylim(0, 800)
ax_a.set_ylabel("Traits enriched at FDR < 1% (of 803)")
ax_a.set_xlabel("Version of the paper")
ax_a.set_title("A", loc="left", fontweight="bold")
ax_a.spines["right"].set_visible(False)
ax_a.spines["top"].set_visible(False)

# Panel B: claimed FDR versus the authors' own empirical estimate.
names = list(EMPIRICAL)
ypos = range(len(names))
for y, name in zip(ypos, names):
    est = EMPIRICAL[name]
    ax_b.plot([CLAIMED, est], [y, y], color="#999999", linestyle="-", linewidth=1.2,
              zorder=1)
    ax_b.scatter([CLAIMED], [y], s=30, facecolor="white",
                 edgecolor="#000000", linewidth=1.0, zorder=2)
    ax_b.scatter([est], [y], s=36, color="#000000", marker="o", zorder=3)
    ax_b.annotate(f"{est}%", (est, y), xytext=(0, 7),
                  textcoords="offset points", ha="center", va="bottom")
ax_b.scatter([], [], s=30, facecolor="white", edgecolor="#000000",
             label="Claimed in 2021 (1%)")
ax_b.scatter([], [], s=36, color="#000000", label="Authors' estimate now")
ax_b.set_yticks(list(ypos), names)
ax_b.set_ylim(-0.5, len(names) + 0.6)
ax_b.set_xlim(0, 100)
ax_b.set_xlabel("FDR of enrichment calls (%)")
ax_b.set_ylabel("Original analysis")
ax_b.legend(loc="upper left", frameon=False, handletextpad=0.3)
ax_b.set_title("B", loc="left", fontweight="bold")
ax_b.spines["right"].set_visible(False)
ax_b.spines["top"].set_visible(False)

out = HERE / "epimap_correction"
fig.savefig(out.with_suffix(".pdf"))
fig.savefig(out.with_suffix(".png"), dpi=200)
