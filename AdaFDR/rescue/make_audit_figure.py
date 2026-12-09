#!/usr/bin/env python3
"""Summarize the simulation results and the global-null bound for Algorithm 1."""

from __future__ import annotations

from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "rescue" / "results"
OUT = ROOT / "figures"

BH = "BH"
RELEASED = "released_v0.1.7_fast"
RESCUE = "authors_shape_theorem_c0=0.01"

COLORS = {
    "bh": "#000000",
    "released": "#D55E00",
    "rescue_a": "#0072B2",
    "algorithm": "#009E73",
    "grid": "#EEEEEE",
    "bad_fill": "#D55E00",
}


def read_csv(name: str) -> pd.DataFrame:
    return pd.read_csv(RESULTS / name)


def style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=3, width=0.7)
    ax.grid(axis="y", color=COLORS["grid"], linewidth=0.55, alpha=0.65)
    ax.set_axisbelow(True)


def panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.13,
        1.05,
        label,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="baseline",
        ha="left",
    )


def method_row(df: pd.DataFrame, method: str) -> pd.Series:
    rows = df.loc[df["method"].eq(method)]
    if len(rows) != 1:
        raise ValueError(f"Expected one row for {method!r}; found {len(rows)}")
    return rows.iloc[0]


def panel_global_null(ax: plt.Axes) -> None:
    data = read_csv("global_null_n2000_reps199_summary.csv")
    methods = [BH, RELEASED, RESCUE]
    labels = ["BH", "Released\nv0.1.7", "Rescue\n$c_0=0.01$"]
    colors = [COLORS["bh"], COLORS["released"], COLORS["rescue_a"]]
    points = [method_row(data, method) for method in methods]
    y = np.array([row["global_null_fdr"] for row in points], dtype=float)
    lo = np.array([row["wilson_95_low"] for row in points], dtype=float)
    hi = np.array([row["wilson_95_high"] for row in points], dtype=float)
    numerators = [int(row["runs_with_any_rejection"]) for row in points]
    denominators = [int(row["replicates"]) for row in points]

    np.testing.assert_allclose(y[1], 41 / 199)

    x = np.arange(len(methods))
    ax.axhspan(0.10, 0.30, color=COLORS["bad_fill"], alpha=0.13, zorder=0)
    ax.axhline(0.10, color="black", linestyle=(0, (4, 3)), linewidth=1.0)
    for i in range(len(methods)):
        ax.errorbar(
            x[i],
            y[i],
            yerr=np.array([[y[i] - lo[i]], [hi[i] - y[i]]]),
            fmt=["o", "^", "s"][i],
            color=colors[i],
            markeredgecolor="white",
            markeredgewidth=0.6,
            markersize=7.5,
            elinewidth=1.5,
            capsize=3,
            zorder=3,
        )
        ax.text(
            x[i],
            hi[i] + 0.017,
            f"{numerators[i]}/{denominators[i]}",
            color=colors[i],
            ha="center",
            va="bottom",
            fontsize=8,
            fontweight="bold" if i == 1 else "normal",
        )
    ax.text(2.25, 0.104, r"nominal $\alpha=0.10$", fontsize=8, va="bottom", ha="right")
    ax.set_xticks(x, labels)
    ax.set_xlim(-0.27, 2.29)
    ax.set_ylim(-0.008, 0.30)
    ax.set_yticks([0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30])
    ax.set_ylabel("Global-null FDR (proportion)")
    ax.set_xlabel("Method")
    ax.set_title("Global-null simulation", loc="left", fontweight="bold", pad=8)
    style_axis(ax)
    panel_label(ax, "a")


def load_power_panel() -> pd.DataFrame:
    specifications = [
        ("Dense", "generated_1d_seeds_10_209_summary.csv", "level", 0.1),
        ("Weak dep.", "generated_weak_dependence_summary.csv", None, None),
        ("Strong dep.", "generated_strong_dependence_summary.csv", None, None),
        ("Sparse", "varying_pi0_summary.csv", "condition", "pi0=0.95"),
        (r"$N=500$", "varying_n_summary.csv", "condition", "n=500"),
    ]
    rows: list[dict[str, float | int | str]] = []
    for setting, filename, selector, value in specifications:
        data = read_csv(filename)
        if selector is not None:
            if isinstance(value, float):
                data = data.loc[np.isclose(data[selector].astype(float), value)]
            else:
                data = data.loc[data[selector].eq(value)]
        for method, method_label in [(BH, "BH"), (RESCUE, "Rescue")]:
            row = method_row(data, method)
            replicates = int(row.get("replicates", row.get("completed_replicates", 0)))
            rows.append(
                {
                    "setting": setting,
                    "method": method_label,
                    "fdr": float(row["mean_fdp_fdr_estimate"]),
                    "fdr_se": float(row["fdr_monte_carlo_se"]),
                    "power": float(row["mean_power"]),
                    "power_se": float(row["power_monte_carlo_se"]),
                    "replicates": replicates,
                }
            )
    return pd.DataFrame(rows)


def panel_power_cost(ax: plt.Axes) -> None:
    data = load_power_panel()
    expected = {
        "Dense": ((0.0891903, 0.293865), (0.1017234, 0.348029)),
        "Weak dep.": ((0.0897240, 0.195934), (0.1055674, 0.269386)),
        "Strong dep.": ((0.0892164, 0.199349), (0.0979260, 0.260637)),
        "Sparse": ((0.0937834, 0.182354), (0.0, 0.0)),
        r"$N=500$": ((0.0822425, 0.574426), (0.1296806, 0.601215)),
    }
    point_labels = {
        "Dense": ("Dense", 0.003, 0.014),
        "Weak dep.": (None, 0, 0),
        "Strong dep.": ("Weak/strong dep.", 0.010, 0.010),
        "Sparse": (None, 0, 0),
        r"$N=500$": (r"BH, $N=500$", -0.065, -0.069),
    }
    ax.axvspan(0.10, 0.18, color=COLORS["bad_fill"], alpha=0.13, zorder=0)
    ax.axvline(0.10, color="black", linestyle=(0, (4, 3)), linewidth=0.9)
    for setting in expected:
        subset = data.loc[data["setting"].eq(setting)].set_index("method")
        bh = subset.loc["BH"]
        rescue = subset.loc["Rescue"]
        np.testing.assert_allclose(
            subset.loc[["BH", "Rescue"], ["fdr", "power"]],
            expected[setting],
            rtol=2e-5,
        )
        ax.annotate(
            "",
            xy=(rescue["fdr"], rescue["power"]),
            xytext=(bh["fdr"], bh["power"]),
            arrowprops=dict(arrowstyle="-", color="#999999", lw=1.1, shrinkA=5, shrinkB=5),
            zorder=1,
        )
        for row, color, marker in [
            (bh, COLORS["bh"], "o"),
            (rescue, COLORS["rescue_a"], "s"),
        ]:
            ax.errorbar(
                row["fdr"],
                row["power"],
                xerr=2 * row["fdr_se"],
                yerr=2 * row["power_se"],
                fmt=marker,
                color=color,
                markeredgecolor="white",
                markeredgewidth=0.45,
                markersize=5.3,
                elinewidth=0.7,
                capsize=1.6,
                alpha=0.95,
                zorder=3,
            )
        label, dx, dy = point_labels[setting]
        if label is not None:
            ax.text(bh["fdr"] + dx, bh["power"] + dy, label, fontsize=8,
                    ha="left", va="center",
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.80, pad=0.35))
        if setting == "Sparse":
            ax.annotate(
                "BH, sparse",
                xy=(bh["fdr"], bh["power"]),
                xytext=(0.114, 0.155),
                color=COLORS["bh"],
                fontsize=8,
                ha="left",
                va="center",
                arrowprops=dict(arrowstyle="-", color=COLORS["bh"], lw=0.75, shrinkB=4),
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.25),
                zorder=4,
            )
            ax.annotate(
                "Rescue,\nsparse",
                xy=(rescue["fdr"], rescue["power"]),
                xytext=(0.018, 0.042),
                color=COLORS["rescue_a"],
                fontsize=8,
                ha="left",
                va="center",
                arrowprops=dict(arrowstyle="-", color=COLORS["rescue_a"], lw=0.75),
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.25),
                zorder=4,
            )
        if setting == r"$N=500$":
            ax.text(
                0.17,
                rescue["power"] + 0.028,
                r"Rescue, $N=500$",
                color=COLORS["rescue_a"],
                fontsize=8,
                ha="right",
                va="center",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.25),
                zorder=4,
            )
    legend = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COLORS["bh"],
               markeredgecolor="white", markersize=6, label="BH"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=COLORS["rescue_a"],
               markeredgecolor="white", markersize=6, label=r"Rescue ($c_0=0.01$)"),
    ]
    ax.legend(
        handles=legend,
        loc="lower right",
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.92,
        fontsize=8,
        handletextpad=0.4,
    )
    ax.set_xlim(-0.005, 0.175)
    ax.set_ylim(-0.015, 0.67)
    ax.set_xlabel("Empirical FDR (proportion)")
    ax.set_ylabel("Power (proportion)")
    ax.set_title("FDR and power across settings", loc="left", fontweight="bold", pad=8)
    style_axis(ax)
    panel_label(ax, "b")


def panel_algorithm_bound(ax: plt.Axes) -> None:
    bounds = [0.50, 0.75]
    # Reported estimates from 20,000 replicates of two 500-test folds.
    estimates = [0.502, 0.750]
    ax.axhline(0.10, color="black", linestyle=(0, (4, 3)), linewidth=0.9)
    ax.bar([0, 1], bounds, width=0.52, color=COLORS["algorithm"], label="Lower bound")
    ax.plot([0, 1], estimates, "o", color="black", markeredgecolor="white",
            markersize=6, label="Simulation", zorder=3)
    for position, bound in enumerate(bounds):
        ax.text(position, bound - 0.075, f"≥ {bound:.0%}", ha="center")
    for position, estimate in enumerate(estimates):
        ax.text(position, estimate + 0.027, f"{estimate:.3f}", ha="center")
    ax.text(0.5, 0.12, r"$\alpha=0.10$", ha="center")
    ax.set_xticks([0, 1], ["One testing fold", "Union of both folds\n(constant shape)"])
    ax.set_xlabel("Rejection set")
    ax.set_ylabel("Global-null FDR (proportion)")
    ax.set_ylim(0, 0.87)
    ax.set_title("Algorithm 1: global-null lower bounds", loc="left", fontweight="bold", pad=8)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], loc="upper left", frameon=False)
    style_axis(ax)
    panel_label(ax, "c")


def panel_linked_pairs(ax: plt.Axes) -> None:
    pattern = re.compile(r"rho=(\S+).*?released_FDR=(\S+)\s+SE=(\S+)")
    ax.axhline(0.10, color="black", linestyle=(0, (4, 3)), linewidth=0.9)
    for setting, label, marker, linestyle, fill in [
        ("dense", "One-third alternatives", "^", "-", COLORS["released"]),
        ("sparse", "5% alternatives", "o", "--", "white"),
    ]:
        log = RESULTS / f"dependence_counterexample_{setting}_reps20.txt"
        estimates = [(float(rho), float(fdr), float(se))
                     for rho, fdr, se in pattern.findall(log.read_text())]
        rho, fdr, se = np.array(estimates).T
        np.testing.assert_allclose(rho, [0, 0.5, 0.9])
        ax.errorbar(
            rho, fdr, yerr=2 * se, label=label, marker=marker, linestyle=linestyle,
            color=COLORS["released"], markerfacecolor=fill, capsize=3,
        )
    ax.set_xticks([0, 0.5, 0.9])
    ax.set_xlim(-0.08, 0.98)
    ax.set_ylim(0, 0.74)
    ax.set_xlabel("Within-pair score correlation")
    ax.set_ylabel("Empirical FDR (proportion)")
    ax.set_title("Released fast mode: linked pairs", loc="left", fontweight="bold", pad=8)
    ax.legend(loc="upper left", frameon=False)
    style_axis(ax)
    panel_label(ax, "d")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.titlesize": 9.2,
            "axes.labelsize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(6.5, 5.95), constrained_layout=True)
    fig.set_constrained_layout_pads(w_pad=0.035, h_pad=0.035, wspace=0.08, hspace=0.10)
    panel_global_null(axes[0, 0])
    panel_power_cost(axes[0, 1])
    panel_algorithm_bound(axes[1, 0])
    panel_linked_pairs(axes[1, 1])

    stem = OUT / "adafdr_audit_summary"
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
