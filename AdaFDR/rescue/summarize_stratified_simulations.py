#!/usr/bin/env python3
"""Summarize archived simulations by a parameter encoded in the filename."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t


def condition_for(dataset: str, mode: str, fixed: str) -> str:
    if mode == "fixed":
        return fixed
    tokens = dataset.split("_")
    if mode == "pi0":
        return f"pi0={tokens[1]}"
    if mode == "n_tests":
        return f"n={tokens[1]}"
    raise ValueError(f"unknown stratification mode {mode}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_csv", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--mode", choices=["fixed", "pi0", "n_tests"], required=True)
    parser.add_argument("--condition", default="all")
    args = parser.parse_args()

    groups = defaultdict(list)
    timeouts = defaultdict(int)
    with args.input_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            condition = condition_for(row["dataset"], args.mode, args.condition)
            if row.get("status", "ok") != "ok":
                timeouts[condition] += 1
                continue
            groups[(condition, row["method"])].append(row)

    output = []
    for (condition, method), rows in sorted(groups.items()):
        fdp = np.array([float(row["fdp"]) for row in rows])
        power = np.array([float(row["power"]) for row in rows])
        discoveries = np.array([int(row["discoveries"]) for row in rows])
        n_alternatives = np.array([int(row["n_alternatives"]) for row in rows])
        n_tests = np.array([int(row["n_tests"]) for row in rows])
        n = len(rows)
        fdr_se = float(np.std(fdp, ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
        half_width = float(t.ppf(0.975, n - 1) * fdr_se) if n > 1 else float("nan")
        output.append(
            {
                "condition": condition,
                "method": method,
                "completed_replicates": n,
                "fit_timeouts": timeouts[condition],
                "mean_n_tests": float(np.mean(n_tests)),
                "mean_alt_fraction": float(np.mean(n_alternatives / n_tests)),
                "mean_fdp_fdr_estimate": float(np.mean(fdp)),
                "fdr_monte_carlo_se": fdr_se,
                "fdr_t_interval_low": max(0.0, float(np.mean(fdp)) - half_width),
                "fdr_t_interval_high": min(1.0, float(np.mean(fdp)) + half_width),
                "mean_power": float(np.mean(power)),
                "power_monte_carlo_se": float(np.std(power, ddof=1) / np.sqrt(n))
                if n > 1
                else float("nan"),
                "mean_discoveries": float(np.mean(discoveries)),
                "zero_rejection_rate": float(np.mean(discoveries == 0)),
            }
        )

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)


if __name__ == "__main__":
    main()
