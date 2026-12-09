#!/usr/bin/env python3
"""Summarize replicate-level simulation results with Monte Carlo uncertainty."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    args = parser.parse_args()

    groups = defaultdict(list)
    for path in args.inputs:
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                groups[(float(row["level"]), row["method"])].append(row)

    output = []
    for (level, method), rows in sorted(groups.items()):
        fdp = np.array([float(row["fdp"]) for row in rows])
        power = np.array([float(row["power"]) for row in rows])
        discoveries = np.array([float(row["discoveries"]) for row in rows])
        n = fdp.size
        se = float(np.std(fdp, ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
        half_width = float(t.ppf(0.975, n - 1) * se) if n > 1 else float("nan")
        output.append(
            {
                "level": level,
                "method": method,
                "replicates": n,
                "mean_fdp_fdr_estimate": float(np.mean(fdp)),
                "fdr_monte_carlo_se": se,
                "fdr_t_interval_low": max(0.0, float(np.mean(fdp)) - half_width),
                "fdr_t_interval_high": min(1.0, float(np.mean(fdp)) + half_width),
                "mean_power": float(np.mean(power)),
                "power_monte_carlo_se": float(
                    np.std(power, ddof=1) / np.sqrt(n)
                )
                if n > 1
                else float("nan"),
                "mean_discoveries": float(np.mean(discoveries)),
            }
        )

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)


if __name__ == "__main__":
    main()
