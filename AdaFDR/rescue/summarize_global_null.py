#!/usr/bin/env python3
"""Summarize global-null FDR using Wilson binomial intervals."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from scipy.stats import norm


def wilson(successes: int, trials: int, confidence: float = 0.95):
    z = norm.ppf(0.5 + confidence / 2)
    p = successes / trials
    denominator = 1 + z * z / trials
    centre = (p + z * z / (2 * trials)) / denominator
    half = z * ((p * (1 - p) / trials + z * z / (4 * trials * trials)) ** 0.5) / denominator
    return centre - half, centre + half


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    args = parser.parse_args()

    groups = defaultdict(list)
    failures = []
    for path in args.inputs:
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                if row.get("status", "ok") != "ok":
                    failures.append(row)
                else:
                    groups[row["method"]].append(row)
    output = []
    for method, rows in sorted(groups.items()):
        trials = len(rows)
        successes = sum(int(row["fdp"]) for row in rows)
        low, high = wilson(successes, trials)
        output.append(
            {
                "method": method,
                "replicates": trials,
                "runs_with_any_rejection": successes,
                "global_null_fdr": successes / trials,
                "wilson_95_low": low,
                "wilson_95_high": high,
                "mean_discoveries": sum(int(row["discoveries"]) for row in rows)
                / trials,
                "fit_timeouts": len(failures),
            }
        )
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)


if __name__ == "__main__":
    main()
