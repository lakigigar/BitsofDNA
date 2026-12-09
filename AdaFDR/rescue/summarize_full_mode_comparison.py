#!/usr/bin/env python3
"""Summarize paired AdaFDR v0.1.7 full-versus-fast comparisons."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np


def array(rows: list, field: str) -> np.ndarray:
    result = []
    for row in rows:
        try:
            value = float(row[field])
        except (KeyError, ValueError):
            continue
        if np.isfinite(value):
            result.append(value)
    return np.asarray(result, dtype=float)


def mean(rows: list, field: str) -> float:
    values = array(rows, field)
    return float(np.mean(values)) if values.size else float("nan")


def paired_delta(rows: list, full_field: str, fast_field: str) -> tuple:
    full = array(rows, full_field)
    fast = array(rows, fast_field)
    if not full.size or full.size != fast.size:
        return float("nan"), float("nan")
    delta = full - fast
    se = (
        float(np.std(delta, ddof=1) / np.sqrt(delta.size))
        if delta.size > 1
        else 0.0
    )
    return float(np.mean(delta)), se


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_csv", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--condition", required=True)
    args = parser.parse_args()

    groups = defaultdict(list)
    timeouts = 0
    with args.input_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row["status"] != "ok":
                timeouts += 1
                continue
            groups[row["method"]].append(row)

    output = []
    for method, rows in sorted(groups.items()):
        delta_fdp, delta_fdp_se = paired_delta(rows, "full_fdp", "fast_fdp")
        delta_power, delta_power_se = paired_delta(
            rows, "full_power", "fast_power"
        )
        delta_r = array(rows, "delta_discoveries")
        output.append(
            {
                "condition": args.condition,
                "method": method,
                "completed_datasets": len(rows),
                "fit_timeouts": timeouts,
                "mean_fast_fit_seconds": mean(rows, "fast_fit_seconds"),
                "mean_full_fit_seconds": mean(rows, "full_fit_seconds"),
                "mean_fold_log_shape_rms": (
                    mean(rows, "fold_1_log_shape_rms")
                    + mean(rows, "fold_2_log_shape_rms")
                )
                / 2,
                "mean_fast_discoveries": mean(rows, "fast_discoveries"),
                "mean_full_discoveries": mean(rows, "full_discoveries"),
                "mean_full_minus_fast_discoveries": (
                    float(np.mean(delta_r)) if delta_r.size else float("nan")
                ),
                "mean_absolute_discovery_change": (
                    float(np.mean(np.abs(delta_r)))
                    if delta_r.size
                    else float("nan")
                ),
                "full_more_discoveries_fraction": (
                    float(np.mean(delta_r > 0))
                    if delta_r.size
                    else float("nan")
                ),
                "mean_fast_fdp": mean(rows, "fast_fdp"),
                "mean_full_fdp": mean(rows, "full_fdp"),
                "mean_paired_fdp_change": delta_fdp,
                "paired_fdp_change_se": delta_fdp_se,
                "mean_fast_power": mean(rows, "fast_power"),
                "mean_full_power": mean(rows, "full_power"),
                "mean_paired_power_change": delta_power,
                "paired_power_change_se": delta_power_se,
                "mean_decision_jaccard": mean(rows, "decision_jaccard"),
            }
        )

    if not output:
        raise RuntimeError("no completed comparisons")
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)


if __name__ == "__main__":
    main()
