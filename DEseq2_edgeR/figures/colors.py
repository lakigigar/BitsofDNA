"""One name-to-color map for every figure of the report (Okabe-Ito palette)."""

COLORS = {
    "DESeq2 parametric": "#0072B2",
    "DESeq2 local": "#D55E00",
    "DESeq2 + useT": "#009E73",
    "DESeq2 mean": "#56B4E9",
    "edgeR QL": "#CC79A7",
    # results produced by a bug (the shipped code path)
    "As implemented": "#E69F00",
    # the correct computation or a reference value
    "Exact MLE": "#000000",
    "Reference": "#999999",
}

MARKERS = {
    "DESeq2 parametric": "o",
    "DESeq2 local": "s",
    "DESeq2 + useT": "^",
    "DESeq2 mean": "D",
    "edgeR QL": "v",
    "As implemented": "o",
    "Exact MLE": "s",
}

import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RESULTS = _os.path.join(HERE, "..", "results")


def wilson(k, n, z=1.96):
    """95% Wilson interval for a binomial proportion k/n."""
    import numpy as np
    k = np.asarray(k, dtype=float)
    p = k / n
    den = 1 + z ** 2 / n
    mid = (p + z ** 2 / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return mid - half, mid + half
