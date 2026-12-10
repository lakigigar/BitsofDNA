"""Reproduce the numbers in the Bits of DNA post on the EpiMap Author Correction
that are computed from the authors' revised enrichment tables.

Tables (download with download_data.sh, or pass --data-dir):
  gwas_results_hg_snpcentric.epigenomes.tsv.gz   flat (per-biosample) analysis
  tree_cons_snpcentric_enrichments.reduced.tsv    tree analysis

Usage:  python3 epimap_checks.py [--data-dir DIR]
"""
import argparse
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
FLAT = "gwas_results_hg_snpcentric.epigenomes.tsv.gz"
TREE = "tree_cons_snpcentric_enrichments.reduced.tsv"


def bh(p):
    """Benjamini-Hochberg adjusted P values over all entries of p."""
    n = len(p)
    order = np.argsort(p)
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1)
    return out


def hypergeom_p(df):
    """P(X >= k): population = catalog lead SNPs (totsnp), successes = catalog
    SNPs captured by the enhancer set (totcls), draws = the GWAS's lead SNPs
    (totuid), k = the GWAS's lead SNPs captured by the set (nsnp)."""
    return hypergeom.sf(df.nsnp - 1, df.totsnp, df.totcls, df.totuid)


def trait_name(uid):
    """GWAS identifiers are 'PMID - trait'; drop the PMID, ignore case."""
    return re.sub(r"^\d+ - ", "", uid).strip().lower()


def section(title):
    print(f"\n== {title}")


def disease(flat, tree, label, pattern):
    section(label)
    for name, df in [("flat", flat), ("tree", tree)]:
        d = df[df.uid.str.contains(pattern, case=False, regex=True)]
        per = d.groupby("uid").padj.min()
        if per.empty:
            # The reduced tree table omits GWAS with no node near significance.
            print(f"  {name}: no GWAS in the table")
            continue
        print(f"  {name}: {len(per)} GWAS; smallest adjusted P {per.min():.4g}; "
              f"GWAS with an enrichment at <1%: {(per < 0.01).sum()}, "
              f"at <5%: {(per < 0.05).sum()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-dir", type=Path, default=HERE / "data")
    args = ap.parse_args()

    flat = pd.read_csv(args.data_dir / FLAT, sep="\t")
    tree = pd.read_csv(args.data_dir / TREE, sep="\t")

    section("Flat analysis (Section 3.8 and Methods)")
    p = hypergeom_p(flat)
    print(f"  tests: {len(flat):,}; GWAS: {flat.uid.nunique()}; "
          f"biosamples: {flat.id.nunique()}")
    print(f"  raw P reproduced (rel. tol. 1e-6): "
          f"{np.isclose(p, flat.p, rtol=1e-6).sum():,} of {len(flat):,}")
    q = bh(flat.p.to_numpy())
    print(f"  adjusted P = BH over all tests (rel. tol. 1e-6): "
          f"{np.isclose(q, flat.padj, rtol=1e-6).sum():,} of {len(flat):,}")
    sig = flat[flat.padj < 0.01]
    print(f"  enrichments at adjusted P < 0.01: {len(sig):,}; "
          f"GWAS: {sig.uid.nunique()}")

    section("Tree analysis (Section 3.7 and Methods)")
    # Compare on the log scale (the table's lp column is -log10 P), because
    # the raw P column stores very small values with reduced precision, some as 0.
    lp = -hypergeom.logsf(tree.nsnp - 1, tree.totsnp, tree.totcls,
                          tree.totuid) / np.log(10)
    diff = np.abs(lp - tree.lp)
    print(f"  tests: {len(tree):,}; nodes: {tree.cls.nunique()}")
    print(f"  raw P reproduced: max difference from the -log10 P column = "
          f"{diff.max():.1e} over {len(tree):,} values")
    print(f"  raw P column values stored as zero: {int((tree.p == 0).sum()):,}")
    sig = tree[tree.padj < 0.01]
    print(f"  GWAS with an enrichment at adjusted P < 0.01: {sig.uid.nunique()}")

    section("Traits versus GWAS (Section 3.8)")
    for name, df in [("tree", tree), ("flat", flat)]:
        g = df.loc[df.padj < 0.01, "uid"].unique()
        names = Counter(trait_name(u) for u in g)
        print(f"  {name}: {len(g)} GWAS, {len(names)} distinct trait names")
    g = tree.loc[tree.padj < 0.01, "uid"].unique()
    names = Counter(trait_name(u) for u in g)
    print("  most repeated:", ", ".join(f"{n} ({c})" for n, c in names.most_common(8)))

    section("Tree contains the flat analysis (Section 3.8)")
    key = ["uid", "totcls"]
    m = tree.merge(flat[key + ["p"]].drop_duplicates(key), on=key,
                   suffixes=("", "_flat"))
    same = np.isclose(m.p, m.p_flat, rtol=1e-12, atol=0)
    print(f"  tree rows with the same GWAS and enhancer-set size as a flat "
          f"test: {len(m):,}; with the same P value: {same.sum():,}")

    disease(flat, tree, "Type 2 diabetes (Section 4)", "type 2 diabetes")
    disease(flat, tree, "Schizophrenia (Section 3.5)", "schizophrenia")
    disease(flat, tree, "Coronary artery disease (Section 3.5)",
            "coronary artery disease")

    section("CAD GWAS PMID 29212778: liver enrichments at <1% (Section 3.5)")
    f = flat[flat.uid.str.startswith("29212778 ") & (flat.padj < 0.01)
             & flat.ct.str.contains("liver", case=False)]
    for r in f.itertuples():
        print(f"  flat: {r.ct}  {r.padj:.3g}")
    t = tree[tree.uid.str.startswith("29212778 ") & (tree.padj < 0.01)
             & (tree.lbl.str.lower() == "liver")]
    for r in t.itertuples():
        print(f"  tree: {r.lbl}  {r.padj:.3g}")

    section("Depressed affect, PMID 29942085 (Section 3.8)")
    for name, df, lab in [("flat", flat, "ct"), ("tree", tree, "lbl")]:
        d = df[df.uid.str.startswith("29942085 ") & (df.padj < 0.05)]
        d = d.sort_values("padj")
        print(f"  {name}: {(d.padj < 0.01).sum()} at <1%; at <5%: "
              + "; ".join(f"{getattr(r, lab)} {r.padj:.2g}" for r in d.itertuples()))


if __name__ == "__main__":
    main()
