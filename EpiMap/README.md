# EpiMap Author Correction

Code for the numbers and the figure in the Bits of DNA post on the 2025 Author
Correction to EpiMap (Boix et al., *Nature* 590, 300–307, 2021;
[doi:10.1038/s41586-020-03145-z](https://doi.org/10.1038/s41586-020-03145-z);
correction [doi:10.1038/s41586-025-09134-4](https://doi.org/10.1038/s41586-025-09134-4)).

## Setup

Python 3 with NumPy, SciPy, pandas and Matplotlib:

```sh
python3 -m pip install numpy scipy pandas matplotlib
```

Download the authors' revised enrichment tables (about 25 MB) from their
[GWAS resources](https://personal.broadinstitute.org/cboix/epimap/gwas_resources/)
into `data/`:

```sh
sh download_data.sh
```

| File | Analysis |
| --- | --- |
| `gwas_results_hg_snpcentric.epigenomes.tsv.gz` | flat (per-biosample) |
| `tree_cons_snpcentric_enrichments.reduced.tsv` | tree |

## Checks

```sh
python3 epimap_checks.py
```

prints, with the section of the post each supports:

- the flat table: every raw *P* value recomputed as an upper-tail
  hypergeometric test, the adjusted values recomputed as Benjamini–Hochberg
  over all 607,185 tests, and the 12,494 enrichments in 226 GWAS at adjusted
  *P* < 0.01;
- the tree table: all 37,609 raw *P* values recomputed from each node's own
  counts (no parent term), and the 232 GWAS at adjusted *P* < 0.01;
- the number of distinct trait names among the enriched GWAS (159 in the tree
  analysis) and the most repeated traits;
- the tree rows that are the same test as a flat-analysis test (same GWAS,
  same enhancer set);
- type 2 diabetes, schizophrenia and coronary artery disease enrichments at
  adjusted *P* < 0.01 and < 0.05, the liver enrichments of the CAD GWAS
  PMID 29212778, and the enrichments of depressed affect (PMID 29942085).

The hypergeometric test has the 71,379 catalog lead SNPs as population, the
catalog SNPs captured by the enhancer set as successes, and the GWAS's lead
SNPs as draws, and reports P(X ≥ k) for the k lead SNPs captured. The tree
comparison uses the table's −log<sub>10</sub> *P* column, because the raw *P* column stores very small values with reduced precision and 295 of them as zero.

To use tables stored elsewhere: `python3 epimap_checks.py --data-dir DIR`.

## Figure 1

```sh
python3 figures/epimap_correction.py
```

writes `figures/epimap_correction.pdf` and `.png`. Its numbers are quoted from
the original and corrected papers and the EpiMap website; the script lists the
sources.
