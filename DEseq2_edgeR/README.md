# Bugs and not bugs in DESeq2 and edgeR

Code, saved results and figure scripts for the Bits of DNA post *Bugs and not bugs in DESeq2 and edgeR*.
The full report is [`bugs_deseq2_edger.pdf`](bugs_deseq2_edger.pdf) (LaTeX source `bugs_deseq2_edger.tex`, bibliography `refs.bib`).

## Layout

| Folder | Contents |
|---|---|
| `scripts/` | R analyses (`a*` DESeq2, `e*` edgeR), shared setup in `common.R`, and `fetch_data.sh` |
| `results/` | Saved outputs of every analysis (`.rds`, `.csv`, logs) and per-script version logs |
| `figures/` | Python scripts for the data figures, their PDFs, and a `.fig.yaml` per figure with caption, alt text and data source |

## Requirements

- R 4.5 with Bioconductor: DESeq2 (analyses used 1.48.2), edgeR (4.6.3), limma, apeglm, airway
- For `a8_lfcshrink_replaced.R`, `e_dev.R` and `e1_dev.R`: the development versions DESeq2 1.55.3 and edgeR 5.1.0, installed into a separate library whose path is given in the environment variable `R_LIBS_DEV`. `e_dev.R` also needs `EDGER_SRC`, the path to a checkout of the edgeR 5.1.3 source.
- Python 3 with numpy, pandas, scipy and matplotlib (figures only)

## Running

```sh
sh scripts/fetch_data.sh                 # Bottomly et al. counts from ReCount, checked by MD5 sum, into data/bottomly/
Rscript scripts/a1_lrt_intercept.R       # any script, from any directory
Rscript scripts/export_figure_data.R     # CSVs for the figures
python3 figures/small_sample.py          # redraws figures/small_sample.pdf
```

Every R script writes the R and package versions it ran with to `results/<script>_versions.txt`.
`BOTTOMLY_DIR` can point to another copy of the data.

## Scripts and report sections

| Script | Section |
|---|---|
| `a1_lrt_intercept.R` | 3.1 LRT against `reduced=~1` (Figure 3) |
| `a2_useT_refit.R` | 3.2 `useT` dropped for refit genes |
| `a8_lfcshrink_replaced.R` | 3.3 `lfcShrink` on refit genes |
| `a3_optim_loglik.R` | 3.4 log-likelihoods and `minmu` |
| `a4_weighted_basemean.R` | 3.5 weighted `baseMean` |
| `a5_priorvar.R` | 3.6 dispersion prior variance |
| `a6_local_trend.R`, `a7_sims.R` | 3.7 local trend, 3.8 Normal-reference Wald test (Figure 4) |
| `a9_null_batch.R` | 3.7, 3.8 null splits with and without batch (Table 11, Figure 4B) |
| `e1_design.R`, `e1_dev.R` | 4.1 `estimateDisp` no longer stores the design (Figure 5) |
| `e_edger.R` | 4.1, 4.3–4.5 on edgeR 4.6.3 (`top.proportion`, `dispCoxReid` filtering, `decideTests(lfc=)`) |
| `e_dev.R` | 4.1–4.3 and 4.5 on the development versions, and spot checks of the DESeq2 findings on 1.55.3 |

Section 4.6 (`decideTests` on `exactTest` results) reran the example posted on the Bioconductor support site (post 9164050); it is not included here.

## Data

- Bottomly et al. (2011), via ReCount (Frazee et al. 2011): downloaded by `scripts/fetch_data.sh`.
- `airway` (Himes et al. 2014): Bioconductor data package.
- `figures/sleuth_biorxiv_fig2.jpg`: Figure 2 of Pimentel et al., bioRxiv 058164 (2016), reproduced under CC BY 4.0; see `figures/sleuth_biorxiv_fig2.fig.yaml`.
