# AdaFDR post-publication review

This directory contains the Lean counterexamples, the numerical checks, and
the simulation code and results discussed in the Bits of DNA review of
Zhang, Xia, and Zou's AdaFDR paper. **Rescue** is the review's reconstruction
of the procedure studied in Theorem 1 with a threshold cap.

## Lean

With [elan](https://github.com/leanprover/elan) installed, run from this directory:

```sh
cd lean
lake exe cache get
lake build
```

[LinkedPairs.lean](lean/AdaFDRCounterexample/LinkedPairs.lean) formalizes the
linked-pair counterexample. [AdaFDRCounterexample.lean](lean/AdaFDRCounterexample.lean)
gives the separate one-hot example with exact training optimization. Both use
the toolchain and Mathlib revisions pinned in `lean/`. They are built as
separate modules and can be imported separately for inspection.

## Python setup

Run from this directory in a Python environment with NumPy, SciPy, pandas,
scikit-learn, and Matplotlib. Full-mode reproduction additionally uses PyTorch
2.8 and the compatibility translation in `rescue/authors_v017_adapter.py`.
The original AdaFDR source is loaded from the tagged upstream checkout.

```sh
python3 -m pip install numpy scipy pandas scikit-learn matplotlib
mkdir -p vendor reruns
git clone --depth 1 --branch 0.1.7 https://github.com/martinjzhang/adafdr.git vendor/adafdr-0.1.7
```

The archived simulations use `AdaFDRpaper_data.tar.gz` from the paper's
[OSF archive](https://osf.io/6krzn/). Extract it here so that
`AdaFDRpaper_data/` contains folders such as `data_ntest` and `data_prop_alt`.

## Figure 1, Table 2, and the numerical checks

The reported results used by the figure are in [rescue/results](rescue/results).
The table uses the generated dense, weak-dependence and strong-dependence
summaries and the archived sparse and 500-test summaries. The fixed-shape
checks below repeat the review's simulation designs with a documented seed,
so their Monte Carlo estimates can differ from the reported runs.

```sh
python3 rescue/make_audit_figure.py
python3 math_audit/claim-theorem1.py
python3 rescue/run_fixed_shape_global_null.py algorithm1
python3 rescue/run_fixed_shape_global_null.py released
python3 rescue/run_global_null.py reruns/global_null.csv --timeout-seconds 120
python3 rescue/summarize_global_null.py reruns/global_null_summary.csv reruns/global_null.csv
python3 rescue/run_dependence_counterexample.py 2500 20 2500
python3 rescue/run_dependence_counterexample.py 500 20 9000
```

The fitted global-null CSVs preserve the single timeout at seed 56 and
the separate retry record. The
paired Gaussian numerical check and the categorical fast-mode simulation
are separate from the formal linked-pair witness.

```sh
python3 rescue/run_generated_1d_simulations.py reruns/dense.csv --levels .05 .10
python3 rescue/summarize_simulations.py reruns/dense_summary.csv reruns/dense.csv
python3 rescue/run_generated_dependence.py weak reruns/weak.csv
python3 rescue/run_generated_dependence.py strong reruns/strong.csv
python3 rescue/summarize_stratified_simulations.py reruns/weak_summary.csv reruns/weak.csv --mode fixed --condition generated_weak_dependence
python3 rescue/summarize_stratified_simulations.py reruns/strong_summary.csv reruns/strong.csv --mode fixed --condition generated_strong_dependence
python3 rescue/run_archived_simulations.py AdaFDRpaper_data/data_prop_alt reruns/sparse.csv --filename-prefix data_0.95_
python3 rescue/run_archived_simulations.py AdaFDRpaper_data/data_ntest reruns/small.csv --filename-prefix data_500_
python3 rescue/summarize_stratified_simulations.py reruns/sparse_summary.csv reruns/sparse.csv --mode pi0
python3 rescue/summarize_stratified_simulations.py reruns/small_summary.csv reruns/small.csv --mode n_tests
```

The full-versus-fast CSVs cover the archived 1D, 2D, 10D, weak-dependence,
strong-dependence, and sparse scenarios. For example:

```sh
python3 rescue/run_full_mode_comparison.py AdaFDRpaper_data/simu_1d_bump_slope reruns/full_vs_fast_1d.csv --verify-direct
python3 rescue/summarize_full_mode_comparison.py reruns/full_vs_fast_1d.csv reruns/full_vs_fast_1d_summary.csv --condition dense_1d
```
