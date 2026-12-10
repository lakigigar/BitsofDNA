#!/bin/sh
# Download the two revised EpiMap enrichment tables used in the post into
# data/ next to this script. Run from anywhere: sh download_data.sh
set -eu
cd "$(dirname "$0")"
mkdir -p data
BASE=https://personal.broadinstitute.org/cboix/epimap/gwas_resources
curl -fL -o data/gwas_results_hg_snpcentric.epigenomes.tsv.gz \
    "$BASE/gwas_results_hg_snpcentric.epigenomes.tsv.gz"
curl -fL -o data/tree_cons_snpcentric_enrichments.reduced.tsv \
    "$BASE/tree_cons_snpcentric_enrichments.reduced.tsv"
ls -l data
