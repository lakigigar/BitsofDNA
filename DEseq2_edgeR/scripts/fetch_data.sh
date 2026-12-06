#!/bin/sh
# Download the Bottomly et al. (2011) count table and phenotype table from ReCount (Frazee et al. 2011)
# into report/data/bottomly/, and check them against the files used for the report.
set -e
cd "$(dirname "$0")/.."
mkdir -p data/bottomly
curl -fsSL -o data/bottomly/counts.txt http://bowtie-bio.sourceforge.net/recount/countTables/bottomly_count_table.txt
curl -fsSL -o data/bottomly/pheno.txt  http://bowtie-bio.sourceforge.net/recount/phenotypeTables/bottomly_phenodata.txt
check() { got=$( (md5sum "$1" 2>/dev/null || md5 -r "$1") | cut -d' ' -f1 ); [ "$got" = "$2" ] && echo "ok $1" || echo "MISMATCH $1 ($got)"; }
check data/bottomly/counts.txt 39b4147bc462d96692001939516efbde
check data/bottomly/pheno.txt  b956ca395fe7e727b5fc5df6a29a480c
