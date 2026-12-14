#!/usr/bin/env bash
# Download processed expression data and metadata for GSE295048 from NCBI GEO.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/raw
BASE=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295048
curl -fsSL -o data/raw/GSE295048_all_samples_FPKM.csv.gz  "$BASE/suppl/GSE295048_all_samples_FPKM.csv.gz"
curl -fsSL -o data/raw/GSE295048_series_matrix.txt.gz     "$BASE/matrix/GSE295048_series_matrix.txt.gz"
( cd data/raw && sha256sum *.gz > SHA256SUMS )
echo "Downloaded to data/raw/"
