#!/usr/bin/env bash
# Reproduce the full analysis from public GEO data.
set -euo pipefail
cd "$(dirname "$0")/.."
bash scripts/00_download.sh
Rscript scripts/01_preprocess.R
Rscript scripts/02_differential_expression.R
Rscript scripts/03_pathway_gsea.R
Rscript -e 'sessionInfo()' > env/sessionInfo.txt 2>&1
Rscript -e 'ip <- installed.packages()[c("limma","fgsea","msigdbr","data.table","ggplot2","ggrepel","pheatmap"), "Version"]; print(ip)' >> env/sessionInfo.txt
echo "Done. See results/."
