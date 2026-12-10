#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== [1/4] QC + trim ===" && bash "${SCRIPT_DIR}/scripts/01_qc_and_trim.sh"
echo "=== [2/4] HISAT2 index (skip if already built) ===" && bash "${SCRIPT_DIR}/scripts/02_build_index.sh"
echo "=== [3/4] HISAT2 alignment ===" && bash "${SCRIPT_DIR}/scripts/03_align_hisat2.sh"
echo "=== [4/4] featureCounts ===" && bash "${SCRIPT_DIR}/scripts/04_count_featurecounts.sh"

echo "=== DESeq2 differential expression ==="
Rscript "${SCRIPT_DIR}/R/deseq2_analysis.R" results/counts.txt config/samplesheet.csv results/deseq2

echo "=== GO/KEGG enrichment ==="
Rscript "${SCRIPT_DIR}/R/enrichment_go_kegg.R" results/deseq2/significant_genes_padj0.05_lfc1.csv results/deseq2/differential_expression_results.csv results/enrichment
