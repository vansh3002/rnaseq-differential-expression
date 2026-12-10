#!/usr/bin/env bash
# featureCounts: one combined raw-count matrix across all samples in one call
# (not per-sample separately), so the resulting counts.txt is already in the
# gene x sample matrix shape DESeq2 expects.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/params.sh"

require_cmd featureCounts
require_file "${GTF}"

BAMS=()
SAMPLE_IDS=()
while IFS=, read -r sample_id condition replicate r1 r2; do
    bam="${WORK_DIR}/${sample_id}.sorted.bam"
    require_file "$bam"
    BAMS+=("$bam")
    SAMPLE_IDS+=("$sample_id")
done < <(tail -n +2 "${SAMPLESHEET}")

log "Running featureCounts across ${#BAMS[@]} samples"
featureCounts \
    -T "${THREADS}" \
    -p --countReadPairs \
    -t exon -g gene_id \
    -a "${GTF}" \
    -o "${RESULTS_DIR}/counts.txt" \
    "${BAMS[@]}"

require_file "${RESULTS_DIR}/counts.txt"
log "featureCounts done: ${RESULTS_DIR}/counts.txt (summary: ${RESULTS_DIR}/counts.txt.summary)"
