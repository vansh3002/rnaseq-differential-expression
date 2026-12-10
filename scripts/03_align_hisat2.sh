#!/usr/bin/env bash
# HISAT2 splice-aware alignment for every sample, piped straight into
# samtools sort (same reasoning as Project A: avoid writing then deleting an
# unsorted intermediate BAM).
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/params.sh"

require_cmd hisat2
require_cmd samtools
require_file "${SAMPLESHEET}"

tail -n +2 "${SAMPLESHEET}" | while IFS=, read -r sample_id condition replicate r1 r2; do
    trimmed_r1="${WORK_DIR}/${sample_id}_R1.trimmed.fastq.gz"
    trimmed_r2="${WORK_DIR}/${sample_id}_R2.trimmed.fastq.gz"
    require_file "$trimmed_r1"
    require_file "$trimmed_r2"

    sorted_bam="${WORK_DIR}/${sample_id}.sorted.bam"

    log "Aligning ${sample_id} with HISAT2"
    hisat2 -p "${THREADS}" -x "${HISAT2_INDEX_PREFIX}" \
        -1 "$trimmed_r1" -2 "$trimmed_r2" \
        --summary-file "${RESULTS_DIR}/${sample_id}.hisat2_summary.txt" \
        | samtools sort -@ "${THREADS}" -o "$sorted_bam" -
    samtools index "$sorted_bam"
    require_file "$sorted_bam"
done

log "Alignment done for all samples"
