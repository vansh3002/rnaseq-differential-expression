#!/usr/bin/env bash
# FastQC on raw reads, then fastp trimming, for every sample in the samplesheet.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/params.sh"

require_cmd fastqc
require_cmd fastp
require_file "${SAMPLESHEET}"

mkdir -p "${RESULTS_DIR}/fastqc_raw"

tail -n +2 "${SAMPLESHEET}" | while IFS=, read -r sample_id condition replicate r1 r2; do
    require_file "$r1"
    require_file "$r2"

    log "FastQC: ${sample_id}"
    fastqc -t "${THREADS}" -o "${RESULTS_DIR}/fastqc_raw" "$r1" "$r2"

    log "fastp: ${sample_id}"
    fastp \
        --in1 "$r1" --in2 "$r2" \
        --out1 "${WORK_DIR}/${sample_id}_R1.trimmed.fastq.gz" \
        --out2 "${WORK_DIR}/${sample_id}_R2.trimmed.fastq.gz" \
        --qualified_quality_phred 15 \
        --length_required 36 \
        --detect_adapter_for_pe \
        --thread "${THREADS}" \
        --json "${RESULTS_DIR}/${sample_id}.fastp.json" \
        --html "${RESULTS_DIR}/${sample_id}.fastp.html"
done

log "QC + trimming done for all samples"
