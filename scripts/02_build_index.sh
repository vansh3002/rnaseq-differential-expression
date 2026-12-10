#!/usr/bin/env bash
# One-time: download the reference genome + GTF, build the HISAT2 index.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/params.sh"

require_cmd hisat2-build

log "Downloading reference FASTA + GTF"
curl -sSL "${REF_FASTA_URL}" -o "${REF_FASTA}.gz"   # VERIFY URL/ACCESSION BEFORE RUNNING
gunzip -f "${REF_FASTA}.gz"
curl -sSL "${GTF_URL}" -o "${GTF}.gz"               # VERIFY URL/ACCESSION BEFORE RUNNING
gunzip -f "${GTF}.gz"
require_file "${REF_FASTA}"
require_file "${GTF}"

mkdir -p "$(dirname "${HISAT2_INDEX_PREFIX}")"
log "Building HISAT2 index (splice-aware — extracts splice sites/exons from the GTF first)"

if command -v hisat2_extract_splice_sites.py &>/dev/null; then
    hisat2_extract_splice_sites.py "${GTF}" > "${REF_DIR}/splicesites.txt"
    hisat2_extract_exons.py "${GTF}" > "${REF_DIR}/exons.txt"
    hisat2-build -p "${THREADS}" \
        --ss "${REF_DIR}/splicesites.txt" --exon "${REF_DIR}/exons.txt" \
        "${REF_FASTA}" "${HISAT2_INDEX_PREFIX}"
else
    log "WARNING: hisat2_extract_splice_sites.py not found — building index without annotation-aware splice sites"
    hisat2-build -p "${THREADS}" "${REF_FASTA}" "${HISAT2_INDEX_PREFIX}"
fi

log "HISAT2 index done: ${HISAT2_INDEX_PREFIX}.*.ht2"
