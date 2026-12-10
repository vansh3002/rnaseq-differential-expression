#!/usr/bin/env bash
set -euo pipefail

export SAMPLESHEET="config/samplesheet.csv"
export REF_DIR="refs"
export REF_FASTA="${REF_DIR}/genome.fa"
export GTF="${REF_DIR}/annotation.gtf"
export HISAT2_INDEX_PREFIX="${REF_DIR}/hisat2_index/genome"

# VERIFY URL/ACCESSION BEFORE RUNNING — pick the species/build you're actually using.
export REF_FASTA_URL="https://ftp.ensembl.org/pub/release-111/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz"
export GTF_URL="https://ftp.ensembl.org/pub/release-111/gtf/homo_sapiens/Homo_sapiens.GRCh38.111.chr21.gtf.gz"

export WORK_DIR="work"
export RESULTS_DIR="results"
export LOG_DIR="logs"
export THREADS="${THREADS:-4}"

mkdir -p "$REF_DIR" "$WORK_DIR" "$RESULTS_DIR" "$LOG_DIR"

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "${LOG_DIR}/pipeline.log"
}

require_cmd() {
    if ! command -v "$1" &>/dev/null; then
        echo "ERROR: required command '$1' not found on PATH. Did you 'conda activate rnaseq-de'?" >&2
        exit 1
    fi
}

require_file() {
    if [[ ! -s "$1" ]]; then
        echo "ERROR: required input file is missing or empty: $1" >&2
        exit 1
    fi
}
