#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Assay Design Prep Module
# Purpose
# -------
# 1. Collect all alignment files (*.aln)
# 2. Merge metadata from Alignment Prep
# 3. Merge unique genome FASTA files
# 4. Create BLAST database
#
# Input
# -----
# results/<organism>/alignment_prep/
#
# Output
# ------
# results/assay_design_prep/
#

# ============================================================
# Global Variables
# ============================================================
BASE="/data/pcrone/genomic-dx-platform"
BASE_RESULTS_DIR="${BASE}/results"
SCRIPT_DIR="${BASE}/modules/assay_design_prep/src"
OUTPUT_DIR="${BASE_RESULTS_DIR}/assay_design_prep"
LOG_FILE="${OUTPUT_DIR}/assay_design_prep.log"
COMBINED_FASTA="${OUTPUT_DIR}/combined_sequences.fasta"
BLAST_DB_DIR="${OUTPUT_DIR}/blast_db"
ALIGNMENT_DIR="${OUTPUT_DIR}/alignment_files"
PANEL_NAME="Phase-1"

ALIGNMENTS_COPIED=0
ALIGNMENTS_MISSING=0

# ============================================================
# Setup
# ============================================================

setup_environment() {
    mkdir -p "${OUTPUT_DIR}"
    mkdir -p "${ALIGNMENT_DIR}"
    mkdir -p "${BLAST_DB_DIR}"
    exec > >(tee -a "${LOG_FILE}") 2>&1
}

# ============================================================
# Logging Helpers
# ============================================================

log_header() {
    echo
    echo "============================================================"
    echo "$1"
    echo "============================================================"
}

log_info() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

# ============================================================
# Collect Alignment Files
# ============================================================

copy_alignment_files() {
    log_header "COLLECTING ALIGNMENT FILES"
    python "${SCRIPT_DIR}/copy_aln_files.py" \
        --base_results_dir "${BASE_RESULTS_DIR}" \
        --output_dir "${ALIGNMENT_DIR}"
    
}

# ============================================================
# Merge Metadata + FASTA
# ============================================================

prepare_assay_inputs() {
    log_header "MERGING METADATA AND FASTA"

    python "${SCRIPT_DIR}/prepare_assay_inputs.py" \
        --results_dir "${BASE_RESULTS_DIR}" \
        --output_dir "${OUTPUT_DIR}" \
        --output_fasta "${COMBINED_FASTA}" \
        --panel_name "${PANEL_NAME}" \
        --alignment_dir "${ALIGNMENT_DIR}"

}

# ============================================================
# Create BLAST Database
# ============================================================

create_blast_database() {
    log_header "CREATING BLAST DATABASE"

    if [[ ! -s "${COMBINED_FASTA}" ]]
    then

        log_info "ERROR: Combined FASTA is empty"

        exit 1

    fi

    makeblastdb \
        -in "${COMBINED_FASTA}" \
        -dbtype nucl \
        -out "${BLAST_DB_DIR}/BlastDB"

    log_info \
        "BLAST database created successfully"

}

# ============================================================
# Final Summary
# ============================================================

print_summary() {
    log_header "ASSAY DESIGN PREP COMPLETED"

    echo "Finished : $(date)"
    echo

    echo "Outputs:"
    echo "  Metadata : ${OUTPUT_DIR}/combined_metadata.csv"
    echo "  FASTA    : ${COMBINED_FASTA}"
    echo "  BLAST DB : ${BLAST_DB_DIR}/BlastDB"
    echo "  Alignments: ${ALIGNMENT_DIR}"


}

# ============================================================
# Main
# ============================================================

main() {
    setup_environment

    log_header "ASSAY DESIGN PREP"

    copy_alignment_files
    prepare_assay_inputs
    create_blast_database
    print_summary

}

main
