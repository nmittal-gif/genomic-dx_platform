#!/usr/bin/env bash
set -euo pipefail 

###############################################################################
# CONFIGURATION
###############################################################################
GENOME_DIR="/data/pcrone/genomic-dx-platform/data/genomes/E_coli" 
BASE="/data/pcrone/genomic-dx-platform" 
SCRIPT_DIR="${BASE}/modules/feature_risk/src" 
CONFIG_JSON="${BASE}/modules/feature_risk/config/feature_risk_config.json" #to load config json 
ORGANISM_NAME="Escherichia coli" 
ORGANISM_NAME_DIR="${ORGANISM_NAME// /_}" 
echo "$ORGANISM_NAME_DIR" 
BASE_RESULT_DIR="${BASE}/results/${ORGANISM_NAME_DIR}/feature_risk"

MASTER_LOG="${BASE_RESULT_DIR}/${ORGANISM_NAME_DIR}_pipeline.log" 
METADATA_OUT="${BASE_RESULT_DIR}/metadata" 
ABRICATE_OUT="${BASE_RESULT_DIR}/abricate" 
THREAT_CLASSIFICATION_OUT="${BASE_RESULT_DIR}/threat_classification" 
MOB_OUT="${BASE_RESULT_DIR}/mobsuite" 
GENOMIC_CONVERGENCE_OUT="${BASE_RESULT_DIR}/genomic_convergence"
mkdir -p "${BASE_RESULT_DIR}" "${METADATA_OUT}" "${ABRICATE_OUT}" "${THREAT_CLASSIFICATION_OUT}"
mkdir -p "${MOB_OUT}" "${GENOMIC_CONVERGENCE_OUT}"

AMR_DB=resfinder 
VIRULENCE_DB=vfdb 
PLASMID_DB=plasmidfinder 
###############################################################################
# LOGGING
###############################################################################

log(){

    echo
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
    echo
}

exec > >(tee -a "${MASTER_LOG}") 2>&1

echo "============================================================"
echo "PIPELINE : Feature Risk Analysis"
echo "STARTED  : $(date)"
echo "============================================================"

# ==============================================================================
# STEP 1: GENOME METADATA PROCESSING
# ==============================================================================
# Generates genome metadata summaries, assembly statistics, GC content
# distributions, taxonomic summaries, and exploratory visualizations.
# ==============================================================================
genome_metadata_analysis(){
    log "Creating genome metadata parquet"

    python "${SCRIPT_DIR}/genome_metadata_analysis.py"\
            --genome_dir "${GENOME_DIR}" \
            --organism "${ORGANISM_NAME}" \
            --output_dir "${METADATA_OUT}" 
            

}

# ==============================================================================
# STEP 2: ABRICATE ANALYSIS (AMR + VIRULENCE + Plasmid + SUMMARY)
# ==============================================================================
# ------------------------------------------------------------------------------
# 2A. RESFINDER ANALYSIS
# Detect antimicrobial resistance genes across all genomes.
# 2B. VFDB ANALYSIS 
# Detect virulence-associated genes across all genomes. 
# 2C. PLASMIDFINDER ANALYSIS 
# Detect plasmid incompatibility groups and replicon types.
# ------------------------------------------------------------------------------
# ==============================================================================
abricate_analysis() {

    local JOBS=16

    local DB="$1"
    local OUTPUT_PREFIX="$2"

    local TEMP_DIR="${ABRICATE_OUT}/${OUTPUT_PREFIX}_tmp"

    mkdir -p "${TEMP_DIR}"

    log "Running ${DB} analysis..."

    #######################################################################
    # RUN ABRICATE IN PARALLEL
    #######################################################################

    find "${GENOME_DIR}" -name "*.fna" -print0 | \
    xargs -0 -P "${JOBS}" -I {} bash -c '
        FILE="$1"
        OUTDIR="$2"
        DB="$3"

        BASENAME=$(basename "${FILE}" .fna)

        abricate \
            --quiet \
            --db "${DB}" \
            "${FILE}" \
            > "${OUTDIR}/${BASENAME}.tsv"
    ' _ {} "${TEMP_DIR}" "${DB}"

    #######################################################################
    # MERGE RESULTS
    #######################################################################

    log "Merging ${DB} results..."

    find "${TEMP_DIR}" \
        -name "*.tsv" \
        -print0 | \
    xargs -0 awk '
        FNR == 1 && NR != 1 {next}
        {print}
    ' > "${ABRICATE_OUT}/${OUTPUT_PREFIX}_results.tsv"

    #######################################################################
    # GENERATE SUMMARY
    #######################################################################

    log "Creating ${DB} summary..."

    abricate --quiet --summary \
        "${ABRICATE_OUT}/${OUTPUT_PREFIX}_results.tsv" \
        > "${ABRICATE_OUT}/${OUTPUT_PREFIX}_summary.tsv"

    #######################################################################
    # CLEANUP
    #######################################################################

    rm -rf "${TEMP_DIR}"

    log "${DB} analysis complete"
    
}

# ==============================================================================
# STEP 3: THREAT CLASSIFICATION
# ==============================================================================
# Classify genomes into risk categories based on the combination of:
#   • High-risk virulence genes
#   • Last-resort AMR genes
#   • Multidrug resistance burden
# Generate:
#   • Final genomic threat registry
#   • Threat burden statistics
#   • High-risk genome prioritization
# Output:
#   final_threat_classification.csv
#   Top_High_Risk_Genomes_Final.csv
# ==============================================================================

threat_classification(){
    log "Running Threat Classification.."

    python "${SCRIPT_DIR}/threat_classification.py" \
    --organism "${ORGANISM_NAME}" \
    --vir "${ABRICATE_OUT}/virulence_summary.tsv" \
    --amr "${ABRICATE_OUT}/amr_summary.tsv" \
    --plasmid "${ABRICATE_OUT}/plasmid_summary.tsv" \
    --config "${CONFIG_JSON}" \
    --outdir "${THREAT_CLASSIFICATION_OUT}"
}

# ==============================================================================
# STEP 4: MOB-SUITE ANALYSIS
# ==============================================================================
# Perform plasmid reconstruction and mobility characterization for
# prioritized high-risk genomes.
# ==============================================================================
mobsuite_analysis() {
    log "Running MOB-Suite Analysis..."

    HIGH_RISK_CSV="${THREAT_CLASSIFICATION_OUT}/Selected_Genomic_Threat_Registry.csv"

    if [[ ! -f "$HIGH_RISK_CSV" ]]; then
        log "Selected_Genomic_Threat_Registry.csv not found. Skipping MOB-Suite."
        return
    fi

    if [[ $(wc -l < "$HIGH_RISK_CSV") -le 1 ]]; then
        log "No high-risk genomes found. Skipping MOB-Suite."
        return
    fi

    export GENOME_DIR
    export MOB_OUT

    tail -n +2 "$HIGH_RISK_CSV" \
    | cut -d',' -f1 \
    | xargs -P 8 -I {} bash -c '
        accession="$1"

        genome=$(find "$GENOME_DIR" -name "${accession}*.fna" | head -n 1)

        if [[ -f "$genome" ]]; then
            echo "Running MOB-suite: $accession"

            mob_recon \
                -i "$genome" \
                -o "$MOB_OUT/mob_${accession}" \
                --force
        else
            echo "Genome not found: $accession"
        fi
    ' _ {}
}

# ==============================================================================
# STEP 5: GENOMIC CONVERGENCE ANALYSIS
# ==============================================================================
# Integrates:
#   • High-risk virulence genes
#   • Last-resort AMR genes
#   • MOB-suite mobility 
#   • NCBI GenBank gene annotations
# Produces a contig-level genomic convergence summary describing
# the co-localization of virulence, resistance, and mobility factors.
#
# Output:
#   Genomic_Convergence_Summary.csv
# ==============================================================================

genomic_convergence(){
    log "Running Genomic Convergence Analysis..."
    python "$SCRIPT_DIR/genomic_convergence.py" \
        --hr_metadata "$THREAT_CLASSIFICATION_OUT/Selected_Genomic_Threat_Registry.csv" \
        --mob "$MOB_OUT" \
        --organism "$ORGANISM_NAME"\
        --config_json "$CONFIG_JSON"\
        --abricate "$ABRICATE_OUT" \
        --out "$GENOMIC_CONVERGENCE_OUT" \
        --email your_email@gmail.com 
}

###############################################################################
main(){
    START_TIME=$(date +%s)

    genome_metadata_analysis

    abricate_analysis "${AMR_DB}" "amr" #RESFINDER ANALYSIS
    abricate_analysis "${VIRULENCE_DB}" "virulence" #VFDB ANALYSIS 
    abricate_analysis "${PLASMID_DB}" "plasmid" #PLASMIDFINDER ANALYSIS 

    threat_classification

    mobsuite_analysis
    
    genomic_convergence

    END_TIME=$(date +%s)

    RUNTIME=$((END_TIME - START_TIME))

    echo
    echo "============================================================"
    echo "PIPELINE COMPLETED"
    echo "RUNTIME : ${RUNTIME} seconds"
    echo "FINISHED: $(date)"
    echo "============================================================"
}
main