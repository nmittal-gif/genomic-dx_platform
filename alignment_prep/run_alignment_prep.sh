#!/usr/bin/env bash

set -uo pipefail
# set -x

###############################################################################
# CONFIGURATION
###############################################################################
ORGANISM_NAME="$1"
TARGET_SELECTION="${2:-ALL}"
ORGANISM_NAME_DIR="${ORGANISM_NAME// /_}"
BASE="/data/pcrone/genomic-dx-platform"

CONFIG_FILE="${BASE}/modules/alignment_prep/config/alignment_prep_config.json"
SCRIPT_DIR="${BASE}/modules/alignment_prep/src"

BASE_RESULT_DIR="${BASE}/results/${ORGANISM_NAME_DIR}/alignment_prep"
MASTER_LOG="${BASE_RESULT_DIR}/alignment_prep.log"
mkdir -p "${BASE_RESULT_DIR}"

METADATA_PARQUET="${BASE}/results/${ORGANISM_NAME_DIR}/feature_risk/metadata/genome_metadata.parquet"
TARGET_RECOMMENDATIONS="${BASE}/results/${ORGANISM_NAME_DIR}/feature_risk/genomic_convergence/alignment_target_recommendations.json"

#to load all targets if no specific targets specified
if [[ "${TARGET_SELECTION}" == "ALL" ]]
then

    TARGETS=()

    while IFS= read -r target
    do
        TARGETS+=("$target")
    done < <(
        python ${SCRIPT_DIR}/load_config.py \
            "${CONFIG_FILE}" \
            "${TARGET_RECOMMENDATIONS}" \
            "${ORGANISM_NAME}" \
            --list-targets
        )
    echo "Targets found:"
    printf '%s\n' "${TARGETS[@]}"
else

    IFS=',' read -ra TARGETS <<< "${TARGET_SELECTION}"

fi


setup_target_paths(){

    ABRICATE_RESULT="${BASE}/results/${ORGANISM_NAME_DIR}/feature_risk/abricate/${ABRICATE_TYPE}_results.tsv"
    RESULT_DIR="${BASE_RESULT_DIR}/${GENE_NAME}"
    RESULT_DIR_RAW="${RESULT_DIR}/raw"
    RESULT_DIR_PROCESSED="${RESULT_DIR}/processed"

    mkdir -p "${RESULT_DIR}" "${RESULT_DIR_RAW}" "${RESULT_DIR_PROCESSED}"

    ###############################################################################
    # OUTPUT FILES
    ###############################################################################

    GENE_METADATA_CSV="${RESULT_DIR}/${GENE_NAME}_metadata.csv"

    RAW_FASTA="${RESULT_DIR_RAW}/${GENE_NAME}_raw.fasta"
    RAW_NR_FASTA="${RESULT_DIR_RAW}/${GENE_NAME}_nr.fasta"
    RAW_CLUSTER_FILE="${RAW_NR_FASTA}.clstr"
    RAW_ALIGNMENT_FILE="${RESULT_DIR_RAW}/${GENE_NAME}_raw.aln"
    RAW_TREE_PREFIX="${RESULT_DIR_RAW}/${GENE_NAME}_raw"

    CONSERVED_REGION_CSV="${RESULT_DIR_PROCESSED}/${GENE_NAME}_conserved_regions.csv"
    CONSERVED_REGION_FASTA="${RESULT_DIR_PROCESSED}/${GENE_NAME}_conserved_region.fasta"
    CONSERVED_REGION_NR_FASTA="${RESULT_DIR_PROCESSED}/${GENE_NAME}_conserved_region_nr.fasta"
    CONSERVED_REGION_CLUSTER_FILE="${CONSERVED_REGION_NR_FASTA}.clstr"

    TARGET_FASTA="${RESULT_DIR_PROCESSED}/${GENE_NAME}_targets.fasta"
    FINAL_ALIGNMENT_FILE="${RESULT_DIR_PROCESSED}/${GENE_NAME}.aln"
    FINAL_TREE_PREFIX="${RESULT_DIR_PROCESSED}/${GENE_NAME}_final"

    COMBINED_METADATA="${BASE_RESULT_DIR}/target_combined_metadata.csv"
    COMBINED_FASTA="${BASE_RESULT_DIR}/target_combined_sequences.fasta"

    ###############################################################################
    # LOGGING
    ###############################################################################

    log(){

        echo
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
        echo
    }

}

###############################################################################
# PIPELINE INFO
###############################################################################

pipeline_info(){

    log "Collecting pipeline information"

    echo "================================================="

    echo "ORGANISM           : ${ORGANISM_NAME}"
    echo "TARGET             : ${GENE_NAME}"
    echo "TARGET MODE        : ${TARGET_MODE}"
    echo "ABRICATE TYPE      : ${ABRICATE_TYPE}"
    echo "THREADS            : ${THREADS}"
    echo "MEMORY             : ${MEMORY_MB} MB"
    echo "================================================="
    echo
}

###############################################################################
# CREATE TARGET GENE METADATA
###############################################################################

create_gene_metadata(){

    log "Creating ${GENE_NAME} metadata"

    python ${SCRIPT_DIR}/create_gene_metadata.py \
        --metadata "${METADATA_PARQUET}" \
        --abricate_result "${ABRICATE_RESULT}" \
        --gene "${GENE_NAME}" \
        --output "${GENE_METADATA_CSV}"
}

###############################################################################
# EXTRACT RAW SEQUENCES
###############################################################################

extract_raw_sequences(){

    log "Extracting ${GENE_NAME} sequences"

    python ${SCRIPT_DIR}/extract_raw_sequences.py \
        --metadata "${GENE_METADATA_CSV}" \
        --gene "${GENE_NAME}" \
        --output "${RAW_FASTA}"

}

###############################################################################
# QUALITY CONTROL OF RAW FASTA 
###############################################################################

run_qc_fasta(){

    log "Running FASTA QC"

    seqkit stats -a "${RAW_FASTA}" 

}

###############################################################################
# CLUSTER
###############################################################################
cluster_sequences() {

    local INPUT_FASTA="$1"
    local OUTPUT_FASTA="$2"
    local CLUSTER_FILE="$3"
    local LABEL="$4"

    log "Running CD-HIT clustering (${LABEL})"

    CLUSTER_START=$(date +%s)

    cd-hit-est \
        -i "${INPUT_FASTA}" \
        -o "${OUTPUT_FASTA}" \
        -c 1.00 \
        -n 10 \
        -T "${THREADS}" \
        -M "${MEMORY_MB}"

    CLUSTER_END=$(date +%s)

    CLUSTER_RUNTIME=$((CLUSTER_END - CLUSTER_START))

    TOTAL_INPUT=$(grep -c "^>" "${INPUT_FASTA}")

    TOTAL_CLUSTERS=$(grep -c "^>Cluster" "${CLUSTER_FILE}")

    TOTAL_NR=$(grep -c "^>" "${OUTPUT_FASTA}")

    REDUNDANCY=$(awk \
        -v total="${TOTAL_INPUT}" \
        -v unique="${TOTAL_NR}" \
        'BEGIN { printf "%.2f", ((total-unique)/total)*100 }')

    echo
    echo "============= CD-HIT STATS (${LABEL}) ============="
    echo "INPUT SEQUENCES  : ${TOTAL_INPUT}"
    echo "UNIQUE SEQUENCES : ${TOTAL_NR}"
    echo "TOTAL CLUSTERS   : ${TOTAL_CLUSTERS}"
    echo "REDUNDANCY (%)   : ${REDUNDANCY}"
    echo "RUNTIME (sec)    : ${CLUSTER_RUNTIME}"
    echo "==================================================="
    echo
}

###############################################################################
# FIND CONSERVED REGIONS
###############################################################################

find_conserved_regions(){

    log "Finding conserved regions"
    python ${SCRIPT_DIR}/find_conserved_regions.py \
        --alignment "${RAW_ALIGNMENT_FILE}" \
        --output "${CONSERVED_REGION_CSV}" \
        --min_len "${MIN_CONSERVED_LENGTH}" \
        --max_len "${MAX_CONSERVED_LENGTH}" \
        --min_mean "${MIN_CONSERVATION}" \
        --max_gap "${MAX_GAP_PERCENT}" \
        --top "${TOP_CONSERVED_REGIONS}"
}

###############################################################################
# EXTRACT BEST CONSERVED REGION
###############################################################################

extract_conserved_region(){

    log "Extracting best conserved region"

    RANK="$1"

    python ${SCRIPT_DIR}/extract_conserved_regions.py \
        --alignment "${RAW_ALIGNMENT_FILE}" \
        --regions "${CONSERVED_REGION_CSV}" \
        --rank "${RANK}" \
        --output "${CONSERVED_REGION_FASTA}" \
        --metadata "${GENE_METADATA_CSV}" \
        --clstr "${RAW_CLUSTER_FILE}"
}

###############################################################################
# TARGET FASTA
###############################################################################
create_target_fasta(){

    log "Creating target FASTA"

    if [[ "${TARGET_MODE}" == "FULL_GENE" ]]; then

        log "Using FULL GENE strategy"

        python ${SCRIPT_DIR}/create_target_fasta.py \
            --mode FULL_GENE \
            --metadata "${GENE_METADATA_CSV}" \
            --nr_fasta "${RAW_NR_FASTA}" \
            --clstr "${RAW_CLUSTER_FILE}" \
            --gene "${GENE_NAME}" \
            --output_fasta "${TARGET_FASTA}"

    elif [[ "${TARGET_MODE}" == "CONSERVED_REGION" ]]; then
        log "Using CONSERVED REGION strategy"

        python ${SCRIPT_DIR}/create_target_fasta.py \
            --mode CONSERVED_REGION \
            --metadata "${GENE_METADATA_CSV}" \
            --nr_fasta "${CONSERVED_REGION_NR_FASTA}" \
            --clstr "${CONSERVED_REGION_CLUSTER_FILE}" \
            --original_clstr "${RAW_CLUSTER_FILE}" \
            --gene "${GENE_NAME}" \
            --output_fasta "${TARGET_FASTA}"

    else
        echo "ERROR: Unknown TARGET_MODE=${TARGET_MODE}"
        exit 1

    fi

}

###############################################################################
# ALIGNMENT
###############################################################################

align_sequences(){

    INPUT_FASTA="$1"
    OUTPUT_ALIGNMENT="$2"
    ALIGNMENT_LABEL="$3"

    log "Running Clustal Omega alignment for ${ALIGNMENT_LABEL} sequences"

    clustalo \
        -i "${INPUT_FASTA}" \
        -o "${OUTPUT_ALIGNMENT}" \
        --outfmt=clustal \
        --force
        #--threads "${THREADS}" 

    echo "ALIGNMENT COMPLETED FOR ${ALIGNMENT_LABEL} SEQUENCES"
}
###############################################################################
# GENERATE PHYLOGENETIC TREE
###############################################################################

generate_phylogenetic_tree(){

    ALIGNMENT_FILE="$1"
    TREE_PREFIX="$2"
    TREE_LABEL="$3"

    log "Generating ${TREE_LABEL} phylogenetic tree"

    TREE_START=$(date +%s)

    IQTREE_TMP="${TREE_PREFIX}_tmp"
    mkdir -p "${IQTREE_TMP}"

    iqtree \
        -s "${ALIGNMENT_FILE}" \
        -st DNA \
        -m MFP \
        -bb 1000 \
        -T AUTO \
        --prefix "${IQTREE_TMP}/${GENE_NAME}" \
        > /dev/null 2>&1

    mv "${IQTREE_TMP}/${GENE_NAME}.iqtree" "${TREE_PREFIX}.iqtree"

    mv "${IQTREE_TMP}/${GENE_NAME}.treefile" "${TREE_PREFIX}.treefile"

    rm -rf "${IQTREE_TMP}"

    TREE_END=$(date +%s)

    TREE_RUNTIME=$((TREE_END - TREE_START))

    echo
    echo "================ ${TREE_LABEL} TREE ================"
    echo "TREE FILE      : ${TREE_PREFIX}.treefile"
    echo "IQTREE FILE    : ${TREE_PREFIX}.iqtree"
    echo "RUNTIME (sec)  : ${TREE_RUNTIME}"
    echo "===================================================="
    echo
}

###############################################################################
# TREE STATISTICS
###############################################################################

tree_statistics(){

    TREE_PREFIX="$1"
    TREE_LABEL="$2"

    log "Extracting IQ-TREE statistics for ${TREE_LABEL} tree"

    TOTAL_SEQUENCES=$(grep "Input data:" "${TREE_PREFIX}.iqtree" | awk '{print $3}')

    ALIGNMENT_LENGTH=$(grep "Input data:" "${TREE_PREFIX}.iqtree" | awk '{print $6}')

    CONSTANT_SITES=$(grep "Number of constant sites:" "${TREE_PREFIX}.iqtree" | awk '{print $5}')

    PARSIMONY_SITES=$(grep "Number of parsimony informative sites:" "${TREE_PREFIX}.iqtree" | awk '{print $6}')

    DISTINCT_PATTERNS=$(grep "Number of distinct site patterns:" "${TREE_PREFIX}.iqtree" | awk '{print $6}')

    BEST_MODEL=$(grep "Best-fit model according to BIC:" "${TREE_PREFIX}.iqtree" | awk '{print $6}')

    VARIABLE_SITES=$((ALIGNMENT_LENGTH - CONSTANT_SITES))

    PERCENT_VARIABLE=$(awk -v v="${VARIABLE_SITES}" -v l="${ALIGNMENT_LENGTH}" '
    BEGIN{
        if(l==0)
            printf "0.00"
        else
            printf "%.2f",(v/l)*100
    }')

    echo
    echo "================ ${TREE_LABEL} TREE STATISTICS ================"
    echo "TOTAL SEQUENCES        : ${TOTAL_SEQUENCES}"
    echo "ALIGNMENT LENGTH       : ${ALIGNMENT_LENGTH}"
    echo "CONSTANT SITES         : ${CONSTANT_SITES}"
    echo "VARIABLE SITES         : ${VARIABLE_SITES}"
    echo "PARSIMONY SITES        : ${PARSIMONY_SITES}"
    echo "DISTINCT PATTERNS      : ${DISTINCT_PATTERNS}"
    echo "PERCENT VARIABLE       : ${PERCENT_VARIABLE}"
    echo "BEST MODEL             : ${BEST_MODEL}"
    echo "==============================================================="
    echo
}

###############################################################################
run_target_pipeline(){

    pipeline_info

    create_gene_metadata
    extract_raw_sequences
    run_qc_fasta

    # Gene-level clustering (100% identity to remove exact duplicates)
    cluster_sequences "${RAW_FASTA}" "${RAW_NR_FASTA}" "${RAW_CLUSTER_FILE}" "GENES"

    if [[ "${TARGET_MODE}" == "CONSERVED_REGION" ]]; then

        log "Using CONSERVED REGION strategy"
        # Needed only for conserved-region discovery
        align_sequences \
            "${RAW_NR_FASTA}" \
            "${RAW_ALIGNMENT_FILE}" \
            "RAW"

        generate_phylogenetic_tree "${RAW_ALIGNMENT_FILE}" "${RAW_TREE_PREFIX}" "RAW"

        tree_statistics "${RAW_TREE_PREFIX}" "RAW"

        # find_conserved_regions
        find_conserved_regions || {
            log "No conserved regions found"
            return 1
        }

        extract_conserved_region "${RANK:-1}"

        # Cluster conserved regions to remove duplicates
        cluster_sequences \
            "${CONSERVED_REGION_FASTA}" \
            "${CONSERVED_REGION_NR_FASTA}" \
            "${CONSERVED_REGION_CLUSTER_FILE}" \
            "TARGET CONSERVED REGIONS"

    fi

    create_target_fasta

    align_sequences "${TARGET_FASTA}" "${FINAL_ALIGNMENT_FILE}" "FINAL"

    generate_phylogenetic_tree "${FINAL_ALIGNMENT_FILE}" "${FINAL_TREE_PREFIX}" "FINAL"
    tree_statistics "${FINAL_TREE_PREFIX}" "FINAL"

}

main(){

    OVERALL_START=$(date +%s)

    exec > >(tee -a "${MASTER_LOG}") 2>&1

    echo
    echo "============================================================"
    echo "ALIGNMENT PREP PIPELINE"
    echo "ORGANISM : ${ORGANISM_NAME}"
    echo "============================================================"

    FAILED_TARGETS=()
    SUCCESS_TARGETS=()

    for TARGET_NAME in "${TARGETS[@]}"
    do

        TARGET_START=$(date +%s)

        echo
        echo "============================================================"
        echo "TARGET : ${TARGET_NAME}"
        echo "STARTED: $(date)"
        echo "============================================================"

        eval "$(
            python ${SCRIPT_DIR}/load_config.py \
                "${CONFIG_FILE}" \
                "${TARGET_RECOMMENDATIONS}" \
                "${ORGANISM_NAME}" \
                "${TARGET_NAME}"
            )"

        setup_target_paths

        STATUS="SUCCESS"

        if ! run_target_pipeline
        then
            STATUS="FAILED"
            FAILED_TARGETS+=("${TARGET_NAME}")
        else
            SUCCESS_TARGETS+=("${TARGET_NAME}")
        fi

        TARGET_END=$(date +%s)

        echo
        echo "============================================================"
        echo "TARGET COMPLETED : ${TARGET_NAME}"
        echo "STATUS           : ${STATUS}"
        echo "============================================================"

    done

    OVERALL_END=$(date +%s)

    echo
    echo "============================================================"
    echo "ALL TARGETS COMPLETED"
    echo "TOTAL RUNTIME : $((OVERALL_END - OVERALL_START)) sec"
    echo "============================================================"

    echo
    echo "==================== SUMMARY ===================="

    echo "SUCCESSFUL TARGETS (${#SUCCESS_TARGETS[@]})"

    for target in "${SUCCESS_TARGETS[@]}"
    do
        echo "  ✓ ${target}"
    done

    echo

    echo "FAILED TARGETS (${#FAILED_TARGETS[@]})"

    if [[ ${#FAILED_TARGETS[@]} -eq 0 ]]
    then
        echo "  None"
    else
        for target in "${FAILED_TARGETS[@]}"
        do
            echo "  ✗ ${target}"
        done
    fi

    echo "================================================="
}

main


#conda activate genomic_dx_env

# ./modules/alignment_prep/run_alignment_prep.sh "Escherichia coli" #all targets in biomarker
# ./modules/alignment_prep/run_alignment_prep.sh "Escherichia coli" "stx2A,mcr"
# ./modules/alignment_prep/run_alignment_prep.sh "Escherichia coli" "stx2A"