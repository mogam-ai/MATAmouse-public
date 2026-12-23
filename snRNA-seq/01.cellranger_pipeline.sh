#!/bin/bash
# =============================================================================
# CellRanger Multi-Sample Processing Pipeline
# =============================================================================

set -e  # Exit on any error
set -u  # Exit on undefined variables
set -o pipefail  # Exit on pipe failures

# =============================================================================
# Configuration - EDIT THESE PATHS AS NEEDED
# =============================================================================

# Paths - MODIFY THESE FOR YOUR SETUP
FASTQ_DIR="${FASTQ_DIR:-./rawdata_scRNA/merged_fastq}"
TRANSCRIPTOME="${TRANSCRIPTOME:-./reference/GRCm39}"
OUTPUT_DIR="${OUTPUT_DIR:-$(pwd)}"
SAMPLE_LIST_FILE="${SAMPLE_LIST_FILE:-sample_list.txt}"

# SLURM settings - MODIFY FOR YOUR CLUSTER
PARTITION="${PARTITION:-cpu-r6-4x}"
CORES="${CORES:-32}"
MEMORY="${MEMORY:-64}"

# Print configuration
echo "=== CellRanger Pipeline Configuration ==="
echo "FASTQ_DIR: ${FASTQ_DIR}"
echo "TRANSCRIPTOME: ${TRANSCRIPTOME}"
echo "OUTPUT_DIR: ${OUTPUT_DIR}"
echo "SAMPLE_LIST_FILE: ${SAMPLE_LIST_FILE}"
echo "PARTITION: ${PARTITION}"
echo "CORES: ${CORES}"
echo "MEMORY: ${MEMORY}GB"
echo "========================================"
echo ""

# =============================================================================
# Step 1: Generate sample list from fastq files
# =============================================================================

generate_sample_list() {
    echo "Generating sample list from fastq files..."
    
    # Extract unique sample names from fastq files
    ls ${FASTQ_DIR}/*_R1_001.fastq.gz | \
    sed 's/.*\///g' | \
    sed 's/_S[0-9]*_L[0-9]*_R1_001\.fastq\.gz//g' | \
    sort | uniq > ${SAMPLE_LIST_FILE}
    
    echo "Sample list generated:"
    cat ${SAMPLE_LIST_FILE}
    echo ""
}

# =============================================================================
# Step 2: Individual sample processing script
# =============================================================================

create_cellranger_script() {
    cat > cellranger_single.sh << EOF
#!/bin/bash
set -e
set -u
set -o pipefail

# Get sample name from argument
SAMPLE_NAME=\$1
FASTQ_DIR="${FASTQ_DIR}"
TRANSCRIPTOME="${TRANSCRIPTOME}"
CORES=${CORES}
MEMORY=${MEMORY}

echo "=============================================="
echo "Processing sample: \${SAMPLE_NAME}"
echo "Start time: \$(date)"
echo "FASTQ_DIR: \${FASTQ_DIR}"
echo "TRANSCRIPTOME: \${TRANSCRIPTOME}"
echo "=============================================="

# Check if fastq files exist for this sample
if ! ls \${FASTQ_DIR}/\${SAMPLE_NAME}_S*_L*_R1_001.fastq.gz >/dev/null 2>&1; then
    echo "ERROR: No R1 fastq files found for sample \${SAMPLE_NAME}"
    echo "Looking in: \${FASTQ_DIR}"
    exit 1
fi

echo "Found fastq files for \${SAMPLE_NAME}:"
ls \${FASTQ_DIR}/\${SAMPLE_NAME}_S*_L*_*.fastq.gz

# Run cellranger count
echo "Running cellranger count..."
cellranger count \\
    --id="\${SAMPLE_NAME}" \\
    --transcriptome="\${TRANSCRIPTOME}" \\
    --fastqs="\${FASTQ_DIR}" \\
    --sample="\${SAMPLE_NAME}" \\
    --localcores=\${CORES} \\
    --localmem=\${MEMORY} \\
    --disable-ui

echo "=============================================="
echo "Sample \${SAMPLE_NAME} completed successfully!"
echo "End time: \$(date)"
echo "=============================================="
EOF

    chmod +x cellranger_single.sh
    echo "Created cellranger_single.sh script with current configuration"
}

# =============================================================================
# Step 3: Submit jobs for all samples
# =============================================================================

submit_all_jobs() {
    echo "Submitting cellranger jobs for all samples..."
    
    if [[ ! -f ${SAMPLE_LIST_FILE} ]]; then
        echo "ERROR: Sample list file ${SAMPLE_LIST_FILE} not found!"
        exit 1
    fi
    
    job_ids=()
    
    while IFS= read -r sample_name; do
        # Skip empty lines and comments
        [[ -z "$sample_name" || "$sample_name" =~ ^#.*$ ]] && continue
        
        echo "Submitting job for sample: ${sample_name}"
        
        job_id=$(sbatch \
            --partition=${PARTITION} \
            --ntasks=${CORES} \
            --job-name="cr_${sample_name}" \
            --output="cellranger_${sample_name}_%j.out" \
            --error="cellranger_${sample_name}_%j.err" \
            --time=24:00:00 \
            --wrap="./cellranger_single.sh ${sample_name}" | \
            awk '{print $4}')
        
        job_ids+=($job_id)
        echo "  Job ID: ${job_id}"
        
    done < ${SAMPLE_LIST_FILE}
    
    echo ""
    echo "Submitted ${#job_ids[@]} jobs:"
    printf '%s\n' "${job_ids[@]}"
}

# =============================================================================
# Step 4: Submit specific samples (like your original script)
# =============================================================================

submit_specific_samples() {
    local pattern="$1"
    echo "Submitting jobs for samples matching pattern: ${pattern}"
    
    if [[ ! -f ${SAMPLE_LIST_FILE} ]]; then
        echo "ERROR: Sample list file ${SAMPLE_LIST_FILE} not found!"
        exit 1
    fi
    
    job_ids=()
    
    while IFS= read -r sample_name; do
        # Skip empty lines and comments
        [[ -z "$sample_name" || "$sample_name" =~ ^#.*$ ]] && continue
        
        # Check if sample matches pattern
        if [[ "$sample_name" =~ $pattern ]]; then
            echo "Submitting job for sample: ${sample_name}"
            
            job_id=$(sbatch \
                --partition=${PARTITION} \
                --ntasks=${CORES} \
                --job-name="cr_${sample_name}" \
                --output="cellranger_${sample_name}_%j.out" \
                --error="cellranger_${sample_name}_%j.err" \
                --time=24:00:00 \
                --wrap="./cellranger_single.sh ${sample_name}" | \
                awk '{print $4}')
            
            job_ids+=($job_id)
            echo "  Job ID: ${job_id}"
        fi
        
    done < ${SAMPLE_LIST_FILE}
    
    echo ""
    echo "Submitted ${#job_ids[@]} jobs for pattern '${pattern}':"
    printf '%s\n' "${job_ids[@]}"
}

# =============================================================================
# Step 5: Monitor jobs
# =============================================================================

monitor_jobs() {
    echo "Monitoring cellranger jobs..."
    echo "Use 'squeue -u $(whoami) | grep cr_' to check job status"
    echo "Use 'scancel <job_id>' to cancel specific jobs"
    echo ""
    echo "Current jobs:"
    squeue -u $(whoami) | grep cr_ || echo "No cellranger jobs found"
}

# =============================================================================
# Step 6: Aggregate results (optional)
# =============================================================================

create_aggregation_csv() {
    echo "Creating aggregation CSV for cellranger aggr..."
    
    # Create aggregation CSV
    cat > aggregation.csv << 'EOF'
sample_id,molecule_h5
EOF

    # Add each completed sample
    for sample_dir in */; do
        if [[ -d "${sample_dir}" && -f "${sample_dir}/outs/molecule_info.h5" ]]; then
            sample_name=$(basename "${sample_dir}")
            echo "${sample_name},${PWD}/${sample_dir}/outs/molecule_info.h5" >> aggregation.csv
        fi
    done
    
    echo "Aggregation CSV created:"
    cat aggregation.csv
}

run_aggregation() {
    if [[ ! -f "aggregation.csv" ]]; then
        echo "Creating aggregation CSV first..."
        create_aggregation_csv
    fi
    
    echo "Running cellranger aggr..."
    cellranger aggr \
        --id=aggregated_samples \
        --csv=aggregation.csv \
        --localcores=${CORES} \
        --localmem=${MEMORY}
}

# =============================================================================
# Main execution
# =============================================================================

case "${1:-help}" in
    "generate-list")
        generate_sample_list
        ;;
    "create-script")
        create_cellranger_script
        ;;
    "submit-all")
        create_cellranger_script
        submit_all_jobs
        ;;
    "submit-pattern")
        if [[ -z "${2:-}" ]]; then
            echo "Usage: $0 submit-pattern <pattern>"
            echo "Example: $0 submit-pattern 'control'"
            exit 1
        fi
        create_cellranger_script
        submit_specific_samples "$2"
        ;;
    "monitor")
        monitor_jobs
        ;;
    "aggregate")
        create_aggregation_csv
        ;;
    "run-aggr")
        run_aggregation
        ;;
    "help"|*)
        echo "CellRanger Multi-Sample Processing Pipeline"
        echo ""
        echo "Usage: $0 <command> [options]"
        echo ""
        echo "Commands:"
        echo "  generate-list     Generate sample list from fastq files"
        echo "  create-script     Create individual sample processing script"
        echo "  submit-all        Submit jobs for all samples"
        echo "  submit-pattern    Submit jobs for samples matching pattern"
        echo "  monitor          Monitor running jobs"
        echo "  aggregate        Create aggregation CSV"
        echo "  run-aggr         Run cellranger aggr on all samples"
        echo "  help             Show this help message"
        echo ""
        echo "Environment Variables (optional):"
        echo "  FASTQ_DIR         Path to fastq files (default: current config)"
        echo "  TRANSCRIPTOME     Path to reference transcriptome (default: current config)"
        echo "  PARTITION         SLURM partition (default: current config)"
        echo "  CORES             Number of cores (default: current config)"
        echo "  MEMORY            Memory in GB (default: current config)"
        echo ""
        echo "Examples:"
        echo "  $0 generate-list"
        echo "  $0 submit-all"
        echo "  $0 submit-pattern 'control'"
        echo "  $0 submit-pattern 'Denervated_GA'"
        echo "  $0 monitor"
        echo ""
        echo "To change paths:"
        echo "  FASTQ_DIR=/path/to/fastqs $0 submit-all"
        echo "  TRANSCRIPTOME=/path/to/ref FASTQ_DIR=/path/to/fastqs $0 submit-all"
        ;;
esac
