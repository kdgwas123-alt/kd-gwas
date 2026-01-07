
# 1. RIGOROUS ERROR HANDLING
set -e
set -o pipefail

# Log all output to a file for review
LOGFILE="/home/kdgwas123/diag_test/genome_process.log"
exec > >(tee -i "$LOGFILE") 2>&1

# 2. EMERGENCY TRAP (The Dead Man's Switch)
cleanup_and_shutdown() {
    local exit_code=$?
    echo "------------------------------------------------"
    echo "EXIT SIGNAL RECEIVED. Code: $exit_code"
    
    # Kill any hanging processes so they don't block poweroff
    echo "Cleaning up lingering processes..."
    killall bcftools gsutil 2>/dev/null || true
    
    # Clear system RAM cache
    sync
    sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches' || true
    
    echo "SHUTTING DOWN VM AT $(date)"
    echo "------------------------------------------------"
    # Power off to stop the billing clock
    sudo poweroff
}

trap cleanup_and_shutdown ERR EXIT SIGINT SIGTERM

# 3. CONFIGURATION
MY_BUCKET="gs://kd-gwas-20/merge_vcf"
GS_PATH="gs://brain-genomics-public/research/cohort/1KGP/cohort_dv_glnexus_opt/v3_missing2ref"
CASE_LIST="/home/kdgwas123/diag_test/vcf_cases.list"
WORKING_DIR="/home/kdgwas123/diag_test"

cd "$WORKING_DIR"

# Chromosomes to process (1-21, X, Y)
CHRS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 X Y)

echo "Pipeline started on $(hostname) at $(date)"

# 4. MAIN LOOP
for chr in "${CHRS[@]}"; do
    echo "========== STARTING CHROMOSOME $chr =========="
    
    # Allocate 10 hours for massive chromosomes (1-3), 5 hours for others
    TIME_LIMIT="5h"
    [[ "$chr" =~ ^(1|2|3)$ ]] && TIME_LIMIT="10h"

    # Using a subshell with timeout to ensure individual chr stalls don't hang the VM
    timeout "$TIME_LIMIT" bash -c "
        set -e
        # A. Download (e.g., Chr 1 is ~73GB)
        echo 'Step A: Downloading from Public Bucket...'
        gsutil -m cp '${GS_PATH}/cohort-chr${chr}.release_missing2ref.vcf.gz' 'kgp_in.vcf.gz'
        gsutil -m cp '${GS_PATH}/cohort-chr${chr}.release_missing2ref.vcf.gz.tbi' 'kgp_in.vcf.gz.tbi'

        # B. ID Fix (Standardizing variant IDs for merging)
        echo 'Step B: Fixing Variant IDs...'
        bcftools annotate --threads 12 --set-id '%CHROM:%POS:%REF:%FIRST_ALT' 'kgp_in.vcf.gz' -Oz -o 'kgp_fixed.vcf.gz'
        bcftools index --threads 12 'kgp_fixed.vcf.gz'

        # C. MID-LOOP DISK CLEANUP (Critical for Chromosome 1)
        # Delete raw input files immediately to free up ~73GB before the merge starts
        echo 'Step C: Freeing disk space before merge...'
        rm -f 'kgp_in.vcf.gz' 'kgp_in.vcf.gz.tbi'

        # D. Merge with Cases (Single-line to prevent backslash errors)
        echo 'Step D: Merging with Case VCFs...'
        bcftools merge --threads 12 --force-samples -r 'chr${chr}' 'kgp_fixed.vcf.gz' \$(cat $CASE_LIST) -Oz -o 'merged_chr${chr}_final.vcf.gz'

        # E. Upload final result
        echo 'Step E: Uploading to Private Bucket...'
        gsutil -m cp 'merged_chr${chr}_final.vcf.gz' '$MY_BUCKET/'

        # F. Final Local Cleanup
        rm -f 'kgp_fixed.vcf.gz'* 'merged_chr${chr}_final.vcf.gz'
    "

    # Purge RAM between chromosomes to prevent OOM (Out of Memory)
    sync
    sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches' || true
    echo "========== FINISHED CHROMOSOME $chr AT $(date) =========="
done

echo "ALL TASKS COMPLETE. POWERING OFF."