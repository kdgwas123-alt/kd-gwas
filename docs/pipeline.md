# GRCh38 ref genome download
DOWNLOAD_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GRCh38_major_release_seqs_for_alignment_pipelines/GCA_000001405.15_GRCh38_full_analysis_set.fna.gz"

# 3. Download the compressed FASTA file (the actual genome)
echo "Downloading the actual GRCh38 reference genome..."
wget $DOWNLOAD_URL

# 4. Unzip the file
# Note: The downloaded file name is GCA_000001405.15_GRCh38_full_analysis_set.fna.gz
gunzip GCA_000001405.15_GRCh38_full_analysis_set.fna.gz

# 5. Rename it to the final, simple name expected by the next scripts
mv GCA_000001405.15_GRCh38_full_analysis_set.fna human_grch38.fa

echo "GRCh38 reference genome downloaded and renamed."

# Download .tsv file with all the ftp links to download 20 genome files with wget 
curl -o filereport_read_run_PRJNA1055092.tsv "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1055092&result=read_run&fields=run_accession,fas# 1. Create the directory
mkdir -p ./SRR_FASTQ_reads

# 2. Extract the first 20 links and download them
# We use tail -n +2 to skip the header row
# We use cut -f 2 to get the second column (fastq_ftp)
# We use tr ';' '\n' because ENA often puts both R1 and R2 links in one cell separated by a semicolon
tail -n +2 filereport_read_run_PRJNA1055092.tsv | head -n 20 | cut -f 2 | tr ';' '\n' | xargs -n 1 -P 4 wget -c -P ./SRR_FASTQ_readstq_ftp,fastq_md5,fastq_bytes&format=tsv"

# Create the bucket in the same region as your VM to avoid egress costs
gcloud storage buckets create gs://unique-genomics-bucket-name --location=us-central1
# This downloads from SRA and streams it directly to your bucket
fasterq-dump --stdout SRR27334198 | gzip | gsutil cp - gs://unique-genomics-bucket-name/raw_data/SRR27334198.fastq.gz

cd ~/references
mv GCA_000001405.15_GRCh38_full_analysis_set.fna human_grch38.fa

# This command creates the .amb, .ann, .bwt, .pac, and .sa files
bwa index human_grch38.fa


#!/bin/bash

# --- CONFIGURATION ---
BUCKET="gs://kd-gwas-20"
REF="/home/kdgwas123/references/human_grch38.fa"
WORK_DIR="/home/kdgwas123/work"

# Create work directory if it doesn't exist
mkdir -p $WORK_DIR

# --- 1. GET VALID SAMPLES ---
# This looks for files > 10MB, extracts the ID, and removes duplicates.
# This automatically ignores the 0-byte files you mentioned.
echo "Scanning bucket for valid data..."
SAMPLES=$(gsutil ls -l ${BUCKET}/raw_data/*.fastq.gz | awk '$1 > 10000000 {print $NF}' | xargs -n 1 basename | sed 's/_[12].fastq.gz//' | sort -u)

echo "Found the following samples to process:"
echo "$SAMPLES"
echo "------------------------------------------"

# --- 2. START THE LOOP ---
for SAMPLE in $SAMPLES; do
    echo "STEP [1/4]: Starting Sample $SAMPLE at $(date)"
    
    # Path definitions
    R1="${BUCKET}/raw_data/${SAMPLE}_1.fastq.gz"
    R2="${BUCKET}/raw_data/${SAMPLE}_2.fastq.gz"
    OUT_BAM="${WORK_DIR}/${SAMPLE}_sorted.bam"

    # --- 3. ALIGNMENT & SORTING ---
    # Using 4 threads (leaves 2 for system stability)
    # Using 2G per thread for sorting (uses 8GB total, very safe)
    echo "STEP [2/4]: Aligning and Sorting..."
    bwa mem -t 4 -M -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" $REF \
      <(gsutil cat $R1) \
      <(gsutil cat $R2) | \
      samtools sort -@ 4 -m 2G -o $OUT_BAM -

    # --- 4. INDEXING & UPLOADING ---
    echo "STEP [3/4]: Indexing and Uploading to Bucket..."
    samtools index $OUT_BAM
    gsutil cp ${OUT_BAM}* ${BUCKET}/aligned_bams/

    # --- 5. CLEANUP & RAM RECOVERY ---
    echo "STEP [4/4]: Cleaning local disk and flushing RAM..."
    rm -f ${OUT_BAM}*
    
    # This is the secret sauce: Clears the RAM cache for a fresh start
    sync; sudo sh -c 'echo 3 > /proc/sys/vm/drop_caches'
    
    echo "COMPLETED: $SAMPLE"
    echo "Current Available RAM: $(free -h | grep Mem | awk '{print $7}')"
    echo "------------------------------------------"
done

echo "ALL SAMPLES FINISHED SUCCESSFULLY."

# 1. Install gcsfuse (if not already done)
export GCSFUSE_REPO=gcsfuse-`lsb_release -c -s`
echo "deb https://packages.cloud.google.com/apt $GCSFUSE_REPO main" | sudo tee /etc/apt/sources.list.d/gcsfuse.list
curl https://packages.cloud.google.com/apt/doc/apt-key.gpg | sudo apt-key add -
sudo apt-get update
sudo apt-get install -y gcsfuse

# 2. Create the mount point and mount the bucket
mkdir -p ~/bucket_data
gcsfuse kd-gwas-20 ~/bucket_data

#!/bin/bash
BIN_VERSION="1.6.0"
OUT_DIR="${HOME}/gvcf_outputs"
MOUNT_DIR="${HOME}/bucket_data/aligned_bams"
mkdir -p "$OUT_DIR"

TOTAL=$(wc -l < ~/bam_list.txt)
CURRENT=0

while read -r BAM_PATH; do
    CURRENT=$((CURRENT + 1))
    SAMPLE_NAME=$(basename "$BAM_PATH" _sorted.bam)
    LOCAL_BAM="$MOUNT_DIR/${SAMPLE_NAME}_sorted.bam"

    echo "========================================================="
    echo "PROGRESS: [$CURRENT / $TOTAL]"
    echo "ANALYZING: $SAMPLE_NAME"
    
    if [ -f "$OUT_DIR/${SAMPLE_NAME}.g.vcf.gz" ]; then
        echo "STATUS: Skipping (Already exists)."
        continue
    fi

    # Run DeepVariant as your user to match the GCSFuse permissions
    sudo docker run \
      -u $(id -u):$(id -g) \
      --memory="36g" \
      -v "${HOME}:${HOME}" \
      google/deepvariant:"${BIN_VERSION}" \
      /opt/deepvariant/bin/run_deepvariant \
      --model_type=WGS \
      --ref="${HOME}/references/human_grch38.fa" \
      --reads="$LOCAL_BAM" \
      --output_vcf="$OUT_DIR/${SAMPLE_NAME}.vcf.gz" \
      --output_gvcf="$OUT_DIR/${SAMPLE_NAME}.g.vcf.gz" \
      --num_shards=$(nproc)

    echo "STATUS: Completed $SAMPLE_NAME at $(date)"
done < ~/bam_list.txt

#!/bin/bash
set -e # Exit immediately if a command fails

# Ensure output directory exists
mkdir -p /home/kdgwas123/kd_gwas_project/data_binary

# Define the case file path
CASE_BCF="/home/kdgwas123/cases_full_genome.bcf"

# Loop through chromosomes
for chr in {1..22} X Y; do
    echo "--------------------------------------------"
    echo "Processing Chromosome: chr${chr} at $(date)"
    echo "--------------------------------------------"

    # 1. Download KGP reference for this chromosome
    gsutil cp gs://brain-genomics-public/research/cohort/1KGP/cohort_dv_glnexus_opt/v3_missing2ref/cohort-chr${chr}.release_missing2ref.vcf.gz* .

    # 2. Extract cases for this chromosome
    bcftools view --threads 24 "$CASE_BCF" --regions chr${chr} -Oz -o temp_cases_chr${chr}.vcf.gz
    bcftools index temp_cases_chr${chr}.vcf.gz

    # 3. Merge Cases + Controls
    bcftools merge --threads 24 \
        temp_cases_chr${chr}.vcf.gz \
        cohort-chr${chr}.release_missing2ref.vcf.gz \
        -Oz -o merged_chr${chr}.vcf.gz

    # 4. Convert to PLINK Binary
    plink --vcf merged_chr${chr}.vcf.gz \
          --const-fid 0 \
          --vcf-half-call m \
          --make-bed \
          --out /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}

    # 5. Cleanup huge files to save disk space
    rm cohort-chr${chr}.release_missing2ref.vcf.gz*
    rm temp_cases_chr${chr}.vcf.gz*
    rm merged_chr${chr}.vcf.gz

    echo "Finished chr${chr}."
done

echo "ALL CHROMOSOMES COMPLETE!"

for chr in {1..22} X Y; do
    plink --bfile /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr} \
          --set-missing-var-ids @:#:\$1:\$2 \
          --make-bed \
          --out /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_clean
done

# 1. Create the unique index and links (Takes < 2 mins)
for chr in {1..22} X Y; do
    awk 'BEGIN{OFS="\t"} {$2=$1":"$4":"$5":"$6; print $0}' /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_clean.bim > /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2.bim
    ln -sf /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_clean.bed /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2.bed
    ln -sf /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_clean.fam /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2.fam
done

# 2. Update the merge list
ls /home/kdgwas123/kd_gwas_project/data_binary/*_v2.bim | grep -v "study_chr1_v2.bim" | sed 's/\.bim//g' > /home/kdgwas123/kd_gwas_project/data_binary/merge_list_v2.txt

# 3. Final Merge Command (The big one)
plink --bfile /home/kdgwas123/kd_gwas_project/data_binary/study_chr1_v2 \
      --merge-list /home/kdgwas123/kd_gwas_project/data_binary/merge_list_v2.txt \
      --make-bed \
      --out /home/kdgwas123/kd_gwas_project/data_binary/kd_full_genome

# Initialize the report file with headers
echo -e "Chromosome\tDuplicate_Count" > /home/kdgwas123/kd_gwas_project/data_binary/duplicate_report.txt

for chr in {1..22} X Y; do
    echo "Processing Chromosome ${chr}..."
    
    # 1. Find the duplicates
    plink --bfile /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2 \
          --list-duplicate-vars suppress-first \
          --make-bed \
          --out /home/kdgwas123/kd_gwas_project/data_binary/temp_chr${chr}
    
    # 2. Count duplicates and add to report
    if [ -f /home/kdgwas123/kd_gwas_project/data_binary/temp_chr${chr}.dupvar ]; then
        count=$(wc -l < /home/kdgwas123/kd_gwas_project/data_binary/temp_chr${chr}.dupvar)
        echo -e "Chr${chr}\t${count}" >> /home/kdgwas123/kd_gwas_project/data_binary/duplicate_report.txt
        
        # 3. Create the 'ready' file excluding them
        plink --bfile /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2 \
              --exclude /home/kdgwas123/kd_gwas_project/data_binary/temp_chr${chr}.dupvar \
              --make-bed \
              --out /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_ready
    else
        echo -e "Chr${chr}\t0" >> /home/kdgwas123/kd_gwas_project/data_binary/duplicate_report.txt
        # If no duplicates, link v2 to ready
        ln -sf /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2.bed /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_ready.bed
        ln -sf /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2.bim /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_ready.bim
        ln -sf /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_v2.fam /home/kdgwas123/kd_gwas_project/data_binary/study_chr${chr}_ready.fam
    fi

    # 4. Clean up temp files
    rm /home/kdgwas123/kd_gwas_project/data_binary/temp_chr${chr}*
done

# 1. Start with just Chromosome 1
cp study_chr1_ready.bed kd_full_genome.bed
cp study_chr1_ready.bim kd_full_genome.bim
cp study_chr1_ready.fam kd_full_genome.fam

# 2. Loop through the rest and merge them one at a time
for chr in {2..22} X Y; do
    echo "Merging Chromosome ${chr}..."
    plink --bfile kd_full_genome \
          --bmerge study_chr${chr}_ready \
          --make-bed \
          --memory 40000 \
          --out kd_full_genome_temp
    
    # Move the new combined file to the main name
    mv kd_full_genome_temp.bed kd_full_genome.bed
    mv kd_full_genome_temp.bim kd_full_genome.bim
    mv kd_full_genome_temp.fam kd_full_genome.fam
done

#!/bin/bash

handle_failure() {
    echo "CRITICAL ERROR: $1"
    sudo poweroff
}

merge_block() {
    NAME=$1
    START=$2
    OTHERS=$3
    
    echo "--- Starting Block $NAME ---"
    cp study_chr${START}_ready.bed ${NAME}.bed || handle_failure "Copy failed"
    cp study_chr${START}_ready.bim ${NAME}.bim
    cp study_chr${START}_ready.fam ${NAME}.fam
    rm study_chr${START}_ready.*

    for chr in $OTHERS; do
        # The script naturally WAITS here until PLINK is 100% done
        plink --bfile $NAME --bmerge study_chr${chr}_ready --make-bed --memory 80000 --out ${NAME}_temp
        
        if [ $? -eq 0 ]; then
            mv ${NAME}_temp.bed ${NAME}.bed
            mv ${NAME}_temp.bim ${NAME}.bim
            mv ${NAME}_temp.fam ${NAME}.fam
            rm study_chr${chr}_ready.*
            
            # This ensures the disk is actually finished writing before the next loop
            sync
            echo "Finished Chr $chr"
        else
            handle_failure "Merge failed on Chr $chr"
        fi
    done
}
# Delete above code bc this was code used
# --- Execute Sequential Blocks ---
merge_block "q1" "1" "2 3 4 5"
sync # Extra breather between quarters

merge_block "q2" "6" "7 8 9 10"
sync

merge_block "q3" "11" "12 13 14 15"
sync

merge_block "q4" "16" "17 18 19 20 21 22 X Y"
sync

# --- Grand Merge ---
echo "q2" > final_list.txt
echo "q3" >> final_list.txt
echo "q4" >> final_list.txt

plink --bfile q1 --merge-list final_list.txt --make-bed --memory 85000 --out kd_full_genome

if [ $? -eq 0 ]; then
    echo "ALL DONE. SHUTTING DOWN TO SAVE MONEY."
    rm q1.* q2.* q3.* q4.* final_list.txt
    sudo poweroff
else
    handle_failure "Grand Merge Failed"
fi

# 1. Clean up artifacts
rm -f merge_a* merge_b* kd_full_genome*

# 2. Identify and remove variants with alleles > 80 chars
for i in q1 q2 q3 q4; do
  echo "Filtering long alleles from $i..."
  # This creates a list of SNPs where BOTH alleles are <= 80 chars
  awk '{ if (length($5) <= 80 && length($6) <= 80) print $2 }' ${i}.bim > ${i}_keep.txt
  
  # Create a clean version of the quarter
  plink --bfile $i --extract ${i}_keep.txt --make-bed --out ${i}_clean
done

# 3. Run the merge using the 'clean' files
(
  plink --bfile q1_clean --bmerge q2_clean --make-bed --memory 60000 --out merge_a && \
  plink --bfile merge_a --bmerge q3_clean --make-bed --memory 60000 --out merge_b && \
  plink --bfile merge_b --bmerge q4_clean --make-bed --memory 60000 --out kd_full_genome
) || echo "Merge still failed. We may need to go shorter than 80 chars."

# 4. Final Cleanup of intermediate clean files and Shutdown
rm q*_clean.* q*_keep.txt
sudo sync && sleep 60 && sudo poweroff

awk '{ if ($2 ~ /^SRR/) print $1, $2, 2; else print $1, $2, 1 }' kd_full_genome.fam > kd_phenotypes.txt

# Extract only the X chromosome using the memory-efficient PLINK 2.0
plink2 --bfile kd_full_genome --chr X --make-bed --out kd_chrX_subset
# Run the sex check on the small subset
plink --bfile kd_chrX_subset --check-sex --out sex_check_results

# 1. Create the phenotype helper file
awk '{ if ($2 ~ /^SRR/) print $1, $2, 2; else print $1, $2, 1 }' kd_full_genome.fam > kd_phenotypes.txt

# 2. Generate the final analysis-ready dataset
plink2 --bfile kd_full_genome \
       --pheno kd_phenotypes.txt \
       --update-sex sex_check_results.sexcheck col-num=3 \
       --make-bed \
       --out kd_ready
# 1. Create a clean mapping: F > 0.8 = Male (1), F < 0.4 = Female (2)
awk 'NR > 1 {print 0, $2, ($6 > 0.8 ? 1 : 2)}' sex_check_results.sexcheck > final_sex_map.txt

# 2. Update the dataset with these clean integers
plink2 --bfile kd_ready \
       --update-sex final_sex_map.txt \
       --make-just-fam \
       --out kd_ready

# 3. Double-check the result
tail -n 20 kd_ready.fam

ls ~/gvcf_outputs/SRR*.vcf.gz | grep -v "\.g\.vcf\.gz$" > vcf_cases.list

bcftools merge --force-samples -r chr22 \

  kgp_22.vcf.gz \

  $(cat vcf_cases.list) \

  -Ov -o merged_22_final_FIXED.vcf

bcftools view -H merged_22_final_FIXED.vcf | awk '$10 != "./." && $2505 != "./."' | head -n 10 | cut -f 1,2,10,2505-2516

#!/bin/bash
# ------------------------------------------------------------------
# GWAS Merging Pipeline - Optimized for Disk and Budget
# Machine: 12 vCPUs, 80GB RAM | Disk: 394GB
# ------------------------------------------------------------------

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