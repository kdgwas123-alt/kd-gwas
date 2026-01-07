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
gcloud storage buckets create gs://kd-gwas-29 --location=us-central1
# This downloads from SRA and streams it directly to your bucket
fasterq-dump --stdout SRR27334198 | gzip | gsutil cp - gs://kd-gwas-20/raw_data/SRR27334198.fastq.gz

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


