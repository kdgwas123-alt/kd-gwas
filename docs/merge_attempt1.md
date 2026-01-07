!/bin/bash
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
