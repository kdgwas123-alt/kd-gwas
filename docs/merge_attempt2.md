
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
