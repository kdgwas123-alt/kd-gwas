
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
