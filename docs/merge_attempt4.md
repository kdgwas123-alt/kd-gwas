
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
