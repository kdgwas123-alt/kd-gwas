#!/bin/bash

# 1. PREPARATION
# Create a fresh list of all BAM files in the bucket
gsutil ls gs://kd-gwas-20/aligned_bams/*.bam > bam_list.txt

# Count total lines using input redirection (<) to get a clean number
TOTAL=$(wc -l < bam_list.txt)
COUNT=0

# Initialize the report file with a single (>) to wipe any old data
echo "GWAS QUALITY CONTROL REPORT" > final_qc_report.txt
echo "Report started at: $(date)" >> final_qc_report.txt
echo "Total samples to process: $TOTAL" >> final_qc_report.txt
echo "-------------------------------------------" >> final_qc_report.txt

# 2. THE PROCESSING LOOP
# 'read -r' ensures backslashes in filenames aren't mangled
while read -r file; do
    ((COUNT++))
    
    # Visual Progress in Terminal
    echo "==========================================="
    echo "PROGRESS: [$COUNT / $TOTAL]"
    echo "ANALYZING: $file"
    echo "TIME: $(date +%H:%M:%S)"
    
    # STEP A: Check File Size
    # Use 'stat' to get metadata, 'grep' for the size line, and 'awk' for the value
    SIZE=$(gsutil stat "$file" | grep "Content-Length" | awk '{print $2}')
    
    # Calculate GB using 'bc' (Basic Calculator) for decimal math
    SIZE_GB=$(echo "scale=2; $SIZE/1024/1024/1024" | bc)
    
    # STEP B: Filter Empty/Corrupt Files
    # If size is less than 1,000,000 bytes (1MB), it's a "shell" BAM
    if [ "$SIZE" -lt 1000000 ]; then
        echo "STATUS: !! DELETING !! (Empty/Corrupt file detected)"
        # Delete both the BAM and the .bai index
        gsutil rm "$file" "$file.bai"
        echo "REMOVED: $file" >> final_qc_report.txt
    else
        echo "STATUS: HEALTHY ($SIZE_GB GB). Running Deep Analysis..."
        
        # Write sample header to report using append (>>)
        echo "SAMPLE: $file" >> final_qc_report.txt
        echo "SIZE: $SIZE_GB GB" >> final_qc_report.txt
        
        # STEP C: Chromosome Header Check
        # '-H' prints only the BAM header; 'grep -c @SQ' counts reference sequences
        CHROMS=$(gsutil cat "$file" | samtools view -H | grep -c "@SQ")
        echo "REFERENCE CONTIGS: $CHROMS" >> final_qc_report.txt
        
        # STEP D: Flagstat Metrics
        # Stream data from cloud directly into samtools flagstat
        echo "ALIGNMENT STATISTICS:" >> final_qc_report.txt
        gsutil cat "$file" | samtools flagstat - >> final_qc_report.txt
        
        # Add a visual separator and a newline (-e interprets \n)
        echo "-------------------------------------------" >> final_qc_report.txt
        echo -e "\n" >> final_qc_report.txt
        
        echo "DONE: $file processed successfully."
    fi
    
done < bam_list.txt

# 3. FINALIZATION
echo "==========================================="
echo "ALL FINISHED! Report generated: final_qc_report.txt"