# Input folder with BAMs
in=03.bowtie/
 
 # Input folder with BAMs (including subfolders)
  in="04.bams_filtered"
  out="./read_counts_summary.tsv"
  
  # Header for output file
  echo -e "Sample\tNuclear_Chr1-5_Mapped\tChloroplast_Mapped\tMitochondria_Mapped" > "$out"
  
  # Loop through BAMs recursively
  find "$in" -type f -name "*.bam" | while read -r bam; do
  sample=$(basename "$bam" .bam)
  
  # Sum mapped reads for chr1–5
  nuclear=$(samtools idxstats "$bam" | awk '$1 ~ /^[1-5]$/ {sum += $3} END {print sum+0}')
  
  # Sum mapped reads for chloroplast
  chloroplast=$(samtools idxstats "$bam" | awk '$1=="chloroplast" {sum += $3} END {print sum+0}')
  
  # Sum mapped reads for mitochondria
  mitochondria=$(samtools idxstats "$bam" | awk '$1=="mitochondria" {sum += $3} END {print sum+0}')
  
  # Append result to file
  echo -e "${sample}\t${nuclear}\t${chloroplast}\t${mitochondria}" >> "$out"
  done
  
  echo "Summary written to $out"