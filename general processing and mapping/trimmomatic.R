#!/bin/bash

# Activate conda env containing Trimmomatic
conda activate bowtie2

# Input and output dirs
in=/mnt/e/bioinfo/Julia_lab/ATAC_germination/01.RawData
out=/mnt/e/bioinfo/Julia_lab/ATAC_germination/02.trimmed
tmp=/home/cuquito/tmp_processing

mkdir -p "$out" "$tmp"

threads=2  # number of samples processed in parallel

# Find all *_1.fq.gz files
find "$in" -maxdepth 1 -name "*_1.fq.gz" \
| parallel -j $threads '
    f1={}
    f2=$(echo $f1 | sed "s/_1.fq.gz/_2.fq.gz/")

    # Sample name = everything before "_1.fq.gz"
    sample=$(basename $f1 _1.fq.gz)

    echo "Processing $sample ..."

    # Copy to tmp for WSL speed
    cp "$f1" "'$tmp'/${sample}_1.fq.gz"
    cp "$f2" "'$tmp'/${sample}_2.fq.gz"

    # Run Trimmomatic PE
    trimmomatic PE -threads 4 -phred33 \
        "'$tmp'/${sample}_1.fq.gz" \
        "'$tmp'/${sample}_2.fq.gz" \
        "'$out'/${sample}_R1_trimmed.fq.gz" \
        "'$out'/${sample}_R1_unpaired.fq.gz" \
        "'$out'/${sample}_R2_trimmed.fq.gz" \
        "'$out'/${sample}_R2_unpaired.fq.gz" \
        ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:25

    # Remove temp copies
    rm "'$tmp'/${sample}_1.fq.gz" "'$tmp'/${sample}_2.fq.gz"

    echo "Done with $sample"
'
