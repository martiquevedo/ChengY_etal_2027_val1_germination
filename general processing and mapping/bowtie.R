#!/bin/bash

# Activate bowtie2 environment
conda activate bowtie2

# Input and output dirs
in=/mnt/g/Julia_lab/trimmed
out=/mnt/g/Julia_lab/bowtie
tmp=/home/cuquito/tmp_processing

# Bowtie2 index
index=~/common_data/TAIR10_new/TAIR10_index/TAIR10_index
# Parallel settings
threads=2   # how many samples to run in parallel
cpus=7      # how many CPU threads bowtie2 uses per sample

mkdir -p "$out" "$tmp"

# Process all paired-end FASTQs
find "$in" -maxdepth 1 -name "*_pair1.fq.gz" \
| parallel -j $threads '
    f1={}
    f2=$(echo $f1 | sed "s/_pair1.fq.gz/_pair2.fq.gz/")
    sample=$(basename $f1 _pair1.fq.gz)

    echo "Processing $sample ..."

    # Copy to tmp for speed
    cp "$f1" "'$tmp'/${sample}_pair1.fq.gz"
    cp "$f2" "'$tmp'/${sample}_pair2.fq.gz"

    # Run bowtie2, output BAM directly
    bowtie2 --very-sensitive -X 2000 --dovetail -p '$cpus' \
        -x '$index' \
        -1 "'$tmp'/${sample}_pair1.fq.gz" \
        -2 "'$tmp'/${sample}_pair2.fq.gz" \
    | samtools view -bS - > "'$tmp'/${sample}_mapped.bam"

    # Move BAM back to output dir
    mv "'$tmp'/${sample}_mapped.bam" "'$out'/"

    # Cleanup
    rm "'$tmp'/${sample}_pair1.fq.gz" "'$tmp'/${sample}_pair2.fq.gz"

    echo "Done with $sample"
'
