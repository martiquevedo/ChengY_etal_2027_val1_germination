#!/bin/bash

conda load macs3

# Input and output dirs
in=/mnt/g/Julia_lab/sorted_bams_subsampled_nuclear
out=/mnt/g/Julia_lab/macs3
tmp=/home/cuquito/tmp_processing

# Genome size for Arabidopsis
gsize=1.191e8

# Parallel settings
threads=2       # how many BAMs to process in parallel

mkdir -p "$out" "$tmp"

# Process all BAMs
find "$in" -maxdepth 1 -name "*_subsampled.bam" \
| parallel -j $threads '
    f={};
    input=$(basename $f .bam);

    echo "Processing $input ..."
    cp "$f" "'$tmp'/$input.bam"
    cp "$f.bai" "'$tmp'/$input.bam.bai"

    # Run MACS3 broad peak calling
    macs3 callpeak \
        -t "'$tmp'/$input.bam" \
        --broad \
        -g '$gsize' \
        --broad-cutoff 0.05 \
        -n ${input}_broad0.05 \
        --outdir "'$tmp'"

    # Run MACS3 narrow peak calling
    macs3 callpeak \
        -t "'$tmp'/$input.bam" \
        -g '$gsize' \
        -p 0.1 \
        -n ${input}_p0.1 \
        --outdir "'$tmp'"

    # Move results back
    mv "'$tmp'/${input}_broad0.05"* "'$out'"/
    mv "'$tmp'/${input}_p0.1"* "'$out'"/

    # Cleanup
    rm "'$tmp'/$input.bam" "'$tmp'/$input.bam.bai"
    echo "Done with $input"
'
