#!/bin/bash

# Path to your table (remember to change Rstudio path to shell path)
TABLE="12.newTMM/scale_factors_for_bigwig.txt"

# Output directory for bigWigs
OUTDIR="13.TMM_bigwigs"
mkdir -p "$OUTDIR"

# Bin size (adjust if needed)
BINSIZE=10

# Loop through table, skipping header
tail -n +2 "$TABLE" | while IFS=$'\t' read -r file condition group scale_factor
do
bam="$file"
sf="$scale_factor"

# Extract basename without .bam
base=$(basename "$bam" .bam)

echo "Processing $base with scale factor $sf"

bamCoverage \
-b "$bam" \
-o "$OUTDIR/${base}.TMM.bw" \
--binSize $BINSIZE \
--scaleFactor "$sf" \
--normalizeUsing None \
--extendReads \
--centerReads
done


#THEN MERGE
bigwigCompare \
--bigwig1 ATAC_YJ_GC_C1.TMM.bw \
--bigwig2 ATAC_YJ_GC_C2.TMM.bw \
--operation mean \
-o Col0_mean.TMM.bw

bigwigCompare \
--bigwig1 ATAC_YJ_GC_V1.TMM.bw \
--bigwig2 ATAC_YJ_GC_V2.TMM.bw \
--operation mean \
-o val1_mean.TMM.bw

# Compute “net accessibility” (val1 − Col0)
bigwigCompare \
--bigwig1 val1_mean.TMM.bw \
--bigwig2 Col0_mean.TMM.bw \
--operation subtract \
-o val1_minus_Col0.TMM.diff.bw

#and reverse
bigwigCompare \
--bigwig1 Col0_mean.TMM.bw \
--bigwig2 val1_mean.TMM.bw \
--operation subtract \
-o Col0_minus_val1.TMM.diff.bw

