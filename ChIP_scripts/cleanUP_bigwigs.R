BW_DIR="/mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/bigwigs"
GENOME_SIZES="/mnt/g/JORDIM_shade/genome.sizes2.noOrganelle"
kentutils="/mnt/e/bioinfo/kentutils/"
for bw in "${BW_DIR}"/*.bw; do
base=$(basename "$bw" .bw)
echo "Processing $base ..."

# 1. BigWig → bedGraph
$kentutils"bigWigToBedGraph" "$bw" "${base}.bedgraph"

# 2. Remove 'Chr' prefix
sed 's/^Chr//' "${base}.bedgraph" \
> "${base}.noChr.bedgraph"

# 3. Remove chloroplast & mitochondria
grep -v -E '^(chloroplast|mitochondria|ChrC|ChrM)\b' \
"${base}.noChr.bedgraph" \
> "${base}.noOrganelle.bedgraph"

# 4. Sort (required!)
LC_COLLATE=C sort -k1,1 -k2,2n \
"${base}.noOrganelle.bedgraph" \
> "${base}.noOrganelle.sorted.bedgraph"

# 5. bedGraph → BigWig
$kentutils"bedGraphToBigWig" \
"${base}.noOrganelle.sorted.bedgraph" \
"$GENOME_SIZES" \
"${base}.noChr.noOrganelle.bw"

# Optional cleanup
rm "${base}.bedgraph" \
"${base}.noChr.bedgraph" \
"${base}.noOrganelle.bedgraph" \
"${base}.noOrganelle.sorted.bedgraph"

echo "Finished $base"
echo
done