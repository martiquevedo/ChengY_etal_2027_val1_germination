GENOME="/mnt/e/bioinfo/side_quests/common_data/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa"
size=given

for bed in /mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/peak_overlapVALS/annotation/homer_peaks/*.bed; do
base=$(basename "$bed" .bed)
outdir="${base}_motifs_${size}"

echo "Annotating $bed ..."
mkdir -p "$outdir"

findMotifsGenome.pl "$bed" "$GENOME" "$outdir" -size "$size" -p 7 -len 6 -S 10
done


GENOME="/mnt/e/bioinfo/side_quests/common_data/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa"
size=given

for bed in /mnt/e/bioinfo/CRAG_bioinfo/JQlab/RNAseq_germination/Gene_IDs_all/homer_overlaps/*.bed; do
base=$(basename "$bed" .bed)
outdir="${base}_motifs_${size}"

echo "Annotating $bed ..."
mkdir -p "$outdir"

findMotifsGenome.pl "$bed" "$GENOME" "$outdir" -size "$size" -p 7 -len 6 -S 10
done