

# FIRST APPROACH TO HAVE SORTED VAL1 peaks matrices
# for i in $(find /mnt/g/Julia_lab/heatmaps/bigwigs/ -name '*.bw');do
# fnam=$(basename ${i/.bw/})
# computeMatrix reference-point \
# --referencePoint center \
# -R '/mnt/g/Julia_lab/macs3/VAL1_1D_peaks_Chr.bed' \
# -S $i \
# -b 3000 -a 3000 \
# -bs 10 -p "max" --missingDataAsZero \
# --skipZeros -o '/mnt/g/Julia_lab/heatmaps/'$bedname'/'$fnam'_'$bedname'_peaks_multi.gz' \
# done
# 
# for matrix in $(find /mnt/g/Julia_lab/heatmaps/ -maxdepth 1 -name 'ChIP_VAL1_1D_rep1_peaks_multi.gz');do
#   outname=$(basename ${matrix/_peaks_multi.gz/})
#   plotHeatmap -m $matrix \
#   -out '/mnt/g/Julia_lab/heatmaps/'$outname'.pdf' \
#   --whatToShow 'heatmap and colorbar' \
#   --outFileSortedRegions '/mnt/g/Julia_lab/heatmaps/VAL1_IP0_sorted.bed'
# done

##NOW for the real thing
for i in $(find /mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/bigwigs/ -maxdepth 1 -name '*.bw');do
fnam=$(basename ${i/.bw/})
computeMatrix reference-point \
--referencePoint center \
-R '/mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/VAL1_IP0_sorted.bed' \
-S $i \
-b 3000 -a 3000 \
-bs 10 -p "max" --missingDataAsZero \
--skipZeros -o '/mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/redo_colors/'$fnam'_sorted_peaks.gz' 
done


for matrix in $(find /mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/redo_colors -maxdepth 1 -name '*h2aub*');do
outname=$(basename ${matrix/_sorted_peaks.gz/})
plotHeatmap -m $matrix \
--colorMap magma \
-out '/mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/redo_colors/'$outname'_magma.pdf' \
--whatToShow 'heatmap and colorbar' \
--zMin 0 --zMax 5
done



##### FOR METAGENE PLOTS
for i in $(find /mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/bigwigs/ -maxdepth 1 -name '*.bw');do
fnam=$(basename ${i/.bw/})
computeMatrix scale-regions \
-S $i \
-R "/mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/beds/ChIP_VAL1_allpeaks_gene_coordinates.bed" \
--beforeRegionStartLength 3000 \
--regionBodyLength 5000 \
--afterRegionStartLength 3000 \
-bs 10 -p "max" --missingDataAsZero \
--skipZeros \
-o $fnam"_metagenes_ATAC_DIFF_VAL1bound.gz"
done

for matrix in $(find /mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/profile_metaplots -maxdepth 1 -name '*.gz');do
outname=$(basename ${matrix/.gz/})
plotProfile -m $matrix \
-out $outname".pdf"
done

for matrix in $(find /mnt/e/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/heatmaps/profile_metaplots -maxdepth 1 -name '*01_VAL1vsInput*');do
outname=$(basename ${matrix/.gz/})
plotProfile -m $matrix \
--plotType se --yMin -3 --yMax 2.5 \
-out $outname"_scaled.pdf"
done



