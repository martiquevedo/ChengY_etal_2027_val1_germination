setwd("E:/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/annotation")
input_beds=$(ls /mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/annotation/coordinates/*.bed)
input_bw=$(ls /mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/06.bigwigs_merged/*.bw)

computeMatrix scale-regions \
-R "/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/annotation/coordinates/GC_up_noChr.bed" \
-S $input_bw \
-b 1500 -a 1500 \
-bs 5 -p "max" --missingDataAsZero \
--skipZeros -o '/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/annotation/profiles/ATAC_profiles_UP_matrix.gz' 


plotProfile -m '/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/annotation/profiles/ATAC_profiles_UP_matrix.gz' --perGroup -out ATAC_profiles_UP.pdf 
#--numPlotsPerRow