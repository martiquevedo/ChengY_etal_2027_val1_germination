GENOME=/mnt/e/bioinfo/side_quests/common_data/TAIR10/TAIR10.fa.fasta
GTF=/mnt/e/bioinfo/side_quests/common_data/Araport11_GFF3_genes_transposons_introns.201606_noChr.gtf

for bed in /mnt/e/bioinfo/CRAG_bioinfo/ATAC/251226_gun1Linco/12.TMM_bigwigs/06.Intersect_mock_linco/homer/*.bed; do
base=$(basename "$bed" .bed)
echo "Annotating $bed ..."
annotatePeaks.pl "$bed" "$GENOME" -gtf "$GTF" > "${base}_annotated.txt"
done