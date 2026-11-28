# if (!requireNamespace("BiocManager")) install.packages("BiocManager")
# 
# BiocManager::install(c(
#   "ATACseqQC",
#   "Rsamtools",
#   "GenomicAlignments",
#   "ChIPseeker",
#   "TxDb.Athaliana.BioMart.plantsmart51",   # TAIR10 gene models
#   "BSgenome.Athaliana.TAIR.04232008",        # TAIR10 genome
#   "chromVAR",
#   "motifmatchr",
#   "SummarizedExperiment"
# ))


library(ATACseqQC)
library(Rsamtools)
library(GenomicAlignments)
library(GenomicRanges)
library(ChIPseeker)
library(TxDb.Athaliana.BioMart.plantsmart51)
library(BSgenome.Athaliana.TAIR.04232008)
library(GenomeInfoDb)

genome <- BSgenome.Athaliana.TAIR.04232008
txdb <- TxDb.Athaliana.BioMart.plantsmart51
tss <- promoters(genes(txdb), upstream = 1000, downstream = 1000)

bam_dir <- "E:/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/extra_seq/04.bams_filtered"
out_dir <- "E:/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/extra_seq/05.QC"

bam_files <- list.files(bam_dir, pattern = "bam$", full.names = TRUE)
bam_files

#GEnerate fragement size distribution
for (bam in bam_files) {
  sample_name <- basename(bam)
    # PNG output
  png(file.path(out_dir, paste0("fragSize_",sample_name,".png")), width=1200, height=800)
  
  # Provide bamFiles.labels
  fragSizeDist(bamFiles = bam, bamFiles.labels = sample_name)
  
  dev.off()
}
# 1. Read the file
tss_df <- read.table("TSSseq_arabidopsis.bed", header=FALSE, stringsAsFactors=FALSE)
colnames(tss_df) <- c("chrom", "start", "end", "score", "gene", "strand")

# 2. Convert to GRanges
tss <- GRanges(seqnames = tss_df$chrom,
               ranges = IRanges(start = tss_df$start, end = tss_df$end),
               strand = tss_df$strand,
               score = tss_df$score,
               gene = tss_df$gene)

# 3. Keep only standard chromosomes
std_chroms <- c("1","2","3","4","5")
tss <- keepSeqlevels(tss, value = std_chroms, pruning.mode="coarse")

# 4. Assign chromosome lengths from BSgenome
library(BSgenome.Athaliana.TAIR.04232008)
bs_seqinfo <- seqinfo(BSgenome.Athaliana.TAIR.04232008)[paste0("Chr", std_chroms)]
names(bs_seqinfo) <- std_chroms
seqinfo(tss) <- bs_seqinfo

# 5. Optional: trim to chromosome boundaries
tss <- trim(tss)

###### TSS enrichment #####
for (bam in bam_files) {
  sample_name <- basename(bam)
  tss_png <- file.path(out_dir, paste0("TSS_", sample_name, ".png"))
  
  aln <- readGAlignments(bam)
  tsse <- TSSEscore(aln, tss)
  
  png(tss_png, width = 1200, height = 800)
  plot(tsse$values, type = "l",
       main = paste0("TSS Enrichment - ", sample_name),
       xlab = "Distance from TSS", ylab = "Enrichment")
  dev.off()
  
  message("TSS enrichment plot saved for: ", sample_name)
}


##### TSS vs gene-body enrichment #####
# Gene bodies
genes_gr <- genes(txdb)

# Keep only standard chromosomes
genes_gr <- keepSeqlevels(genes_gr, value = std_chroms, pruning.mode="coarse")

# Assign seqinfo
seqinfo(genes_gr) <- bs_seqinfo
genes_gr <- trim(genes_gr)

min_width <- 100  # minimum gene length (>= number of bins)
genes_gr_long <- genes_gr[width(genes_gr) >= min_width]

gene_body_bins <- tile(genes_gr_long, n = 100)
gene_body_bins <- unlist(gene_body_bins)


# 1. Bin gene bodies (after filtering short genes)
gene_body_bins <- tile(genes_gr_long, n = 100)
gene_body_bins <- unlist(gene_body_bins)

# 2. Loop over BAM files
for (bam in bam_files) {
  sample_name <- basename(bam)
  message("Processing: ", sample_name)
  
  # Read alignments
  aln <- readGAlignments(bam)
  
  # TSS coverage
  tss_cov <- summarizeOverlaps(features = tss, reads = aln, mode="Union")@assays@data$counts
  tss_mean <- rowMeans(tss_cov)
  
  # Gene body coverage
  gene_cov <- summarizeOverlaps(features = gene_body_bins, reads = aln, mode="Union")@assays@data$counts
  gene_mean <- rowMeans(gene_cov)
  
  # Combine for plotting
  profile <- c(tss_mean, gene_mean)
  positions <- 1:length(profile)
  
  # Plot
  png(file.path(out_dir, paste0("TSS_geneBody_", sample_name, ".png")),
      width = 1200, height = 800)
  
  plot(positions, profile, type='l', col='blue',
       main = paste0("TSS vs Gene Body Signal - ", sample_name),
       xlab = "Position (TSS -> Gene body)",
       ylab = "Average Coverage")
  abline(v = length(tss_mean), col="red", lty=2)  # TSS -> gene body transition
  
  dev.off()
}

####TOTAL READS AND MAPPED READS: ####

#!/bin/bash

# Input folder with filtered BAMs
in=/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_Fvesca/03.bowtie
out=/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_Fvesca/bowtie_read_counts.tsv

mkdir -p "$(dirname "$out")"

# Header
echo -e "Sample\tTotal_Reads" > "$out"

# Loop over BAMs
shopt -s nullglob
for bam in "$in"/*.bam; do
    sample=$(basename "$bam" .bam)

    # Count total reads
    total_reads=$(samtools view -c "$bam")

    # Append to file
    echo -e "${sample}\t${total_reads}" >> "$out"
done

echo "Total read counts written to $out"


#### SPECIFIC READS ####

#!/bin/bash

# Input folder with BAMs
in=/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_Fvesca/04.bams_filtered
out=/mnt/e/bioinfo/CRAG_bioinfo/JQlab/ATAC_Fvesca/read_counts_summary.tsv

# Create output folder if it doesn't exist
mkdir -p "$(dirname "$out")"

# Header for output file
echo -e "Sample\tNuclear_Fvb1-7_Mapped\tOther_Contigs_Mapped" > "$out"

# Ensure nullglob to avoid errors if no BAMs
shopt -s nullglob

# Loop through BAMs
for bam in "$in"/*.bam; do
sample=$(basename "$bam" .bam)

# Sum mapped reads
nuclear=$(samtools idxstats "$bam" | awk '$1 ~ /^Fvb[1-7]$/ {sum += $3} END {print sum+0}')
contigs=$(samtools idxstats "$bam" | awk '$1 ~ /^contig_/ {sum += $3} END {print sum+0}')

# Append to file
echo -e "${sample}\t${nuclear}\t${contigs}" >> "$out"
done

echo "Summary written to $out"

