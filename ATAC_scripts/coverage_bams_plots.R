setwd("E:/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/09.coverage_plots")
# BiocManager::install("GenomicTools.fileHandler")
#BiocManager::install("regioneR")

library(genomation)
library(GenomicRanges)
library(GenomicTools.fileHandler)
library(regioneR)

# Load bigwigs
bwdir <- "E:/bioinfo/CRAG_bioinfo/JQlab/ATAC_val1/06.bigwigs/"

bw_control <- c(
  paste0("file:///", normalizePath(paste0(bwdir,"ATAC_YJ_GC_C1_nolowup_extended_50bp.bw"), winslash="/")),
  paste0("file:///", normalizePath(paste0(bwdir,"ATAC_YJ_GC_C2_nolowup_extended_50bp.bw"), winslash="/"))
)

bw_val1 <- c(
  paste0("file:///", normalizePath(paste0(bwdir,"ATAC_YJ_GC_V1_nolowup_extended_50bp.bw"), winslash="/")),
  paste0("file:///", normalizePath(paste0(bwdir,"ATAC_YJ_GC_V2_nolowup_extended_50bp.bw"), winslash="/"))
)


# Load beds

bed_files <- list.files("beds/RNA_all", pattern = "\\.bed$", full.names = TRUE) #move across independent sets
regions <- importBed(bed_files[2])


#convert to Grange object
regions_gr <- GRanges(
  seqnames = regions$chrom,
  ranges   = IRanges(start = regions$chromStart,
                     end   = regions$chromEnd),
  strand   = regions$strand,
  score    = regions$score,
  name     = regions$name
)

#bad <- regions[ regions$chromEnd < regions$chromStart - 1 , ]
# Peak center
centers <- round((start(regions_gr) + end(regions_gr)) / 2)

regions_3kb <- GRanges(
  seqnames = seqnames(regions_gr),
  ranges   = IRanges(start = centers - 1500,
                     end   = centers + 1500),
  strand   = strand(regions_gr)
)

regions_3kb <- resize(regions_gr, width = 3000, fix = "center")

# Compute score matrices (like deeptools computeMatrix)


mat_control <- ScoreMatrixList(
  target = bw_control,
  windows = regions_3kb,
  bin.num = 1000,
  type = "bigWig",
  weight.col = NULL
)

mat_val1 <- ScoreMatrixList(
  target = bw_val1,
  windows = regions_3kb,
  bin.num = 1000,
  type = "bigWig",
  weight.col = NULL
)

mean_control <- apply(mat_control[[1]], 2, mean)
mean_val1 <- apply(mat_val1[[1]], 2, mean)

sd_control <- apply(mat_control[[1]], 2, sd)
sd_val1    <- apply(mat_val1[[1]], 2, sd)

pvals <- sapply(1:ncol(mat_control[[1]]), function(i) {
  t.test(mat_control[[1]][,i], mat_val1[[1]][,i])$p.value
})

padj <- p.adjust(pvals, method = "BH")

df <- data.frame(
  bin = 1:length(mean_control),
  control = mean_control,
  val1 = mean_val1
)

ggplot(df, aes(bin)) +
  geom_line(aes(y = control, color = "control"), size = 1.2) +
  geom_line(aes(y = val1, color = "val1"), size = 1.2) +
  theme_bw() +
  labs(x = "Relative position", y = "Signal")


import(bw_control[1])


