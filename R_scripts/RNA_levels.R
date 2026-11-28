library(stringr)
library(data.table)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpubr)

#install.packages("ggpubr")


#Setting working directory
setwd("E:/bioinfo/CRAG_bioinfo/JQlab/RNAseq_germination")


#### Building Z score table ####
#Load RNAseq expression data
RNAseq_table <- read.table("./RNAseq_val1_ABA_TPMs_AVG.csv", header = T, sep = ",")

##### Control genes ####
# Exclude Gene column
expr_mat <- RNAseq_table[, -1]

# Standard deviation across all conditions
gene_sd <- apply(expr_mat, 1, sd)

threshold <- quantile(gene_sd, 0.2)  # bottom 20%
stable_genes <- RNAseq_table$Gene[gene_sd <= threshold]

length(stable_genes)  # how many genes are selected

stable_subset <- zscore_table[zscore_table$Gene %in% stable_genes, ]
write.table(stable_subset$Gene, "./gene_subsets_profiles/Controls_RNAseq.txt", row.names = FALSE, col.names = F, quote = F)

#### Building Z score table ####
zscore_table <- RNAseq_table

zscore_table[, -1] <- t(
  scale(
    t(RNAseq_table[, -1])
  )
)

zscore_table <- zscore_table[complete.cases(zscore_table), ]


### HEATMAP for EXPAS
library(pheatmap)

# Your EXPAS file uses comma separators
EXPAS <- read.csv("EXPAs_heatmap/expas_to_plot.txt", header = FALSE, sep = ",")

# 1. Filter zscore table for EXPAs
z_exp <- zscore_table[zscore_table$Gene %in% EXPAS$V1, ]

# 2. Reorder rows to match EXPAS order
z_exp <- z_exp[match(EXPAS$V1, z_exp$Gene), ]

# 3. Rename rows with EXPA names
rownames(z_exp) <- EXPAS$V2[match(z_exp$Gene, EXPAS$V1)]

# 4. Remove Gene column
z_exp$Gene <- NULL

# 5. Convert to matrix
mat <- as.matrix(z_exp)

pheatmap(
  mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,      # keep your column order
  legend = TRUE,
  legend_position = "left",  # move legend to the left
  color = colorRampPalette(c("white", "red"))(300)
)

library(ComplexHeatmap)
library(circlize)

Heatmap(
  mat,
  name = "Zscore",
  col = colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
  cluster_columns = FALSE,   # preserve your column order
  cluster_rows = TRUE,
  heatmap_legend_side = "left"
)



##### Plot profiles of subset genes ####
zscore_table <- read.table("./RNAseq_val1_ABA_avg_Zscores.csv", header = T, sep = ",")

#Output directory
out <- "E:/bioinfo/CRAG_bioinfo/JQlab/RNAseq_germination/gene_subsets_profiles/plots"

#Files with gene subsets
in_beds <- "E:/bioinfo/CRAG_bioinfo/JQlab/RNAseq_germination/gene_subsets_profiles/"
beds_original <-  dir(in_beds, pattern = "txt", recursive = F, full.names = TRUE, include.dirs = F) 
beds_original <- beds_original[ !grepl("exclude", beds_original)]

#select subsets to compare
beds_original <- beds_original[c(4,1,5,3,2)]
subset_names <- basename(beds_original)
subset_names <- sub("\\.txt$", "", subset_names)  # optional cleanup


#Extract expression by gene_ID
RNA_subsets <- lapply (beds_original, function(x){
    table <- read.table(x, header = F, sep="\t")
    table <- table$V1 # depends if genes are coming from curated list or peak file --> check!
    subsets <- zscore_table [zscore_table$Gene %in% table, ]
    subsets
    #subsets <- subsets$V2 # in case of a single time-point
})


# conditions_to_plot <- c(
#   "Day1_col0_mock",
#   "Day1_col0_ABA",
#   "Day7_col0_mock",
#   "Day7_col0_ABA"
# )

#Setting proper orders
violin_multiple_df$Condition <- factor(
  violin_multiple_df$Condition,
  levels = c(
    "Day1_col0_mock",
    "Day1_col0_ABA"
  )
)
violin_multiple_df$Subset <- factor(
  violin_multiple_df$Subset,
  levels = subset_names
)


violin_multiple_df <- violin_multiple_df[!is.na(violin_multiple_df$Zscore), ]

ggplot(violin_multiple_df, aes(x = Subset, y = Zscore)) +
  geom_violin(trim = FALSE, fill = "grey85", color = "black") +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  facet_wrap(~ Condition, nrow = 1) +  # respects factor order
  theme_classic() +
  ylab("Z-score") +
  xlab("") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )
