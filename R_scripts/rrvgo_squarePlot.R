#install.packages("BiocManager")
#BiocManager::install("rrvgo")
#BiocManager::install("org.At.tair.db")
library(rrvgo)
library(org.At.tair.db)
library(tidyverse)
library(dplyr)

# -----------------------------
# 1. Read GO table
# -----------------------------
setwd("E:/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/ChIP_targets/GOs")
outdir <- "E:/bioinfo/CRAG_bioinfo/JQlab/CHIP_VAL1/ChIP_targets/GOs/RRVGO_output"

outfile <- file.path(outdir, "CHIP_RNA_up_val1_ABA.pdf")

go_table <- read.table(
  "CHIP_RNA_down_val1_mock.txt",      # <-- your input file
  header = T,
  sep = "\t",
  stringsAsFactors = FALSE
)

# Ensure correct column names
colnames(go_table) <- c("GO", "enrichment", "pvalue")

# -----------------------------
# 2. Create rrvgo inputs
# -----------------------------
go_terms <- go_table$GO

scores <- go_table$pvalue
names(scores) <- go_table$GO   # IMPORTANT: named numeric vector

# -----------------------------
# 3. Calculate similarity matrix
# -----------------------------
simMatrix <- calculateSimMatrix(
  go_terms,
  orgdb = org.At.tair.db,   # object, not string
  ont = "BP",
  method = "Rel"
)

# -----------------------------
# 4. Reduce redundancy
# -----------------------------
reducedTerms <- reduceSimMatrix(simMatrix, scores, threshold = 0.2, orgdb="org.At.tair.db")
head(reducedTerms)

# Keep only the first occurrence of each GO term
reducedTerms_unique <- reducedTerms %>%
  distinct(term, .keep_all = TRUE)
reducedTerms_unique
# # Keep only GO terms with size > threshold
# reducedTerms_filtered <- reducedTerms_unique %>%
#   filter(-log10(score) >= 1.6)  # adjust threshold as needed
# 
# # Then plot
# treemapPlot(
#   reducedTerms_filtered,
#   aspRatio = 1,
#   printLabel = TRUE,
#   cexLabel = 0.7,
#   lowerBound = 0      # now all labels will be printed for remaining terms
# )


# -----------------------------
# 5. Treemap plot (tuned)
# -----------------------------
treemapPlot(
  reducedTerms_unique,
  aspRatio = 1,
  printLabel = TRUE,   
  cexLabel = 0.7,      # smaller font
  lowerBound = 0, # no threshold all  rectangles
)





# In case there are small unidentified rectangles
# Calculate -log10(pvalue) to match size in treemap
reducedTerms_unique$size <- -log10(reducedTerms_unique$score)

# Sort by size (smallest first)
reducedTerms_unique %>%
  arrange(size) %>%
  select(go, term, parentTerm, score, size)


# Calculate size and filter small rectangles
tiny_terms <- reducedTerms_unique %>%
  mutate(size = -log10(score)) %>%
  select(go, term, parentTerm, score, size) %>%
  arrange(size)            # sort from smallest to largest

# View the tiny GO terms
tiny_terms


# -----------------------------
##### 6. BuBBLES plot (tuned) ####
library(packcircles)
library(ggplot2)
library(dplyr)
library(ggforce)
library(viridis)
library(ggrepel)

# --------------------------
# --------------------------
# Prepare node data
df <- reducedTerms %>%
  mutate(
    value = -log10(score),      # bubble size = significance only
    cluster = parent,
    label_term = paste0(term, "\n", go),  # GO term + ID
    label_parent = parentTerm
  )

# --------------------------
# Compute layout per cluster (no uniqueness scaling)
clusters <- unique(df$cluster)
n <- length(clusters)
grid_cols <- ceiling(sqrt(n))

packed <- do.call(rbind, lapply(seq_along(clusters), function(i){
  cl <- clusters[i]
  sub <- df %>% filter(cluster == cl)
  
  # Circle layout based purely on significance
  layout <- circleProgressiveLayout(sub$value, sizetype = "area")
  sub <- cbind(sub, layout)
  sub$radius <- layout$radius
  
  # Grid offsets to avoid cluster overlap
  row_idx <- ((i-1) %/% grid_cols)
  col_idx <- ((i-1) %% grid_cols)
  offset_x <- col_idx * (max(layout$x + layout$radius)*2.5 + 4)
  offset_y <- row_idx * (max(layout$y + layout$radius)*2.5 + 2)
  sub$x <- sub$x + offset_x
  sub$y <- sub$y + offset_y
  
  return(sub)
}))

# --------------------------
# Compute convex hulls
hulls <- packed %>%
  group_by(cluster) %>%
  summarise(hull = list(chull(x, y)), .groups = "drop") %>%
  rowwise() %>%
  mutate(hull_df = list(packed[cluster == cluster, ][hull[[1]], c("x", "y")]))

hull_plot <- do.call(rbind, lapply(seq_len(nrow(hulls)), function(i){
  df_h <- hulls$hull_df[[i]]
  df_h$cluster <- hulls$cluster[i]
  df_h
}))

# --------------------------
# Cluster labels (largest bubble)
cluster_labels <- packed %>%
  group_by(cluster) %>%
  slice_max(value, n = 1)

# --------------------------
# Plot
p <- ggplot() +
  # Cluster hulls
  geom_polygon(data = hull_plot,
               aes(x = x, y = y, group = cluster),
               fill = "lightgrey", alpha = 0.15, color = NA) +
  # Bubbles (size = significance)
  geom_circle(data = packed,
              aes(x0 = x, y0 = y, r = radius, fill = cluster),
              color = "white", alpha = 0.7) +
  # Bubble labels
  geom_text_repel(data = packed,
                  aes(x = x, y = y, label = label_term),
                  size = 3.5,
                  max.overlaps = Inf) +
  # Cluster labels
  geom_text(data = cluster_labels,
            aes(x = x, y = y, label = label_parent),
            fontface = "bold",
            size = 5,
            color = "black") +
  # Color for clusters only, no legend
  scale_fill_viridis_d(option = "plasma", direction = -1, guide = "none") +
  coord_equal() +
  theme_void() +
  theme(legend.position = "none")

# Show plot
p
# --------------------------
# 6️⃣ Save PDF
ggsave(filename = outfile,
       plot = p,
       width = 12,
       height = 10,
       units = "in",
       device = "pdf")
