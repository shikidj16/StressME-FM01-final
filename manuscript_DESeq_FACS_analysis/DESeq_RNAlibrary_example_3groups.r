library(DESeq2)
library(ggplot2)

# -----------------------------
# 1. File path
# -----------------------------
counts_file <- "all_counts_tri.txt"

# -----------------------------
# 2. Read featureCounts output
# -----------------------------
counts_raw <- read.delim(
  counts_file,
  comment.char = "#",
  check.names = FALSE
)

count_data <- counts_raw[, 7:ncol(counts_raw)]
rownames(count_data) <- counts_raw$Geneid

colnames(count_data) <- c(
  "IGec1a", "IGec2a", "IGec3a",
  "IGec1b", "IGec2b", "IGec3b",
  "IGec1c", "IGec2c", "IGec3c"
)

count_data <- round(as.matrix(count_data))

# -----------------------------
# 3. Sample metadata
# Change condition names if needed
# -----------------------------
sample_info <- data.frame(
  sample = colnames(count_data),
  condition = c(
    "Group1", "Group2", "Group3",
    "Group1", "Group2", "Group3",
    "Group1", "Group2", "Group3"
  )
)

rownames(sample_info) <- sample_info$sample

# -----------------------------
# 4. Build DESeq2 object
# -----------------------------
dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = sample_info,
  design = ~ condition
)

# Remove low-count genes
dds <- dds[rowSums(counts(dds)) >= 10, ]

# Run DESeq2
dds <- DESeq(dds)

# -----------------------------
# 5. Export normalized counts
# -----------------------------
norm_counts <- counts(dds, normalized = TRUE)
write.csv(norm_counts, "DESeq2_normalized_counts_tri_samples.csv")

# -----------------------------
# 6. Differential expression results
# -----------------------------
res_Group2_vs_Group1 <- results(dds, contrast = c("condition", "Group2", "Group1", alpha = 0.05))
res_Group3_vs_Group1 <- results(dds, contrast = c("condition", "Group3", "Group1", alpha = 0.05))
res_Group3_vs_Group2 <- results(dds, contrast = c("condition", "Group3", "Group2", alpha = 0.05))

write.csv(as.data.frame(res_Group2_vs_Group1), "DESeq2_Group2_vs_Group1.csv")
write.csv(as.data.frame(res_Group3_vs_Group1), "DESeq2_Group3_vs_Group1.csv")
write.csv(as.data.frame(res_Group3_vs_Group2), "DESeq2_Group3_vs_Group2.csv")

# -----------------------------
# 7. VST counts for plots
# -----------------------------
vsd <- vst(dds, blind = FALSE)
vst_counts <- assay(vsd)
write.csv(vst_counts, "DESeq2_vst_counts_for_heatmap.csv")

# -----------------------------
# 9. Summary
# -----------------------------
print("Analysis complete.")
print("Files created:")
print("DESeq2_normalized_counts_tri_samples.csv")
print("DESeq2_B_vs_A.csv")
print("DESeq2_C_vs_A.csv")
print("DESeq2_C_vs_B.csv")
print("DESeq2_vst_counts_for_heatmap.csv")