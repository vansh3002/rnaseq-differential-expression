#!/usr/bin/env Rscript
# DESeq2 differential expression analysis.
#
# DESeq2 requires RAW, unnormalized integer counts (not TPM/FPKM) — its
# negative-binomial model fits dispersion from the raw count distribution
# itself; pre-normalized values would break that fit. featureCounts' output
# is exactly raw integer counts, so it is used as-is here.

suppressMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
counts_path     <- ifelse(length(args) >= 1, args[1], "results/counts.txt")
samplesheet_path <- ifelse(length(args) >= 2, args[2], "config/samplesheet.csv")
out_dir         <- ifelse(length(args) >= 3, args[3], "results/deseq2")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# featureCounts output: first 6 columns are Geneid/Chr/Start/End/Strand/Length,
# sample columns follow, named by the BAM path — strip that down to sample IDs.
raw <- read.delim(counts_path, comment.char = "#", check.names = FALSE)
gene_ids <- raw$Geneid
count_matrix <- as.matrix(raw[, 7:ncol(raw)])
rownames(count_matrix) <- gene_ids
colnames(count_matrix) <- gsub(".*/|\\.sorted\\.bam$", "", colnames(count_matrix))

samplesheet <- read.csv(samplesheet_path)
samplesheet <- samplesheet[match(colnames(count_matrix), samplesheet$sample_id), ]
stopifnot(all(colnames(count_matrix) == samplesheet$sample_id))

col_data <- data.frame(
  condition = factor(samplesheet$condition, levels = c("control", "treatment")),
  row.names = samplesheet$sample_id
)

# Pre-filter genes with near-zero counts across all samples — not a
# statistical correction, just removes genes DESeq2 would discard anyway and
# speeds up dispersion estimation.
keep <- rowSums(count_matrix) >= 10
count_matrix <- count_matrix[keep, ]
cat(sprintf("Genes after low-count pre-filter: %d (of %d)\n", nrow(count_matrix), length(keep)))

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = col_data, design = ~condition)

# median-of-ratios size-factor normalization (DESeq2's default estimateSizeFactors
# method) corrects for library-size and composition differences between samples
# before any statistical testing happens.
dds <- DESeq(dds)

# PCA FIRST — check for a batch/outlier structure before reading anything
# into the differential-expression gene list. A PC1 that separates by
# sequencing lane instead of by condition means the comparison below is not
# trustworthy yet.
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  theme_minimal()
ggsave(file.path(out_dir, "pca.png"), p_pca, width = 6, height = 5)

res <- results(dds, contrast = c("condition", "treatment", "control"), alpha = 0.05)

# apeglm log-fold-change shrinkage: raw LFC estimates for low-count genes are
# noisy and inflate the ranking/volcano plot with spurious large-effect
# low-confidence genes. apeglm shrinks LFC toward zero proportionally to its
# estimation uncertainty, without touching the p-values themselves.
res_shrunk <- lfcShrink(dds, coef = "condition_treatment_vs_control", type = "apeglm", res = res)

res_df <- as.data.frame(res_shrunk)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]
write.csv(res_df, file.path(out_dir, "differential_expression_results.csv"), row.names = FALSE)

sig <- subset(res_df, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)
write.csv(sig, file.path(out_dir, "significant_genes_padj0.05_lfc1.csv"), row.names = FALSE)

cat(sprintf(
  "Total genes tested: %d | padj not NA: %d | significant (padj<0.05 & |LFC|>1): %d\n",
  nrow(res_df), sum(!is.na(res_df$padj)), nrow(sig)
))

# MA plot
png(file.path(out_dir, "ma_plot.png"), width = 800, height = 600)
plotMA(res_shrunk, ylim = c(-5, 5), main = "MA plot (apeglm-shrunk LFC)")
dev.off()

# Volcano plot
res_df$neg_log10_padj <- -log10(res_df$padj)
res_df$significant <- !is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1
p_volcano <- ggplot(res_df, aes(log2FoldChange, neg_log10_padj, color = significant)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("grey70", "firebrick")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_minimal() +
  labs(title = "Volcano plot: treatment vs control", x = "log2 fold change", y = "-log10(padj)")
ggsave(file.path(out_dir, "volcano_plot.png"), p_volcano, width = 7, height = 6)

cat("DESeq2 analysis complete. Outputs in:", out_dir, "\n")
