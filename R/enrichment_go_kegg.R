#!/usr/bin/env Rscript
# GO and KEGG over-representation analysis (ORA) on the significant gene list
# from deseq2_analysis.R.
#
# ORA (clusterProfiler::enrichGO/enrichKEGG), not GSEA, is used here because
# the input is a thresholded significant-gene list (padj<0.05 & |LFC|>1), not
# a full ranked gene list — ORA is the method that matches that input shape.
# GSEA would be the right choice if ranking the *entire* gene list by
# statistic/LFC without a hard cutoff.

suppressMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

args <- commandArgs(trailingOnly = TRUE)
sig_genes_path <- ifelse(length(args) >= 1, args[1], "results/deseq2/significant_genes_padj0.05_lfc1.csv")
background_path <- ifelse(length(args) >= 2, args[2], "results/deseq2/differential_expression_results.csv")
out_dir <- ifelse(length(args) >= 3, args[3], "results/enrichment")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sig <- read.csv(sig_genes_path)
background <- read.csv(background_path)

if (nrow(sig) == 0) {
  cat("No significant genes — nothing to enrich. Writing empty placeholder outputs.\n")
  write.csv(data.frame(), file.path(out_dir, "go_enrichment.csv"), row.names = FALSE)
  write.csv(data.frame(), file.path(out_dir, "kegg_enrichment.csv"), row.names = FALSE)
  quit(save = "no", status = 0)
}

# Use the whole tested gene set (not the whole genome) as background — the
# correct universe for ORA is "every gene that could plausibly have been
# called significant", i.e. every gene DESeq2 actually tested.
go_result <- enrichGO(
  gene = sig$gene_id,
  universe = background$gene_id,
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)
write.csv(as.data.frame(go_result), file.path(out_dir, "go_enrichment.csv"), row.names = FALSE)

kegg_result <- tryCatch(
  {
    entrez_ids <- bitr(sig$gene_id, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    enrichKEGG(gene = entrez_ids$ENTREZID, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 0.05)
  },
  error = function(e) {
    cat("KEGG enrichment skipped:", conditionMessage(e), "\n")
    NULL
  }
)
if (!is.null(kegg_result)) {
  write.csv(as.data.frame(kegg_result), file.path(out_dir, "kegg_enrichment.csv"), row.names = FALSE)
}

cat("GO/KEGG enrichment complete. Outputs in:", out_dir, "\n")
