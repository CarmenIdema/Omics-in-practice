
# =====================================================
# TCF12 ChIP-seq and RNA-seq enrichment analysis
# Question: Are TCF12-bound genes enriched in DEGs?
# =====================================================

# 1. Set working directory
setwd("/scratch/cidema/Integration/TCF12_bound_enrichment")

# 2. Read RNA-seq results
rna <- read.delim(
  "/home/cidema/projects/brbseq/downstream/results/DE_K562_8d_vs_0h.tsv",
  check.names = FALSE
)

# Clean gene IDs
rna$gene_id <- gsub('"', '', rna$gene_id)
rna$gene_id <- sub("\\..*$", "", rna$gene_id)

# Define differentially expressed genes
rna$DEG <- !is.na(rna$padj) & rna$padj < 0.05

# 3. Read transcript-to-gene mapping
mapping <- read.delim(
  "/scratch/cidema/Chip_RNA_Analysis/transcript_to_gene.tsv",
  header = FALSE,
  col.names = c("transcript_id", "gene_id")
)

# 4. Read TCF12 gene scores
tcf12 <- read.delim(
  "/scratch/cidema/Chip_RNA_Analysis/TCF12_gene_scores.tsv",
  header = FALSE,
  col.names = c("transcript_id", "TCF12_score")
)

# Clean Ensembl IDs (remove version numbers)
mapping$transcript_id <- sub(
  "\\..*$", "", mapping$transcript_id
)

mapping$gene_id <- sub(
  "\\..*$", "", mapping$gene_id
)

tcf12$transcript_id <- sub(
  "\\..*$", "", tcf12$transcript_id
)

# 5. Convert TCF12-bound transcripts to genes
bound_genes <- unique(
  mapping$gene_id[
    mapping$transcript_id %in% tcf12$transcript_id
  ]
)

cat("TCF12-bound genes:", length(bound_genes), "\n")

# 6. Define RNA-seq analysis universe
# Only genes with an adjusted p-value
rna <- rna[!is.na(rna$padj), ]

# Remove duplicate gene IDs
rna <- rna[!duplicated(rna$gene_id), ]

# 7. Identify TCF12-bound genes in RNA-seq
rna$TCF12_bound <- rna$gene_id %in% bound_genes

cat("RNA-seq genes:", nrow(rna), "\n")
cat("TCF12-bound genes in RNA-seq:",
    sum(rna$TCF12_bound), "\n")

# 8. Create contingency table
tab <- table(
  TCF12_bound = rna$TCF12_bound,
  Differentially_expressed = rna$DEG
)

cat("\nCONTINGENCY TABLE:\n")
print(tab)

# 9. Fisher's exact test
result <- fisher.test(
  tab,
  alternative = "greater"
)

cat("\nFISHER'S EXACT TEST:\n")
print(result)

# 10. Compare DEG proportions
bound <- rna[rna$TCF12_bound, ]
unbound <- rna[!rna$TCF12_bound, ]

cat("\nDEG proportion among TCF12-bound genes:",
    mean(bound$DEG), "\n")

cat("DEG proportion among unbound genes:",
    mean(unbound$DEG), "\n")

cat("\nOdds ratio:", result$estimate, "\n")
cat("P-value:", result$p.value, "\n")

# 11. Save integrated results
write.table(
  rna,
  "TCF12_RNAseq_integration.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\nAnalysis completed.\n")
