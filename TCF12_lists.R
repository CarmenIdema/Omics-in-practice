# Load files
tcf12 <- read.delim("/scratch/cidema/Chip_RNA_Analysis/TCF12_gene_scores_ENSG.tsv", header = FALSE)

de <- read.delim(
  "/home/cidema/projects/brbseq/downstream/results/DE_K562_8d_vs_0h.tsv"
)

# Name columns
colnames(tcf12) <- c("gene_id", "TCF12_score")

# Remove Ensembl version suffixes
tcf12$gene_id <- sub("\\..*", "", tcf12$gene_id)

de$gene_id <- gsub('"', '', de$gene_id)
de$gene_id <- sub("\\..*", "", de$gene_id)

# 1. All TCF12-bound genes
bound_genes <- unique(na.omit(tcf12$gene_id))

# 2. TCF12-bound differentially expressed genes (padj < 0.05)
de_genes <- unique(
  de$gene_id[!is.na(de$padj) & de$padj < 0.05]
)

bound_de <- intersect(bound_genes, de_genes)

# 3. Background: all genes tested in RNA-seq
background <- unique(na.omit(de$gene_id))

# Check numbers
length(bound_genes)
length(bound_de)
length(background)

# Export lists for PANTHER
writeLines(bound_genes, "TCF12_bound_genes.txt")
writeLines(bound_de, "TCF12_bound_DE_genes.txt")
writeLines(background, "TCF12_background_genes.txt")
