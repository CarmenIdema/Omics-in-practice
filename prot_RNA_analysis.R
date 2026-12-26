#R SCRIPT FOR MERGING
rna <- read.delim("/scratch/cidema/Chip_RNA_Analysis/DE_K562_8d_vs_0h.tsv")
protein <- read.delim("Matrix_log_filt_DE_03_DMSO_drug.txt")

# Remove Perseus annotation rows
protein <- protein[-c(1, 2), ]

# Select relevant protein columns
protein_clean <- data.frame(
  gene_symbol = protein$Genes,
  protein_log2FC = as.numeric(
    gsub(",", ".", protein$Student.s.T.test.Difference.DMSO_drug)
  ),
  protein_padj = as.numeric(
    gsub(",", ".", protein$Student.s.T.test.q.value.DMSO_drug)
  )
)

# Remove missing gene identifiers
protein_clean <- protein_clean[
  !is.na(protein_clean$gene_symbol) &
  protein_clean$gene_symbol != "", ]

# Read GTF annotation (need to change the gene ensembl ids to gene symbols so the dataframes match)
gtf <- read.delim(
  "/scratch/cidema/genomes/GRCh38/GRCh38.annotation.gtf",
  comment.char = "#",
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)

# Keep only gene entries
genes <- gtf[gtf$V3 == "gene", ]

# Extract Ensembl IDs and gene symbols
genes$gene_id <- sub(
  '.*gene_id "([^"]+)".*', '\\1', genes$V9
)

genes$gene_symbol <- sub(
  '.*gene_name "([^"]+)".*', '\\1', genes$V9
)

# Create annotation table
gene_annotation <- unique(
  genes[, c("gene_id", "gene_symbol")]
)

# Remove Ensembl version numbers
rna$gene_id <- sub("\\..*$", "", rna$gene_id)
gene_annotation$gene_id <- sub(
  "\\..*$", "", gene_annotation$gene_id
)

# Add gene symbols to RNA dataset
rna_annotated <- merge(
  rna,
  gene_annotation,
  by = "gene_id"
)

# Inspect result
head(rna_annotated)

# Merge RNA-seq and protein data by gene symbol
merged <- merge(
  rna_annotated,
  protein_clean,
  by = "gene_symbol"
)


# Reverse the protein difference direction (cause I did it the wrong way around)
merged$protein_log2FC <- -merged$protein_log2FC


# Export merged dataset
write.csv(merged, "merged_results.csv", row.names = FALSE)

# Check the result
cat("Overlapping genes:", nrow(merged), "\n")



# R SCRIPT FOR CORRELATION

cor.test(
  merged$log2FoldChange,
  merged$protein_log2FC,
  method = "spearman",
  use = "complete.obs"
)


# R SCRIPT FOR VISUALISATION

library(ggplot2)

ggplot(merged,
       aes(x = log2FoldChange,
           y = protein_log2FC)) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_bw() +
  labs(
    x = "RNA-seq log2 fold change (8d vs 0h)",
    y = "Protein abundance difference (drug vs DMSO)",
    title = "RNA-seq vs protein expression"
  )


# Calculate percentage concordance

concordant <- sum(
  sign(merged$log2FoldChange) ==
  sign(merged$protein_log2FC),
  na.rm = TRUE
)

total <- sum(
  !is.na(merged$log2FoldChange) &
  !is.na(merged$protein_log2FC)
)

percentage_concordance <- (concordant / total) * 100

cat("Concordant genes:", concordant, "\n")
cat("Total genes:", total, "\n")
cat("Percentage concordance:", percentage_concordance, "%\n")
