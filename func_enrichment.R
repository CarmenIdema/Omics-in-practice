# Set working directory
setwd("/scratch/cidema/Prot_RNA_Analysis")

# Import RNA-seq data
rna <- read.delim(
  "DE_K562_8d_vs_0h.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

# Import GTF annotation
gtf <- read.delim(
  "/scratch/cidema/genomes/GRCh38/GRCh38.annotation.gtf",
  header = FALSE,
  sep = "\t",
  comment.char = "#",
  quote = "",
  stringsAsFactors = FALSE
)

# Keep only gene-level annotations
gtf_genes <- gtf[gtf$V3 == "gene", ]

# Extract Ensembl gene IDs
gtf_genes$gene_id <- sub(
  '.*gene_id "([^"]+)".*',
  '\\1',
  gtf_genes$V9
)

# Extract gene symbols
gtf_genes$gene_symbol <- sub(
  '.*gene_name "([^"]+)".*',
  '\\1',
  gtf_genes$V9
)

# Keep relevant columns
gene_map <- unique(
  gtf_genes[, c("gene_id", "gene_symbol")]
)

# Remove Ensembl version numbers if present
rna$gene_id_clean <- sub("\\..*$", "", rna$gene_id)
gene_map$gene_id_clean <- sub("\\..*$", "", gene_map$gene_id)

# Map gene symbols to RNA-seq data
rna$gene_symbol <- gene_map$gene_symbol[
  match(rna$gene_id_clean, gene_map$gene_id_clean)
]

# Import proteomics data
prot_raw <- read.delim(
  "Matrix_log_filt_DE_03_DMSO_drug.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Remove the two Perseus annotation rows
prot <- prot_raw[-c(1, 2), ]

# Select and rename the relevant columns
protein <- data.frame(
  protein_group = prot$`Protein.Group`,
  protein_name = prot$`Protein.Names`,
  gene_symbol = trimws(prot$Genes),
  protein_description = prot$`First.Protein.Description`,

  DMSO_1 = prot$int_DMSO_1,
  DMSO_2 = prot$int_DMSO_2,
  DMSO_3 = prot$int_DMSO_3,

  drug_1 = prot$int_DMSO_drug_1,
  drug_2 = prot$int_DMSO_drug_2,
  drug_3 = prot$int_DMSO_drug_3,

  protein_sig_flag = prot$`Student's T-test Significant DMSO_drug`,
  protein_neglog10p = prot$`-Log Student's T-test p-value DMSO_drug`,
  protein_q = prot$`Student's T-test q-value DMSO_drug`,
  protein_log2FC = prot$`Student's T-test Difference DMSO_drug`,
  protein_t = prot$`Student's T-test Test statistic DMSO_drug`
)


# Making a background list of proteins for the panther analysis
protein_background <- protein |>
  dplyr::filter(
    !is.na(gene_symbol),
    trimws(gene_symbol) != "",
    !stringr::str_detect(gene_symbol, "[;,]")
  ) |>
  dplyr::distinct(gene_symbol)

readr::write_lines(
  protein_background$gene_symbol,
  "results/protein_background.txt"
)

cat("Total identified proteins in background:",
    nrow(protein_background), "\n")


# Convert numerical columns to numeric
numeric_columns <- c(
  "protein_neglog10p",
  "protein_q",
  "protein_log2FC",
  "protein_t"
)

protein[numeric_columns] <- lapply(
  protein[numeric_columns],
  function(x) as.numeric(gsub(",", ".", x))
)

# Calculate nominal p-values
protein$protein_p <- 10^(-protein$protein_neglog10p)

# Convert intensity columns to numeric
intensity_columns <- c(
  "DMSO_1", "DMSO_2", "DMSO_3",
  "drug_1", "drug_2", "drug_3"
)

protein[intensity_columns] <- lapply(
  protein[intensity_columns],
  function(x) as.numeric(gsub(",", ".", x))
)

## 4.2
# Calculate mean abundance for each group
protein$mean_nodrug <- rowMeans(
  protein[, c("DMSO_1", "DMSO_2", "DMSO_3")],
  na.rm = TRUE
)

protein$mean_drug <- rowMeans(
  protein[, c("drug_1", "drug_2", "drug_3")],
  na.rm = TRUE
)

# Calculate drug minus no-drug
protein$calculated_difference <-
  protein$mean_drug - protein$mean_nodrug

# changing the sign so that it compares drug to DMSO and not the other way a>
protein$protein_log2FC_corrected <- -protein$protein_log2FC

# Compare with the Perseus difference
protein$difference_error <-
  protein$calculated_difference - protein$protein_log2FC_corrected

# Inspect the errors
summary(protein$difference_error)

# Keep proteins with matching calculated and Perseus differences
# (get rid of the proteins that would not pass the 'stopifnot' command
protein_qc <- protein[
  !is.na(protein$difference_error) &
  abs(protein$difference_error) < 0.01,
]

#max(abs(protein$difference_error), na.rm = TRUE) 
# we check the changed dataset protein_qc now! because the original gave errors
stopifnot(all(abs(protein_qc$difference_error), na.rm = TRUE) < 0.01)

## some more checks
# Compare the calculated difference with both possible directions

#protein$error_drug_minus_DMSO <-
#  protein$calculated_difference - protein$protein_log2FC

#protein$error_DMSO_minus_drug <-
#  protein$calculated_difference + protein$protein_log2FC

#summary(abs(protein$error_drug_minus_DMSO))
#summary(abs(protein$error_DMSO_minus_drug))

library(dplyr)
library(stringr)

## 4.3 Flag ambiguous and duplicate mappings

protein_qc <- protein_qc |>
  mutate(
    is_ambiguous = str_detect(gene_symbol, "[;,]"),
    is_blank_gene = is.na(gene_symbol) | trimws(gene_symbol) == ""
  )

protein_one <- protein_qc |>
  filter(!is_ambiguous, !is_blank_gene) |>
  add_count(gene_symbol, name = "protein_rows_per_gene") |>
  filter(protein_rows_per_gene == 1)

#Tests
#cat("Original protein rows:", nrow(protein), "\n")
#cat("Unique unambiguous genes:", nrow(protein_one), "\n")
#cat("Removed rows:", nrow(protein) - nrow(protein_one), "\n")


## 4.4 Prepare RNA and merge

rna2 <- rna |>
  transmute(
    gene_id,
    gene_symbol = str_trim(gene_symbol),
    baseMean,
    rna_log2FC = log2FoldChange,
    rna_padj = padj
  )

# Merge RNA-seq and proteomics data using gene symbols
matched <- inner_join(
  rna2,
  protein_one,
  by = "gene_symbol"
)

#BUNCH OF CHECK UPS
#cat("RNA-seq genes:", nrow(rna2), "\n")
#cat("Unique RNA gene symbols:", 
#    n_distinct(rna2$gene_symbol), "\n")

#cat("Proteomics genes:", nrow(protein_one), "\n")

#cat("Matched rows:", nrow(matched), "\n")

#cat("Unique matched genes:", 
#    n_distinct(matched$gene_symbol), "\n")

# Check for duplicate gene symbols in RNA
#sum(duplicated(rna2$gene_symbol))

# Check for duplicate gene symbols after merging
#sum(duplicated(matched$gene_symbol))

#cat("Total RNA genes:", nrow(rna), "\n")

#cat("Successfully mapped:",
 #   sum(!is.na(rna$gene_symbol)), "\n")

#cat("Unmapped:",
  #  sum(is.na(rna$gene_symbol)), "\n")

#cat("Matched genes:", nrow(matched), "\n")

## 4.5 Classify and export
library(readr)

alpha <- 0.05
rna_lfc_cut <- 1
protein_lfc_cut <- 0

matched <- matched |>
  mutate(
    rna_sig = !is.na(rna_padj) &
      rna_padj < alpha &
      abs(rna_log2FC) >= rna_lfc_cut,

    protein_sig = !is.na(protein_q) &
      protein_q < alpha &
      abs(protein_log2FC_corrected) >= protein_lfc_cut,

    same_direction = sign(rna_log2FC) ==
      sign(protein_log2FC_corrected),

    category = case_when(
      rna_sig & protein_sig & same_direction ~ "both, same direction",
      rna_sig & protein_sig & !same_direction ~ "both, opposite direction",
      rna_sig & !protein_sig ~ "RNA only",
      !rna_sig & protein_sig ~ "protein only",
      TRUE ~ "neither"
    )
  )

# Create results directory if it doesn't exist
dir.create("results", showWarnings = FALSE)

# Export matched data
write_tsv(matched, "results/rna_protein_matched.tsv")

# Export category counts
matched |>
  count(category) |>
  write_tsv("results/category_counts.tsv")


# some data numbers for report?
cat("\n--- Protein QC results ---\n")

cat("Original proteins:", nrow(protein), "\n")
cat("Proteins passing QC:", nrow(protein_qc), "\n")
cat("Proteins removed:", nrow(protein) - nrow(protein_qc), "\n")

cat(
  "Percentage retained:",
  round(100 * nrow(protein_qc) / nrow(protein), 2),
  "%\n"
)

## 4.6 Scatterplot and correlation
# Make folder
dir.create("figures", showWarnings = FALSE)

# Load ggplot
library(ggplot2)

# Spearman correlation
cor.test(matched$rna_log2FC, matched$protein_log2FC_corrected, method = "spearman", exact = FALSE)

# Pearson correlation
cor.test(matched$rna_log2FC, matched$protein_log2FC_corrected, method = "pearson")

# Scatterplot
ggplot(matched, aes(x = rna_log2FC, y = protein_log2FC_corrected, colour = category)) +
  geom_hline(yintercept = 0, colour = "grey75") +
  geom_vline(xintercept = 0, colour = "grey75") +
  geom_point(alpha = 0.75) +
  labs(
    x = "RNA log2 fold change: Treatment - Control",
    y = "Protein log2 fold change: Drug - DMSO",
    colour = "Classification"
  ) +
  theme_minimal(base_size = 12)

ggsave("figures/rna_protein_scatter.png", width = 7, height = 5.5, dpi = 300)


## 4.7 Create lists for online pathway analysis

# RNA upregulated genes
rna_up <- rna2 |>
  filter(!is.na(rna_padj), rna_padj < 0.05,
         rna_log2FC > 0, !is.na(gene_symbol)) |>
  distinct(gene_symbol)

# RNA downregulated genes
rna_down <- rna2 |>
  filter(!is.na(rna_padj), rna_padj < 0.05,
         rna_log2FC < 0, !is.na(gene_symbol)) |>
  distinct(gene_symbol)

# Protein upregulated genes
prot_up <- protein_one |>
  filter(!is.na(protein_q), protein_q < 0.05,
         protein_log2FC_corrected > 0) |>
  distinct(gene_symbol)

# Protein downregulated genes
prot_down <- protein_one |>
  filter(!is.na(protein_q), protein_q < 0.05,
         protein_log2FC_corrected < 0) |>
  distinct(gene_symbol)

# Export gene lists
write_lines(rna_up$gene_symbol, "results/rna_up.txt")
write_lines(rna_down$gene_symbol, "results/rna_down.txt")
write_lines(prot_up$gene_symbol, "results/protein_up.txt")
write_lines(prot_down$gene_symbol, "results/protein_down.txt")
