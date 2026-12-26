
# ============================================================
# INTEGRATION - VERSION 2
# TCF12 ChIP-seq + Histone ChIP-seq + RNA-seq + Proteomics
# RNA: 8d treatment vs 0h control
# Protein: drug vs DMSO; positive effect = higher in drug
# TCF12 binding is not interpreted as activation.
# Histone marks are not interpreted as differential changes.
# H3K27me3 retained but excluded from candidate ranking.
# Protein mapping ambiguities are flagged.
# Original version 1 outputs are preserved.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
})

# ---- 0. Paths and settings ----

f_rna <- "/scratch/cidema/Prot_RNA_Analysis/DE_K562_8d_vs_0h.tsv"
f_prot <- "/scratch/cidema/Prot_RNA_Analysis/Matrix_log_filt_DE_03_DMSO_drug.txt"
f_epi <- "/scratch/cidema/Chip_RNA_Analysis/Corrected/Integrated_table.tsv"
gtf <- "/scratch/cidema/genomes/GRCh38/GRCh38.annotation.gtf"

outdir <- "/scratch/cidema/Integration/v2"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

RNA_PADJ <- 0.05
RNA_LFC <- 1
PROT_Q <- 0.05

strip_ver <- function(x) sub("\\..*$", "", as.character(x))
parse_num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)), fixed = TRUE)))

# ---- 1. RNA-seq backbone ----

raw <- gsub('"', "", readLines(f_rna)[-1])
gene_id <- str_extract(raw, "ENSG[0-9]+(\\.[0-9]+)?")

nums <- read.table(
  text = sub("ENSG.*$", "", raw), sep = "", header = FALSE,
  col.names = c("baseMean", "rna_log2FC", "lfcSE", "pvalue", "rna_padj"),
  na.strings = "NA", fill = TRUE
)

if (length(gene_id) != nrow(nums)) stop("RNA gene IDs and numerical data have different lengths.")

rna <- bind_cols(gene_id = gene_id, nums) %>%
  filter(!is.na(gene_id)) %>%
  mutate(gene_id_base = strip_ver(gene_id)) %>%
  distinct(gene_id_base, .keep_all = TRUE) %>%
  mutate(
    rna_tested = TRUE,
    rna_direction = case_when(
      is.na(rna_padj) | is.na(rna_log2FC) ~ "NA",
      rna_padj < RNA_PADJ & rna_log2FC >= RNA_LFC ~ "UP",
      rna_padj < RNA_PADJ & rna_log2FC <= -RNA_LFC ~ "DOWN",
      TRUE ~ "NS"
    ),
    rna_significant = rna_direction %in% c("UP", "DOWN")
  )

cat("RNA universe:", nrow(rna), "\n")

# ---- 2. Gene annotation ----

g <- read_tsv(
  gtf, comment = "#", col_names = FALSE,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) %>%
  filter(X3 == "gene")

ann <- tibble(
  gene_id_base = strip_ver(str_match(g$X9, 'gene_id "([^"]+)"')[, 2]),
  gene_symbol = str_match(g$X9, 'gene_name "([^"]+)"')[, 2],
  gene_description = NA_character_
) %>%
  filter(!is.na(gene_id_base)) %>%
  distinct(gene_id_base, .keep_all = TRUE)

rna <- rna %>% left_join(ann, by = "gene_id_base")

cat("Gene symbols mapped:", sum(!is.na(rna$gene_symbol)), "\n")

# ---- 3. ChIP-seq and histone marks ----

chip <- read.delim(f_epi, check.names = FALSE, stringsAsFactors = FALSE)

required_chip <- c("Gene", "TCF12", "H3K27ac", "H3K4me3", "H3K27me3")
if (!all(required_chip %in% names(chip))) stop("Required ChIP-seq columns are missing.")

chip <- chip %>%
  mutate(gene_id_base = strip_ver(Gene)) %>%
  distinct(gene_id_base, .keep_all = TRUE) %>%
  transmute(
    gene_id_base,
    tfoi_score = parse_num(TCF12),
    H3K27ac = parse_num(H3K27ac),
    H3K4me3 = parse_num(H3K4me3),
    H3K27me3 = parse_num(H3K27me3),
    chip_record_present = TRUE,
    tfoi_binding = case_when(
      is.na(tfoi_score) ~ "UNKNOWN",
      tfoi_score > 0 ~ "BOUND",
      TRUE ~ "NO_SIGNAL"
    ),
    H3K27ac_present = !is.na(H3K27ac) & H3K27ac > 0,
    H3K4me3_present = !is.na(H3K4me3) & H3K4me3 > 0,
    H3K27me3_present = !is.na(H3K27me3) & H3K27me3 > 0
  ) %>%
  mutate(
    active_mark_signal = H3K27ac_present | H3K4me3_present,
    chromatin_pattern = case_when(
      is.na(H3K27ac) & is.na(H3K4me3) & is.na(H3K27me3) ~ "UNKNOWN",
      active_mark_signal & H3K27me3_present ~ "ACTIVE_AND_H3K27ME3",
      active_mark_signal ~ "ACTIVE_MARKS_ONLY",
      H3K27me3_present ~ "H3K27ME3_ONLY",
      TRUE ~ "NO_HISTONE_SIGNAL"
    )
  )

cat(
  "ChIP-seq genes:", nrow(chip), "\n",
  "TCF12 binding:", sum(chip$tfoi_binding == "BOUND"), "\n",
  "H3K27ac positive:", sum(chip$H3K27ac_present), "\n",
  "H3K4me3 positive:", sum(chip$H3K4me3_present), "\n",
  "H3K27me3 positive:", sum(chip$H3K27me3_present), "\n"
)

# ---- 4. Proteomics ----

p <- read.delim(
  f_prot, check.names = FALSE, quote = "",
  comment.char = "", stringsAsFactors = FALSE
)

# Remove two Perseus annotation rows
p <- p[-(1:2), ]

col_q <- grep("q-value", names(p), value = TRUE)[1]
col_d <- grep("Difference", names(p), value = TRUE)[1]

if (is.na(col_q) || is.na(col_d)) stop("Protein q-value or Difference column not found.")

p$protein_q <- parse_num(p[[col_q]])
p$protein_effect <- parse_num(p[[col_d]])

# Validate Perseus direction using raw intensities
drug <- grep("^int_DMSO_drug_", names(p), value = TRUE)
dmso <- grep("^int_DMSO_[0-9]", names(p), value = TRUE)

if (length(drug) == 0 || length(dmso) == 0) stop("Could not identify drug and DMSO intensity columns.")

drug_values <- sapply(p[drug], parse_num)
dmso_values <- sapply(p[dmso], parse_num)
calc <- rowMeans(drug_values, na.rm = TRUE) - rowMeans(dmso_values, na.rm = TRUE)
valid <- is.finite(calc) & is.finite(p$protein_effect)
direction_cor <- cor(calc[valid], p$protein_effect[valid])

cat("Protein direction correlation:", direction_cor, "\n")
cat("Valid comparisons:", sum(valid), "\n")

if (!is.finite(direction_cor) || abs(direction_cor) < 0.8) {
  stop("Protein direction validation failed. Check Perseus differences.")
}

if (direction_cor < 0) {
  p$protein_effect <- -p$protein_effect
  cat("Perseus difference sign reversed.\n")
} else {
  cat("Perseus difference sign retained.\n")
}

# Prepare protein groups
p <- p %>%
  transmute(
    protein_group = Protein.Group, Genes, protein_effect, protein_q,
    n_genes_in_group = str_count(Genes, ";") + 1
  )

prot <- p %>%
  separate_rows(Genes, sep = ";") %>%
  mutate(gene_symbol = str_trim(Genes)) %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  group_by(gene_symbol) %>%
  arrange(protein_q, .by_group = TRUE) %>%
  summarise(
    protein_group = first(protein_group),
    protein_effect = first(protein_effect),
    protein_q = first(protein_q),
    group_ambig = any(n_genes_in_group > 1),
    .groups = "drop"
  )

# ---- 5. Integrate all datasets ----

sym_dups <- rna %>%
  filter(!is.na(gene_symbol)) %>%
  count(gene_symbol) %>%
  filter(n > 1) %>%
  pull(gene_symbol)

ev <- rna %>%
  left_join(chip, by = "gene_id_base") %>%
  left_join(prot, by = "gene_symbol") %>%
  mutate(
    chip_record_present = coalesce(chip_record_present, FALSE),
    tfoi_binding = coalesce(tfoi_binding, "UNKNOWN"),
    H3K27ac_present = coalesce(H3K27ac_present, FALSE),
    H3K4me3_present = coalesce(H3K4me3_present, FALSE),
    H3K27me3_present = coalesce(H3K27me3_present, FALSE),
    active_mark_signal = H3K27ac_present | H3K4me3_present,
    regulatory_signal = tfoi_binding == "BOUND" | active_mark_signal,
    protein_measured = !is.na(protein_group),
    protein_mapping_ambiguous = coalesce(group_ambig, FALSE) |
      (!is.na(gene_symbol) & gene_symbol %in% sym_dups),
    protein_direction = case_when(
      !protein_measured ~ "NA",
      protein_mapping_ambiguous ~ "AMBIG",
      is.na(protein_q) | is.na(protein_effect) ~ "NA",
      protein_q < PROT_Q & protein_effect > 0 ~ "UP",
      protein_q < PROT_Q & protein_effect < 0 ~ "DOWN",
      TRUE ~ "NS"
    ),
    protein_significant = protein_direction %in% c("UP", "DOWN"),
    rna_protein_agreement = case_when(
      rna_direction %in% c("UP", "DOWN") &
        protein_direction %in% c("UP", "DOWN") &
        rna_direction == protein_direction ~ "CONCORDANT",
      rna_direction %in% c("UP", "DOWN") &
        protein_direction %in% c("UP", "DOWN") ~ "DISCORDANT",
      TRUE ~ "NOT_BOTH_SIGNIFICANT"
    )
  )

# ---- 6. Evidence classifications ----

ev <- ev %>%
  mutate(
    evidence_pattern = case_when(
      regulatory_signal & rna_significant & protein_significant &
        rna_protein_agreement == "CONCORDANT" ~
        "Regulatory signal + RNA/protein concordant",

      regulatory_signal & rna_significant & protein_significant &
        rna_protein_agreement == "DISCORDANT" ~
        "Regulatory signal + RNA/protein discordant",

      rna_significant & protein_significant &
        rna_protein_agreement == "DISCORDANT" ~
        "RNA-protein discordant",

      regulatory_signal & rna_significant ~ "Regulatory signal + RNA",
      regulatory_signal & protein_significant ~ "Regulatory signal + protein",
      rna_significant & protein_significant ~ "RNA + protein concordant",
      regulatory_signal ~ "Regulatory signal only",
      rna_significant ~ "RNA only",
      protein_significant ~ "Protein only",
      TRUE ~ "No significant expression evidence"
    ),
    evidence_score =
      as.integer(tfoi_binding == "BOUND") +
      as.integer(H3K27ac_present) +
      as.integer(H3K4me3_present) +
      as.integer(rna_significant) +
      as.integer(protein_significant) +
      as.integer(rna_protein_agreement == "CONCORDANT"),
    candidate_priority = case_when(
      regulatory_signal & rna_significant & protein_significant &
        rna_protein_agreement == "CONCORDANT" ~ 3L,
      regulatory_signal & (rna_significant | protein_significant) ~ 2L,
      rna_significant & protein_significant ~ 1L,
      TRUE ~ 0L
    ),
    caveat = case_when(
      protein_mapping_ambiguous ~ "Protein-to-gene mapping ambiguous",
      rna_protein_agreement == "DISCORDANT" ~ "RNA and protein changes have opposing directions",
      !chip_record_present ~ "No matching ChIP-seq record",
      TRUE ~ "Association only; binding and histone marks do not establish causality"
    ),
    follow_up = "Further biological validation"
  )

# ---- 7. Export complete evidence table ----

out <- ev %>%
  select(
    gene_id, gene_symbol, gene_description,
    tfoi_score, tfoi_binding,
    H3K27ac, H3K27ac_present,
    H3K4me3, H3K4me3_present,
    H3K27me3, H3K27me3_present,
    chromatin_pattern, active_mark_signal, regulatory_signal, chip_record_present,
    baseMean, rna_log2FC, rna_padj, rna_significant, rna_direction,
    protein_group, protein_effect, protein_q, protein_measured,
    protein_mapping_ambiguous, protein_significant, protein_direction,
    rna_protein_agreement, evidence_pattern, evidence_score,
    candidate_priority, caveat, follow_up
  )

write_tsv(out, file.path(outdir, "multiomics_evidence_table_v2.tsv"))

# ---- 8. Export individual comparisons ----

write_tsv(
  out %>% select(
    gene_id, gene_symbol, H3K27ac_present, H3K4me3_present,
    H3K27me3_present, chromatin_pattern, rna_direction,
    rna_log2FC, rna_padj
  ),
  file.path(outdir, "epi_rna_comparison_v2.tsv")
)

write_tsv(
  out %>% select(
    gene_id, gene_symbol, tfoi_score, tfoi_binding,
    rna_direction, rna_log2FC, rna_padj
  ),
  file.path(outdir, "TFOI_rna_comparison_v2.tsv")
)

write_tsv(
  out %>% select(
    gene_id, gene_symbol, rna_direction, rna_log2FC,
    protein_direction, protein_effect, protein_q,
    rna_protein_agreement
  ),
  file.path(outdir, "rna_protein_comparison_v2.tsv")
)

# ---- 9. Select 30 candidate genes ----

cand <- ev %>%
  filter(
    regulatory_signal,
    rna_significant | protein_significant,
    !is.na(gene_symbol)
  ) %>%
  arrange(
    desc(candidate_priority),
    desc(evidence_score),
    desc(abs(rna_log2FC))
  ) %>%
  slice_head(n = 30)

write_tsv(cand, file.path(outdir, "candidate_genes_30_v2.tsv"))

# ---- 10. Quality control ----

cat("\n===== MULTI-OMICS QC: VERSION 2 =====\n")
cat("RNA universe:", nrow(out), "\n")
cat("Gene symbols mapped:", sum(!is.na(out$gene_symbol)), "\n")
cat("ChIP-seq records:", sum(out$chip_record_present), "\n")
cat("TCF12 bound:", sum(out$tfoi_binding == "BOUND"), "\n")
cat("H3K27ac positive:", sum(out$H3K27ac_present), "\n")
cat("H3K4me3 positive:", sum(out$H3K4me3_present), "\n")
cat("H3K27me3 positive:", sum(out$H3K27me3_present), "\n")
cat("Protein measured:", sum(out$protein_measured), "\n")
cat("Ambiguous protein mappings:", sum(out$protein_mapping_ambiguous), "\n")
cat("Significant RNA:", sum(out$rna_significant), "\n")
cat("Significant protein:", sum(out$protein_significant), "\n")

cat("\nRNA-protein agreement:\n")
print(table(out$rna_protein_agreement))

cat("\nEvidence pattern distribution:\n")
print(table(out$evidence_pattern))

cat("\nCandidates selected:", nrow(cand), "\n")
cat("\nOutput directory:", outdir, "\n")
cat("\nAnalysis completed successfully.\n")
