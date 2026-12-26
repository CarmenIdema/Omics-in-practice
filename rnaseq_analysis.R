library(DESeq2)
library(data.table)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(RColorBrewer)
dir.create("results_ordered", showWarnings = FALSE, recursive = TRUE)
dir.create("figures_ordered", showWarnings = FALSE, recursive = TRUE)

writeLines(capture.output(sessionInfo()), "results_ordered/sessionInfo.txt")

counts_df <- fread("data/gene_counts.tsv", data.table = FALSE, check.names = FALSE)
metadata <- fread("metadata/sample_metadata.tsv", data.table = FALSE)
gene_ids <- counts_df[[1]]
counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- gene_ids
mode(counts) <- "numeric"

stopifnot(!anyDuplicated(rownames(counts)))
stopifnot(!anyDuplicated(metadata$sample))
stopifnot(all(counts >= 0))
stopifnot(all(counts == round(counts)))
stopifnot(setequal(colnames(counts), metadata$sample))
metadata <- metadata[match(colnames(counts), metadata$sample), ]
stopifnot(identical(colnames(counts), metadata$sample))
rownames(metadata) <- metadata$sample

dim(counts)
summary(colSums(counts))
table(metadata$condition)
head(metadata)

lib_df <- data.frame(sample = colnames(counts),
library_size = colSums(counts),
condition = metadata$condition)
p_lib <- ggplot(lib_df, aes(sample, library_size, fill = condition)) +
geom_col() +
scale_y_continuous(labels = scales::comma) +
labs(x = NULL, y = "Total raw counts", title = "Library sizes") +
theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figures/library_sizes.pdf", p_lib, width = 8, height = 5)

metadata$condition <- factor(metadata$condition, levels = c(
    "K562_0h",
    "K562_6h",
    "K562_1d",
    "K562_2d",
    "K562_3d",
    "K562_4d",
    "K562_7d",
    "K562_8d"
    )
)
#metadata$condition <- relevel(metadata$condition, ref = "K562_0h")

dds <- DESeqDataSetFromMatrix(
countData = counts,
colData = metadata,
design = ~ condition
)

# Example only; confirm with the instructor
# metadata$batch <- factor(metadata$batch)
# dds <- DESeqDataSetFromMatrix(counts, metadata, design = ~ batch + condition)

keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
cat("Genes retained:", nrow(dds), "\n")

saveRDS(dds, "results/dds_prefiltered.rds")

vsd <- vst(dds, blind = TRUE)
vsd_mat <- assay(vsd)

pca_data <- plotPCA(vsd, intgroup = c("condition", "replicate"), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition, shape = replicate, label = name)) +
geom_point(size = 3) +
#geom_text_repel(show.legend = FALSE, max.overlaps = Inf) +
xlab(paste0("PC1: ", percent_var[1], "% variance")) +
ylab(paste0("PC2: ", percent_var[2], "% variance")) +
coord_equal() + theme_bw() +
labs(title = "PCA of variance-stabilized counts")
ggsave("figures/PCA_samples.pdf", p_pca, width = 7, height = 5.5)
fwrite(pca_data, "results/PCA_coordinates.tsv", sep = "\t")

sample_dists <- dist(t(vsd_mat))
sample_dist_mat <- as.matrix(sample_dists)
rownames(sample_dist_mat) <- colnames(vsd_mat)
colnames(sample_dist_mat) <- colnames(vsd_mat)
ann_col <- metadata[, c("condition", "replicate"), drop = FALSE]
pdf("figures/sample_distance_heatmap.pdf", width = 7, height = 6)
pheatmap(sample_dist_mat, annotation_col = ann_col, annotation_row = ann_col,
main = "Sample-to-sample distances")
dev.off()

selected_genes <- scan("metadata/selected_genes.txt", what = character(), quiet = TRUE)
present <- intersect(selected_genes, rownames(vsd_mat))
missing <- setdiff(selected_genes, rownames(vsd_mat))
writeLines(missing, "results/selected_genes_not_found.txt")
if (length(present) < 2) stop("Fewer than two selected genes were found")

heat_mat <- vsd_mat[present, , drop = FALSE]
heat_z <- t(scale(t(heat_mat)))
heat_z <- heat_z[complete.cases(heat_z), , drop = FALSE]
ann_col <- metadata[, c("condition", "replicate"), drop = FALSE]
pdf("figures/selected_gene_heatmap_zscore.pdf", width = 8, height = 7)
pheatmap(heat_z, annotation_col = ann_col,
cluster_rows = TRUE, cluster_cols = TRUE,
show_colnames = TRUE,
main = "Selected genes: row z-scores")
dev.off()

sample_order <- metadata$sample[order(metadata$condition, metadata$replicate)]
heat_z_ordered <- heat_z[, sample_order, drop = FALSE]
pdf("figures/selected_gene_heatmap_ordered.pdf", width = 8, height = 7)
pheatmap(heat_z_ordered, annotation_col = ann_col[sample_order, , drop = FALSE],
cluster_rows = TRUE, cluster_cols = FALSE,
main = "Selected genes by experimental group")
dev.off()

pdf("figures/selected_gene_heatmap_VST.pdf", width = 8, height = 7)
pheatmap(heat_mat, annotation_col = ann_col, scale = "none",
main = "Selected genes: VST expression")
dev.off()

#10. differential expression analysis with DESeq2
dds <- DESeq(dds)
resultsNames(dds)

res <- results(
dds,
contrast = c("condition", "K562_6h", "K562_0h"),
alpha = 0.05
)
summary(res)

res_1d <- results(dds, contrast = c("condition", "K562_1d", "K562_0h"), alpha = 0.05)

res_2d <- results(dds, contrast = c("condition", "K562_2d", "K562_0h"), alpha = 0.05)

res_3d <- results(dds, contrast = c("condition", "K562_3d", "K562_0h"), alpha = 0.05)

res_4d <- results(dds, contrast = c("condition", "K562_4d", "K562_0h"), alpha = 0.05)

res_7d <- results(dds, contrast = c("condition", "K562_7d", "K562_0h"), alpha = 0.05)

res_8d <- results(dds, contrast = c("condition", "K562_8d", "K562_0h"), alpha = 0.05)


# Shrink log2 fold changes for all timepoints vs 0h

res_shrunk_6h <- lfcShrink(
    dds,
    coef = "condition_K562_6h_vs_K562_0h",
    type = "apeglm"
)

res_shrunk_1d <- lfcShrink(
    dds,
    coef = "condition_K562_1d_vs_K562_0h",
    type = "apeglm"
)

res_shrunk_2d <- lfcShrink(
    dds,
    coef = "condition_K562_2d_vs_K562_0h",
    type = "apeglm"
)

res_shrunk_3d <- lfcShrink(
    dds,
    coef = "condition_K562_3d_vs_K562_0h",
    type = "apeglm"
)

res_shrunk_4d <- lfcShrink(
    dds,
    coef = "condition_K562_4d_vs_K562_0h",
    type = "apeglm"
)

res_shrunk_7d <- lfcShrink(
    dds,
    coef = "condition_K562_7d_vs_K562_0h",
    type = "apeglm"
)

res_shrunk_8d <- lfcShrink(
    dds,
    coef = "condition_K562_8d_vs_K562_0h",
    type = "apeglm"
)

# Export results

all_results <- list(
    "6h" = res_shrunk_6h,
    "1d" = res_shrunk_1d,
    "2d" = res_shrunk_2d,
    "3d" = res_shrunk_3d,
    "4d" = res_shrunk_4d,
    "7d" = res_shrunk_7d,
    "8d" = res_shrunk_8d
)

for (timepoint in names(all_results)) {

    res_df <- as.data.frame(all_results[[timepoint]])
    res_df$gene_id <- rownames(res_df)

    res_df <- res_df[order(res_df$padj, na.last = TRUE), ]

    fwrite(
        res_df,
        paste0("results/DE_K562_", timepoint, "_vs_0h.tsv"),
        sep = "\t",
        na = "NA"
    )
}

# 11.Interpret DESeq2 results
padj_cutoff <- 0.05
lfc_cutoff <- 1
res_df$status <- "Not significant"
res_df$status[!is.na(res_df$padj) & res_df$padj < padj_cutoff &
res_df$log2FoldChange >= lfc_cutoff] <- "Higher in Treatment"
res_df$status[!is.na(res_df$padj) & res_df$padj < padj_cutoff &
res_df$log2FoldChange <= -lfc_cutoff] <- "Lower in Treatment"
table(res_df$status)

# MA plot
for (timepoint in names(all_results)) {
    pdf(paste0("figures/MA_", timepoint, "_vs_0h.pdf"), width = 7, height = 5)
    plotMA(all_results[[timepoint]], alpha = 0.05, ylim = c(-5, 5),
    main = paste(timepoint, "versus K562_0h")
    )
    dev.off()
}

# Make volcano plot
# Volcano plots
for (timepoint in names(all_results)) {

    res_df <- as.data.frame(all_results[[timepoint]])

    plot_df <- res_df
    plot_df$gene_id <- rownames(plot_df)
    plot_df$minus_log10_padj <- -log10(pmax(plot_df$padj, .Machine$double.xmin))
    plot_df$minus_log10_padj[is.na(plot_df$padj)] <- NA_real_

    # calculate status again
    padj_cutoff <- 0.05
    lfc_cutoff <- 1

    plot_df$status <- "Not significant"

    plot_df$status[!is.na(plot_df$padj) & plot_df$padj < padj_cutoff &
    plot_df$log2FoldChange >= lfc_cutoff] <- "Higher in Treatment"

    plot_df$status[!is.na(plot_df$padj) & plot_df$padj < padj_cutoff &
    plot_df$log2FoldChange <= -lfc_cutoff] <- "Lower in Treatment"

    table(plot_df$status)
    
    label_pool <- subset(plot_df, status != "Not significant" & !is.na(padj))
    label_genes <- head(label_pool[order(label_pool$padj), ], 12)

    p_volcano <- ggplot(plot_df, aes(log2FoldChange, minus_log10_padj, color = status)) +
        geom_point(alpha = 0.65, size = 1.4, na.rm = TRUE) +
        geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2) +
        geom_hline(yintercept = -log10(padj_cutoff), linetype = 2) +
        scale_color_manual(values = c(
            "Lower in Treatment" = "#377EB8",
            "Not significant" = "grey70",
            "Higher in Treatment" = "#E41A1C")) +
        geom_text_repel(data = label_genes, aes(label = gene_id),
                        size = 3, max.overlaps = Inf, show.legend = FALSE) +
        labs(title = paste(timepoint, "versus K562_0h"),
             x = "Shrunken log2 fold change",
             y = expression(-log[10](adjusted~p)), color = NULL) +
        theme_bw()

    ggsave(paste0("figures/volcano_", timepoint, "_vs_0h.pdf"), p_volcano,
           width = 7.5, height = 6)

    ggsave(paste0("figures/volcano_", timepoint, "_vs_0h.png"), p_volcano,
           width = 7.5, height = 6, dpi = 300)
}

# 13. Validate selected differential-expression results
gene_to_plot <- "ENSG00000140262.19"
count_df <- plotCounts(dds, gene = gene_to_plot,
intgroup = c("condition", "replicate"), returnData = TRUE)
p_count <- ggplot(count_df, aes(condition, count, color = replicate)) +
geom_point(position = position_jitter(width = 0.08), size = 3) +
scale_y_log10() + theme_bw() +
labs(title = gene_to_plot, y = "Normalized count (log scale)")
ggsave(paste0("figures/counts_", gene_to_plot, ".pdf"),
p_count, width = 5, height = 4.5)
