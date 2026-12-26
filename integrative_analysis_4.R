
library(dplyr)
library(corrplot)
library(ggplot2)

# 1. Read expression data (mean of three 0h replicates)
expr <- read.delim("RNA_0h_mean_expression.tsv",
                   stringsAsFactors=FALSE)

# Remove Ensembl version suffixes from gene IDs
strip_version <- function(x) sub("\\.[0-9]+$", "", as.character(x))

expr$Gene <- strip_version(expr$Gene)

# 2. Read TCF12 scores
tf <- read.delim("TCF12_gene_scores_ENSG.tsv",
                 header=FALSE,
                 col.names=c("Gene","TCF12"))

# 3. Read histone modification scores
k27ac <- read.delim("H3K27ac_gene_scores_ENSG.tsv",
                    header=FALSE,
                    col.names=c("Gene","H3K27ac"))

k4me3 <- read.delim("H3K4me3_gene_scores_ENSG.tsv",
                    header=FALSE,
                    col.names=c("Gene","H3K4me3"))

k27me3 <- read.delim("H3K27me3_gene_scores_ENSG.tsv",
                     header=FALSE,
                     col.names=c("Gene","H3K27me3"))

# Remove Ensembl version suffixes from all score files
tf$Gene <- strip_version(tf$Gene)
k27ac$Gene <- strip_version(k27ac$Gene)
k4me3$Gene <- strip_version(k4me3$Gene)
k27me3$Gene <- strip_version(k27me3$Gene)

# Check for duplicate IDs before joining
stopifnot(!anyDuplicated(expr$Gene))
stopifnot(!anyDuplicated(tf$Gene))
stopifnot(!anyDuplicated(k27ac$Gene))
stopifnot(!anyDuplicated(k4me3$Gene))
stopifnot(!anyDuplicated(k27me3$Gene))

# 4. Integrate datasets
data <- expr %>%
    left_join(tf, by="Gene") %>%
    left_join(k27ac, by="Gene") %>%
    left_join(k4me3, by="Gene") %>%
    left_join(k27me3, by="Gene")

# Replace missing ChIP-seq scores with zero only
score_cols <- c("TCF12", "H3K27ac", "H3K4me3", "H3K27me3")
data[score_cols] <- lapply(data[score_cols], function(x) {
    x[is.na(x)] <- 0
    x
})

# 5. Log-transform expression
data$logExpr <- log2(data$Expression + 1)

# 6. Report ChIP-seq coverage
cat("RNA genes:", nrow(data), "\n")
for (col in score_cols) {
    cat(col, "non-zero genes:", sum(data[[col]] > 0), "\n")
}

# 7. Scatterplots
p1 <- ggplot(data, aes(TCF12, logExpr)) +
    geom_point(alpha=0.4) +
    geom_smooth(method="lm") +
    theme_bw()
ggsave("TCF12_vs_expression.png", plot=p1)

p2 <- ggplot(data, aes(H3K27ac, logExpr)) +
    geom_point(alpha=0.4) +
    geom_smooth(method="lm") +
    theme_bw()
ggsave("H3K27ac_vs_expression.png", plot=p2)

p3 <- ggplot(data, aes(H3K4me3, logExpr)) +
    geom_point(alpha=0.4) +
    geom_smooth(method="lm") +
    theme_bw()
ggsave("H3K4me3_vs_expression.png", plot=p3)

p4 <- ggplot(data, aes(H3K27me3, logExpr)) +
    geom_point(alpha=0.4) +
    geom_smooth(method="lm") +
    theme_bw()
ggsave("H3K27me3_vs_expression.png", plot=p4)

# 8. Spearman correlations
cor.test(data$TCF12, data$logExpr, method="spearman")
cor.test(data$H3K27ac, data$logExpr, method="spearman")
cor.test(data$H3K4me3, data$logExpr, method="spearman")
cor.test(data$H3K27me3, data$logExpr, method="spearman")

# 9. Correlation matrix
mat <- data %>%
    select(logExpr, TCF12, H3K27ac, H3K4me3, H3K27me3)

cm <- cor(mat, method="spearman")

png("Correlation_heatmap.png", width=1000, height=800)
corrplot(cm, method="color", type="upper",
         addCoef.col="black")
dev.off()

# 10. Multiple regression
model <- lm(logExpr ~ TCF12 + H3K27ac + H3K4me3 + H3K27me3,
            data=data)

model_results <- summary(model)
print(model_results)

# Save regression output
capture.output(model_results,
               file="Multiple_regression_results.txt")

# 11. Save integrated table
write.table(data, "Integrated_table.tsv",
            sep="\t", quote=FALSE, row.names=FALSE)

cat("Integration completed.\n")
