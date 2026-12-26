counts <- read.delim(
  "/home/cidema/projects/brbseq/downstream/data/gene_counts.tsv",
  check.names=FALSE
)

metadata <- read.delim(
  "/home/cidema/projects/brbseq/downstream/metadata/sample_metadata.tsv",
  check.names=FALSE
)

samples_0h <- metadata$sample[metadata$condition == "K562_0h"]

mean_0h <- rowMeans(counts[, samples_0h])

expression <- data.frame(
  Gene = counts[[1]],
  Expression = mean_0h
)

write.table(
  expression,
  "RNA_0h_mean_expression.tsv",
  sep="\t",
  quote=FALSE,
  row.names=FALSE
)

cat("Samples used:", paste(samples_0h, collapse=", "), "\n")
cat("Genes:", nrow(expression), "\n")
head(expression)

