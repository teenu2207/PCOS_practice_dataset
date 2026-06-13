suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
})

dir.create("../R_objects", showWarnings = FALSE, recursive = TRUE)
dir.create("../results", showWarnings = FALSE, recursive = TRUE)

message("Loading input objects...")
input_obj <- readRDS("../R_objects/input_data.rds")
gene_annot <- readRDS("../R_objects/gene_annot.rds")

count_mat <- input_obj$count_mat
coldata <- input_obj$coldata

message("Running DESeq2...")
dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ condition
)

dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

saveRDS(dds, file = "../R_objects/dds.rds")
message("Saved: ../R_objects/dds.rds")

vsd <- vst(dds, blind = FALSE)
saveRDS(vsd, file = "../R_objects/vsd.rds")
message("Saved: ../R_objects/vsd.rds")

res <- results(dds, contrast = c("condition", "test", "control"),alpha = 0.05)
saveRDS(res, file = "../R_objects/res.rds")
message("Saved: ../R_objects/res.rds")

message("Annotating results...")
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  left_join(gene_annot, by = "gene_id") %>%
  relocate(chr, start, end, strand, gene_name, gene_biotype, .after = gene_id) %>%
  mutate(
    display_name = ifelse(is.na(gene_name) | gene_name == "", gene_id, gene_name),
    padj_plot = ifelse(is.na(padj) | padj <= 0, 1, padj),
    category = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >= 1 ~ "Upregulated",
      !is.na(padj) & padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )

saveRDS(res_df, file = "../R_objects/res_df.rds")
message("Saved: ../R_objects/res_df.rds")

res_filtered <- res_df %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) >= 1) %>%
  arrange(padj, desc(abs(log2FoldChange)))

saveRDS(res_filtered, file = "../R_objects/res_filtered.rds")
message("Saved: ../R_objects/res_filtered.rds")

write.csv(gene_annot, "../results/gene_annotation_from_gtf.csv", row.names = FALSE, quote = FALSE)
write.csv(as.data.frame(counts(dds, normalized = TRUE)), "../results/normalized_counts.csv", quote = FALSE)
write.csv(as.data.frame(assay(vsd)), "../results/vst_transformed_counts.csv", quote = FALSE)

write.csv(
  res_df %>%
    select(gene_id, chr, start, end, strand, gene_name, gene_biotype,
           baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, category),
  "../results/result_all_annotated_with_category.csv",
  row.names = FALSE, quote = FALSE
)

write.csv(
  res_filtered %>%
    select(gene_id, chr, start, end, strand, gene_name, gene_biotype,
           baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, category),
  "../results/result_filtered_annotated_with_category.csv",
  row.names = FALSE, quote = FALSE
)