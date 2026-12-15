library(DESeq2)

dir.create("../R_objects", showWarnings = FALSE, recursive = TRUE)
dir.create("../results", showWarnings = FALSE, recursive = TRUE)

print("loading")
obj <- readRDS("../R_objects/input_data.rds")
ann <- readRDS("../R_objects/gene_annot.rds")

cm <- obj$count_mat
cd <- obj$coldata

print("running deseq")
d <- DESeqDataSetFromMatrix(countData = cm, colData = cd, design = ~ condition)

d <- d[rowSums(counts(d)) >= 10, ]
d <- DESeq(d)

saveRDS(d, file = "../R_objects/dds.rds")
print("saved dds")

v <- vst(d, blind = FALSE)
saveRDS(v, file = "../R_objects/vsd.rds")
print("saved vsd")

r <- results(d, contrast = c("condition", "test", "control"), alpha = 0.05)
saveRDS(r, file = "../R_objects/res.rds")
print("saved res")

print("annotating")
rd <- as.data.frame(r)
rd$gene_id <- rownames(rd)

idx <- match(rd$gene_id, ann$gene_id)
rd$chr <- ann$chr[idx]
rd$start <- ann$start[idx]
rd$end <- ann$end[idx]
rd$strand <- ann$strand[idx]
rd$gene_name <- ann$gene_name[idx]
rd$gene_biotype <- ann$gene_biotype[idx]

rd <- rd[, c("gene_id", "chr", "start", "end", "strand", "gene_name", "gene_biotype",
             "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
rownames(rd) <- NULL

rd$display_name <- ifelse(is.na(rd$gene_name) | rd$gene_name == "", rd$gene_id, rd$gene_name)
rd$padj_plot <- ifelse(is.na(rd$padj) | rd$padj <= 0, 1, rd$padj)

rd$category <- "Not significant"
rd$category[which(rd$padj < 0.05 & rd$log2FoldChange >= 1)] <- "Upregulated"
rd$category[which(rd$padj < 0.05 & rd$log2FoldChange <= -1)] <- "Downregulated"

saveRDS(rd, file = "../R_objects/res_df.rds")
print("saved res_df")

rf <- rd[which(rd$padj < 0.05 & abs(rd$log2FoldChange) >= 1), ]
rf <- rf[order(rf$padj, -abs(rf$log2FoldChange)), ]
rownames(rf) <- NULL

saveRDS(rf, file = "../R_objects/res_filtered.rds")
print("saved res_filtered")

keep <- c("gene_id", "chr", "start", "end", "strand", "gene_name", "gene_biotype",
          "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "category")

write.csv(ann, "../results/gene_annotation_from_gtf.csv", row.names = FALSE, quote = FALSE)
write.csv(as.data.frame(counts(d, normalized = TRUE)), "../results/normalized_counts.csv", quote = FALSE)
write.csv(as.data.frame(assay(v)), "../results/vst_transformed_counts.csv", quote = FALSE)

write.csv(rd[, keep], "../results/result_all_annotated_with_category.csv",
          row.names = FALSE, quote = FALSE)

write.csv(rf[, keep], "../results/result_filtered_annotated_with_category.csv",
          row.names = FALSE, quote = FALSE)
