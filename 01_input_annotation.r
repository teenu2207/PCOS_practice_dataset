suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(rtracklayer)
})

args <- commandArgs(trailingOnly = TRUE)
counts_file  <- args[1]
coldata_file <- args[2]
gtf_file     <- args[3]

dir.create("../R_objects", showWarnings = FALSE, recursive = TRUE)
dir.create("../results", showWarnings = FALSE, recursive = TRUE)

message("Current working directory: ", getwd())
message("Reading count matrix and sample metadata...")

sample_order <- c("NOPCOS5", "NOPCOS6", "PCOS1", "PCOS2", "PCOS3")
label_control <- "Control"
label_test <- "PCOS"

count_raw <- read.csv(counts_file, row.names = 1, check.names = FALSE)
coldata <- read.csv(coldata_file, row.names = 1)

count_raw <- count_raw[, sample_order, drop = FALSE]
coldata <- coldata[sample_order, , drop = FALSE]
coldata$condition <- factor(coldata$condition, levels = c("control", "test"))
coldata$condition_label <- factor(
  ifelse(coldata$condition == "control", label_control, label_test),
  levels = c(label_control, label_test)
)

count_mat <- as.matrix(count_raw)
storage.mode(count_mat) <- "integer"

saveRDS(
  list(
    count_mat = count_mat,
    coldata = coldata,
    sample_order = sample_order
  ),
  file = "../R_objects/input_data.rds"
)
message("Saved: ../R_objects/input_data.rds")

message("Importing GTF annotation...")
gtf_gr <- rtracklayer::import(gtf_file)

if ("type" %in% colnames(mcols(gtf_gr))) {
  gene_gr <- gtf_gr[mcols(gtf_gr)$type == "gene"]
} else {
  gene_gr <- gtf_gr
}

if (length(gene_gr) == 0) {
  message("No explicit gene entries found; summarizing by gene_id...")
  if (!("gene_id" %in% colnames(mcols(gtf_gr)))) stop("GTF lacks gene_id.")
  gtf_df <- as.data.frame(gtf_gr)
  gtf_df <- gtf_df[!is.na(gtf_df$gene_id) & gtf_df$gene_id != "", , drop = FALSE]

  if (!("gene_name" %in% colnames(gtf_df))) gtf_df$gene_name <- NA_character_
  if (!("gene_biotype" %in% colnames(gtf_df))) {
    if ("gene_type" %in% colnames(gtf_df)) {
      gtf_df$gene_biotype <- gtf_df$gene_type
    } else {
      gtf_df$gene_biotype <- NA_character_
    }
  }

  first_non_na <- function(x) {
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0) NA_character_ else x[1]
  }

  gene_annot <- gtf_df %>%
    group_by(gene_id) %>%
    summarise(
      chr = as.character(dplyr::first(seqnames)),
      start = min(start, na.rm = TRUE),
      end = max(end, na.rm = TRUE),
      strand = as.character(dplyr::first(strand)),
      gene_name = first_non_na(gene_name),
      gene_biotype = first_non_na(gene_biotype),
      .groups = "drop"
    )
} else {
  gene_df <- as.data.frame(gene_gr)
  if (!("gene_id" %in% colnames(gene_df))) stop("Gene entries in GTF lack gene_id.")
  if (!("gene_name" %in% colnames(gene_df))) gene_df$gene_name <- NA_character_
  if (!("gene_biotype" %in% colnames(gene_df))) {
    if ("gene_type" %in% colnames(gene_df)) {
      gene_df$gene_biotype <- gene_df$gene_type
    } else {
      gene_df$gene_biotype <- NA_character_
    }
  }

  gene_annot <- gene_df %>%
    transmute(
      gene_id = gene_id,
      chr = as.character(seqnames),
      start = start,
      end = end,
      strand = as.character(strand),
      gene_name = gene_name,
      gene_biotype = gene_biotype
    ) %>%
    distinct(gene_id, .keep_all = TRUE)
}

saveRDS(gene_annot, file = "../R_objects/gene_annot.rds")
message("Saved: ../R_objects/gene_annot.rds")