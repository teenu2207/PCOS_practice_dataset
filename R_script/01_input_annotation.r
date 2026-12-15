library(rtracklayer)

args <- commandArgs(trailingOnly = TRUE)
f1 <- args[1]
f2 <- args[2]
f3 <- args[3]

dir.create("../R_objects", showWarnings = FALSE, recursive = TRUE)
dir.create("../results", showWarnings = FALSE, recursive = TRUE)

print(getwd())
print("reading files")

ord <- c("NOPCOS5", "NOPCOS6", "PCOS1", "PCOS2", "PCOS3")

cnt <- read.csv(f1, row.names = 1, check.names = FALSE)
meta <- read.csv(f2, row.names = 1)

cnt <- cnt[, ord, drop = FALSE]
meta <- meta[ord, , drop = FALSE]

meta$condition <- factor(meta$condition, levels = c("control", "test"))
meta$condition_label <- ifelse(meta$condition == "control", "Control", "PCOS")
meta$condition_label <- factor(meta$condition_label, levels = c("Control", "PCOS"))

cm <- as.matrix(cnt)
storage.mode(cm) <- "integer"

saveRDS(list(count_mat = cm, coldata = meta, sample_order = ord),
        file = "../R_objects/input_data.rds")
print("saved input_data.rds")

print("reading gtf")
gtf <- import(f3)
gd <- as.data.frame(gtf)

if (!("gene_id" %in% colnames(gd))) {
  stop("gtf has no gene_id")
}

if (!("gene_name" %in% colnames(gd))) {
  gd$gene_name <- NA_character_
}

if (!("gene_biotype" %in% colnames(gd))) {
  if ("gene_type" %in% colnames(gd)) {
    gd$gene_biotype <- gd$gene_type
  } else {
    gd$gene_biotype <- NA_character_
  }
}

gd$gene_id <- as.character(gd$gene_id)
gd$gene_name <- as.character(gd$gene_name)
gd$gene_biotype <- as.character(gd$gene_biotype)

if ("type" %in% colnames(gd)) {
  gg <- gd[which(gd$type == "gene"), ]
} else {
  gg <- gd
}

if (nrow(gg) == 0) {
  print("no gene rows found, using gene_id instead")

  tmp <- gd[!is.na(gd$gene_id) & gd$gene_id != "", ]
  if (nrow(tmp) == 0) {
    stop("no gene ids found")
  }

  ids <- unique(tmp$gene_id)
  fi <- match(ids, tmp$gene_id)

  s <- tapply(tmp$start, tmp$gene_id, min)
  e <- tapply(tmp$end, tmp$gene_id, max)

  nm <- tmp[!is.na(tmp$gene_name) & tmp$gene_name != "", ]
  bt <- tmp[!is.na(tmp$gene_biotype) & tmp$gene_biotype != "", ]

  ann <- data.frame(
    gene_id = ids,
    chr = as.character(tmp$seqnames[fi]),
    start = as.integer(s[ids]),
    end = as.integer(e[ids]),
    strand = as.character(tmp$strand[fi]),
    gene_name = nm$gene_name[match(ids, nm$gene_id)],
    gene_biotype = bt$gene_biotype[match(ids, bt$gene_id)],
    stringsAsFactors = FALSE
  )
} else {
  ann <- data.frame(
    gene_id = gg$gene_id,
    chr = as.character(gg$seqnames),
    start = gg$start,
    end = gg$end,
    strand = as.character(gg$strand),
    gene_name = gg$gene_name,
    gene_biotype = gg$gene_biotype,
    stringsAsFactors = FALSE
  )
  ann <- ann[!duplicated(ann$gene_id), ]
}

rownames(ann) <- NULL

saveRDS(ann, file = "../R_objects/gene_annot.rds")
print("saved gene_annot.rds")
