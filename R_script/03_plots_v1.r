library(DESeq2)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(ggrepel)
library(grid)
library(patchwork)

out <- "../results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS("../R_objects/input_data.rds")
d <- readRDS("../R_objects/dds.rds")
v <- readRDS("../R_objects/vsd.rds")
r <- readRDS("../R_objects/res.rds")
rd <- readRDS("../R_objects/res_df.rds")
rf <- readRDS("../R_objects/res_filtered.rds")

cd <- obj$coldata
so <- obj$sample_order

gc <- c("Control" = "#4C78A8", "PCOS" = "#E45756")
rc <- c("Upregulated" = "#D84B6A", "Downregulated" = "#4F83C2", "Not significant" = "#BDBDBD")
bf <- c("Control" = "#D84B6A", "PCOS" = "#4F83C2")
dc <- c("Control" = "#1C1C1C", "PCOS" = "#1C1C1C")

print("dispersion")
pdf(file.path(out, "dispersion_plot.pdf"), width = 8, height = 6)
plotDispEsts(d, main = "Gene-wise Dispersion Estimates", cex = 0.4)
dev.off()

print("pca")
pd <- plotPCA(v, intgroup = "condition", returnData = TRUE)
pd$name <- factor(rownames(pd), levels = so)
pd <- pd[match(so, pd$name), , drop = FALSE]
pd$condition_label <- ifelse(pd$condition == "control", "Control", "PCOS")
pv <- round(100 * attr(pd, "percentVar"))

p1 <- ggplot(pd, aes(x = PC1, y = PC2, colour = condition_label)) +
  geom_point(size = 4.2, alpha = 0.95) +
  geom_text_repel(
    aes(label = name),
    size = 4,
    show.legend = FALSE,
    box.padding = 0.7,
    point.padding = 0.55,
    force = 2.5,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.color = "grey55",
    seed = 123
  ) +
  scale_colour_manual(values = gc, name = "Group") +
  labs(
    title = "PCA: PCOS vs Control",
    x = paste0("PC1: ", pv[1], "% variance"),
    y = paste0("PC2: ", pv[2], "% variance")
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave(file.path(out, "pca_plot.pdf"), p1, width = 8, height = 6, device = "pdf")

print("ma")
pdf(file.path(out, "ma_plot.pdf"), width = 8, height = 6)
plotMA(r, ylim = c(-5, 5), alpha = 0.05, main = "MA Plot: PCOS vs Control",
       colNonSig = "grey60", colSig = "blue")
legend("topright", legend = c("Non-significant", "Significant"),
       col = c("grey60", "blue"), pch = 16, bty = "n", cex = 0.9)
dev.off()

print("volcano")
vo <- rd
vo$nlp <- -log10(vo$padj_plot)
vo$fc <- pmax(pmin(vo$log2FoldChange, 6), -6)
vo$category <- factor(vo$category, levels = c("Upregulated", "Downregulated", "Not significant"))

u <- vo[which(vo$padj < 0.05 & vo$log2FoldChange >= 1), ]
u <- u[order(u$padj, -u$log2FoldChange), ]
u <- head(u, 12)

dn <- vo[which(vo$padj < 0.05 & vo$log2FoldChange <= -1), ]
dn <- dn[order(dn$padj, dn$log2FoldChange), ]
dn <- head(dn, 12)

lab <- rbind(u, dn)
lab <- lab[!duplicated(lab$gene_id), ]

p2 <- ggplot(vo, aes(x = fc, y = nlp)) +
  geom_point(aes(colour = category), alpha = 0.82, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.5, colour = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5, colour = "grey40") +
  geom_text_repel(
    data = lab,
    aes(label = display_name),
    size = 3.1,
    box.padding = 0.45,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.color = "grey55",
    max.overlaps = Inf,
    force = 1.2,
    seed = 123
  ) +
  scale_colour_manual(values = rc, name = "Category") +
  coord_cartesian(xlim = c(-6, 6)) +
  labs(
    title = "Volcano plot: PCOS vs Control",
    x = "Log2 fold change",
    y = "-Log10 adjusted p-value"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(out, "volcano_plot.pdf"), p2, width = 8.2, height = 6.2, device = "pdf")

print("heatmaps")

mk <- function(nn, fn, tt) {
  if (is.null(nn)) {
    tp <- rf
    tp$k1 <- ifelse(tp$category == "Upregulated", 1, 2)
    tp <- tp[order(tp$k1, tp$padj, -abs(tp$log2FoldChange)), ]
  } else {
    tp <- rf[order(rf$padj, -rf$log2FoldChange), ]
    tp <- head(tp, nn)
  }

  ids <- tp$gene_id[tp$gene_id %in% rownames(assay(v))]
  labs <- tp$display_name[match(ids, tp$gene_id)]
  labs <- ifelse(is.na(labs) | labs == "", ids, labs)
  labs <- make.unique(labs)

  m <- assay(v)[ids, so, drop = FALSE]
  mz <- t(scale(t(m)))
  rownames(mz) <- labs

  ma <- NULL
  if (is.null(nn)) {
    t40 <- rf[order(rf$padj, -rf$log2FoldChange), ]
    t40 <- head(t40, 40)
    at <- which(ids %in% t40$gene_id)
    ml <- labs[at]
    if (length(at) > 0) {
      ma <- rowAnnotation(
        mark = anno_mark(
          at = at,
          labels = ml,
          which = "row",
          side = "right",
          labels_gp = gpar(fontsize = 7, fontface = "italic"),
          lines_gp = gpar(col = "black", lwd = 0.6),
          link_width = unit(3, "mm"),
          padding = unit(1.2, "mm"),
          extend = unit(1.2, "cm")
        ),
        width = max_text_width(ml, gp = gpar(fontsize = 7, fontface = "italic")) + unit(6, "mm")
      )
    }
  }

  grp <- factor(ifelse(cd[so, "condition"] == "control", "Control", "PCOS"),
                levels = c("Control", "PCOS"))

  ca <- HeatmapAnnotation(
    Group = grp,
    col = list(Group = gc),
    annotation_name_side = "left",
    annotation_legend_param = list(Group = list(title = "Group"))
  )

  cf <- colorRamp2(c(-2, 0, 2), c("#4575B4", "#F7F7F7", "#D73027"))

  if (nrow(mz) <= 50) {
    fs <- 8.2
  } else if (nrow(mz) <= 100) {
    fs <- 7.2
  } else {
    fs <- 5.5
  }

  if (is.null(nn)) {
    ct <- paste0(tt, " (Row z-score)")
  } else {
    ct <- tt
  }

  ht <- Heatmap(
    mz,
    name = "Row z-score",
    col = cf,
    top_annotation = ca,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_order = so,
    show_row_names = !is.null(nn),
    row_names_gp = gpar(fontsize = fs, fontface = "italic"),
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    column_title = ct,
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 0.5),
    heatmap_legend_param = list(title = "Row z-score")
  )

  ng <- nrow(mz)
  if (ng <= 50) {
    hh <- 2600
  } else if (ng <= 100) {
    hh <- 3600
  } else {
    hh <- min(6500, max(3200, 18 * ng))
  }

  if (!is.null(ma)) {
    obj2 <- ht + ma
  } else {
    obj2 <- ht
  }

  if (is.null(nn) && ng > 180) {
    pdf(file.path(out, fn), width = 9, height = max(8, min(14, 0.045 * ng)))
  } else {
    pdf(file.path(out, fn), width = 9, height = hh / 300)
  }
  draw(obj2, merge_legend = TRUE)
  dev.off()
}

mk(50, "heatmap_top50_genes.pdf", "Top 50 DEGs heatmap: PCOS vs Control")
mk(100, "heatmap_top100_genes.pdf", "Top 100 DEGs heatmap: PCOS vs Control")
mk(NULL, "heatmap_all_significant_genes.pdf", "All significant DEGs heatmap: PCOS vs Control")

print("expression plots")

up <- rf[which(rf$log2FoldChange > 1), ]
up <- up[order(up$padj, -up$log2FoldChange), ]
up <- head(up, 2)

dw <- rf[which(rf$log2FoldChange < -1), ]
dw <- dw[order(dw$padj, dw$log2FoldChange), ]
dw <- head(dw, 2)

pt <- rbind(up, dw)
pt <- pt[, c("gene_id", "display_name", "category", "log2FoldChange", "padj")]
rownames(pt) <- NULL

write.csv(pt, file.path(out, "top4_genes_for_expression_plots.csv"), row.names = FALSE, quote = FALSE)

getdf <- function(gid) {
  data.frame(
    sample = so,
    expr = as.numeric(assay(v)[gid, so]),
    Group = factor(ifelse(cd[so, "condition"] == "control", "Control", "PCOS"),
                   levels = c("Control", "PCOS"))
  )
}

bx <- function(gid, gn) {
  ed <- getdf(gid)
  ggplot(ed, aes(x = Group, y = expr, fill = Group)) +
    geom_boxplot(width = 0.58, outlier.shape = NA, colour = "grey25", linewidth = 0.2) +
    geom_jitter(aes(colour = Group), width = 0.09, size = 2.3, alpha = 0.9, show.legend = FALSE) +
    scale_fill_manual(values = bf, name = "Group") +
    scale_colour_manual(values = dc) +
    labs(x = "Group", y = "Normalized expression (VST)") +
    ggtitle(bquote(italic(.(gn)))) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.title = element_text(face = "bold"),
      axis.line = element_line(linewidth = 0.2, colour = "black"),
      axis.ticks = element_line(linewidth = 0.2, colour = "black"),
      legend.title = element_text(face = "bold"),
      legend.position = "none"
    )
}

vl <- function(gid, gn) {
  ed <- getdf(gid)

  st <- data.frame()
  for (g in c("Control", "PCOS")) {
    y <- ed$expr[ed$Group == g]
    q1 <- as.numeric(quantile(y, 0.25, na.rm = TRUE))
    q3 <- as.numeric(quantile(y, 0.75, na.rm = TRUE))
    ii <- IQR(y, na.rm = TRUE)
    one <- data.frame(
      Group = g,
      q1 = q1,
      med = median(y, na.rm = TRUE),
      q3 = q3,
      ymin = max(min(y, na.rm = TRUE), q1 - 1.5 * ii),
      ymax = min(max(y, na.rm = TRUE), q3 + 1.5 * ii)
    )
    st <- rbind(st, one)
  }
  st$Group <- factor(st$Group, levels = c("Control", "PCOS"))

  ggplot(ed, aes(x = Group, y = expr, fill = Group)) +
    geom_violin(
      trim = FALSE,
      colour = "grey28",
      linewidth = 0.2,
      alpha = 0.92,
      bw = "nrd0",
      adjust = 1.5,
      scale = "width",
      width = 0.8
    ) +
    geom_crossbar(
      data = st,
      aes(x = Group, y = med, ymin = q1, ymax = q3),
      width = 0.12,
      fill = "white",
      colour = "grey30",
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_segment(
      data = st,
      aes(x = Group, xend = Group, y = ymin, yend = q1),
      colour = "grey30",
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_segment(
      data = st,
      aes(x = Group, xend = Group, y = q3, yend = ymax),
      colour = "grey30",
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_errorbar(
      data = st,
      aes(x = Group, ymin = ymin, ymax = ymin),
      width = 0.072,
      colour = "grey30",
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_errorbar(
      data = st,
      aes(x = Group, ymin = ymax, ymax = ymax),
      width = 0.072,
      colour = "grey30",
      linewidth = 0.25,
      inherit.aes = FALSE
    ) +
    geom_jitter(aes(colour = Group), width = 0.07, size = 2.0, alpha = 0.80, show.legend = FALSE) +
    scale_fill_manual(values = bf, name = "Group") +
    scale_colour_manual(values = dc) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    labs(x = "Group", y = "Normalized expression (VST)") +
    ggtitle(bquote(italic(.(gn)))) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold.italic", hjust = 0.5, size = 14),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black"),
      axis.line = element_line(linewidth = 0.2, colour = "black"),
      axis.ticks = element_line(linewidth = 0.2, colour = "black"),
      legend.title = element_text(face = "bold"),
      legend.position = "none"
    )
}

bl <- list()
vlist <- list()
for (i in seq_len(nrow(pt))) {
  bl[[i]] <- bx(pt$gene_id[i], pt$display_name[i])
  vlist[[i]] <- vl(pt$gene_id[i], pt$display_name[i])
}

big <- wrap_plots(bl, ncol = 4) / wrap_plots(vlist, ncol = 4)

ggsave(file.path(out, "expression_plots_single_page.pdf"), big,
       width = 16, height = 8.8, device = "pdf")
