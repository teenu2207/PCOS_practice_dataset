suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(ggrepel)
  library(grid)
  library(patchwork)
  library(paletteer)
})

outdir <- "../results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

input_obj    <- readRDS("../R_objects/input_data.rds")
gene_annot   <- readRDS("../R_objects/gene_annot.rds")
dds          <- readRDS("../R_objects/dds.rds")
vsd          <- readRDS("../R_objects/vsd.rds")
res          <- readRDS("../R_objects/res.rds")
res_df       <- readRDS("../R_objects/res_df.rds")
res_filtered <- readRDS("../R_objects/res_filtered.rds")

coldata <- input_obj$coldata
sample_order <- input_obj$sample_order

label_control <- "Control"
label_test <- "PCOS"
label_group <- "Group"
label_x_fc <- "Log2 fold change"
label_y_padj <- "-Log10 adjusted p-value"

col_control <- "#4C78A8"
col_test <- "#E45756"
group_colors <- c(Control = col_control, PCOS = col_test)
reg_colors <- c(
  Upregulated = "#D84B6A",
  Downregulated = "#4F83C2",
  `Not significant` = "#BDBDBD"
)

sunsetdark_30 <- as.character(paletteer_c("grDevices::SunsetDark", 30))

up_box_fill <- c(Control = "#D84B6A", PCOS = "#4F83C2")
up_dot_cols <- c(Control = "#1C1C1C", PCOS = "#1C1C1C")
down_box_fill <- c(Control = "#D84B6A", PCOS = "#4F83C2")
down_dot_cols <- c(Control = "#1C1C1C", PCOS = "#1C1C1C")
up_violin_fill <- c(Control = "#D84B6A", PCOS = "#4F83C2")
down_violin_fill <- c(Control = "#D84B6A", PCOS = "#4F83C2")

message("Saving dispersion plot...")
pdf(file.path(outdir, "dispersion_plot.pdf"), width = 8, height = 6)
plotDispEsts(dds, main = "Gene-wise Dispersion Estimates", cex = 0.4)
dev.off()

message("Saving PCA plot...")
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pca_data$name <- factor(rownames(pca_data), levels = sample_order)
pca_data <- pca_data[match(sample_order, pca_data$name), , drop = FALSE]
pca_data$condition_label <- ifelse(pca_data$condition == "control", label_control, label_test)
pca_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, colour = condition_label)) +
  geom_point(size = 4.2, alpha = 0.95) +
  ggrepel::geom_text_repel(
    aes(label = name),
    size = 4,
    show.legend = FALSE,
    box.padding = 0.7,
    point.padding = 0.55,
    force = 2.5,
    force_pull = 0.8,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.color = "grey55",
    seed = 123
  ) +
  scale_colour_manual(values = group_colors, name = label_group) +
  labs(
    title = paste0("PCA: ", label_test, " vs ", label_control),
    x = paste0("PC1: ", pca_var[1], "% variance"),
    y = paste0("PC2: ", pca_var[2], "% variance")
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave(file.path(outdir, "pca_plot.pdf"), pca_plot, width = 8, height = 6, device = "pdf")

message("Saving MA plot...")
pdf(file.path(outdir, "ma_plot.pdf"), width = 8, height = 6)
plotMA(res, ylim = c(-5, 5), alpha = 0.05, main = paste("MA Plot:", label_test, "vs", label_control), colNonSig="grey60", colSig = "blue")

legend( "topright", legend = c("Non-significant", "Significant"), col = c("grey60", "blue"), pch = 16, bty = "n" , cex = 0.9)
dev.off()

message("Saving volcano plot...")
volc <- res_df %>%
  mutate(
    neg_log10_padj = -log10(padj_plot),
    log2FC_clamp = pmax(pmin(log2FoldChange, 6), -6),
    category = factor(category, levels = c("Upregulated", "Downregulated", "Not significant"))
  )

up_label_df <- volc %>%
  filter(!is.na(padj), padj < 0.05, log2FoldChange >= 1) %>%
  arrange(padj, desc(log2FoldChange)) %>%
  slice_head(n = 12)

down_label_df <- volc %>%
  filter(!is.na(padj), padj < 0.05, log2FoldChange <= -1) %>%
  arrange(padj, log2FoldChange) %>%
  slice_head(n = 12)

label_df <- bind_rows(up_label_df, down_label_df) %>%
  distinct(gene_id, .keep_all = TRUE)

volcano_plot <- ggplot(volc, aes(x = log2FC_clamp, y = neg_log10_padj)) +
  geom_point(aes(colour = category), alpha = 0.82, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.5, colour = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.5, colour = "grey40") +
  geom_text_repel(
    data = label_df,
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
  scale_colour_manual(values = reg_colors, name = "Category") +
  coord_cartesian(xlim = c(-6, 6)) +
  labs(
    title = paste0("Volcano plot: ", label_test, " vs ", label_control),
    x = label_x_fc,
    y = label_y_padj
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(outdir, "volcano_plot.pdf"), volcano_plot, width = 8.2, height = 6.2, device = "pdf")

message("Saving top 50, top 100, and all-significant heatmaps...")

make_named_unique <- function(x, fallback) {
  x2 <- ifelse(is.na(x) | x == "", fallback, x)
  make.unique(x2)
}

plot_top_heatmap <- function(top_n = NULL, outfile, title_prefix) {
  if (is.null(top_n)) {
    top_df <- res_filtered %>%
      mutate(sort_order = ifelse(category == "Upregulated", 1L, 2L)) %>%
      arrange(sort_order, padj, desc(abs(log2FoldChange))) %>%
      select(-sort_order)
  } else {
    top_df <- res_filtered %>%
      arrange(padj, desc(log2FoldChange)) %>%
      slice_head(n = top_n)
  }

  gene_ids <- top_df$gene_id[top_df$gene_id %in% rownames(assay(vsd))]
  gene_labels <- top_df$display_name[match(gene_ids, top_df$gene_id)]
  gene_labels <- make_named_unique(gene_labels, gene_ids)

  mat <- assay(vsd)[gene_ids, sample_order, drop = FALSE]
  mat_z <- t(scale(t(mat)))
  rownames(mat_z) <- gene_labels

  if (is.null(top_n)) {
    top40_df <- res_filtered %>%
      arrange(padj, desc(log2FoldChange)) %>%
      slice_head(n = 40)

    mark_at <- which(gene_ids %in% top40_df$gene_id)
    mark_labels <- gene_labels[match(top40_df$gene_id, gene_ids)]
    mark_labels <- make_named_unique(mark_labels, top40_df$gene_id)

    mark_ann <- rowAnnotation(
      mark = anno_mark(
        at = mark_at,
        labels = mark_labels,
        which = "row",
        side = "right",
        labels_gp = gpar(fontsize = 7, fontface = "italic"),
        lines_gp = gpar(col = "black", lwd = 0.6),
        link_width = unit(3, "mm"),
        padding = unit(1.2, "mm"),
        extend = unit(1.2, "cm")
      ),
      width = max_text_width(mark_labels, gp = gpar(fontsize = 7, fontface = "italic")) + unit(6, "mm")
    )
  } else {
    mark_ann <- NULL
  }

  col_ann <- HeatmapAnnotation(
    Group = factor(
      ifelse(coldata[sample_order, "condition"] == "control", label_control, label_test),
      levels = c(label_control, label_test)
    ),
    col = list(Group = group_colors),
    annotation_name_side = "left",
    annotation_legend_param = list(Group = list(title = label_group))
  )

  row_ann <- NULL

  col_fun <- colorRamp2(c(-2, 0, 2), c("#4575B4", "#F7F7F7", "#D73027"))

  ht <- Heatmap(
    mat_z,
    name = "Row z-score",
    col = col_fun,
    top_annotation = col_ann,
    right_annotation = row_ann,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_order = sample_order,
    show_row_names = !is.null(top_n),
    row_names_gp = gpar(
      fontsize = if (nrow(mat_z) <= 50) 8.2 else if (nrow(mat_z) <= 100) 7.2 else 5.5,
      fontface = "italic"
    ),
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    column_title = if (is.null(top_n)) paste0(title_prefix, " (Row z-score)") else title_prefix,
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 0.5),
    heatmap_legend_param = list(title = "Row z-score")
  )

  n_genes <- nrow(mat_z)
  heat_height <- if (n_genes <= 50) {
    2600
  } else if (n_genes <= 100) {
    3600
  } else {
    min(6500, max(3200, 18 * n_genes))
  }

  if (is.null(top_n) && n_genes > 180) {
    pdf(file.path(outdir, sub("\\.png$", ".pdf", outfile)), width = 9, height = max(8, min(14, 0.045 * n_genes)))
    draw(if (is.null(top_n) && !is.null(mark_ann)) ht + mark_ann else ht, merge_legend = TRUE)
    dev.off()
  } else {
    pdf(file.path(outdir, outfile), width = 9, height = heat_height / 300)
    draw(if (is.null(top_n) && !is.null(mark_ann)) ht + mark_ann else ht, merge_legend = TRUE)
    dev.off()
  }
}

plot_top_heatmap(
  top_n = 50,
  outfile = "heatmap_top50_genes.pdf",
  title_prefix = paste0("Top 50 DEGs heatmap: ", label_test, " vs ", label_control)
)

plot_top_heatmap(
  top_n = 100,
  outfile = "heatmap_top100_genes.pdf",
  title_prefix = paste0("Top 100 DEGs heatmap: ", label_test, " vs ", label_control)
)

plot_top_heatmap(
  top_n = NULL,
  outfile = "heatmap_all_significant_genes.pdf",
  title_prefix = paste0("All significant DEGs heatmap: ", label_test, " vs ", label_control)
)

message("Saving box and violin plots for top DEGs...")

up_df <- res_filtered %>%
  filter(log2FoldChange > 1) %>%
  arrange(padj, desc(log2FoldChange)) %>%
  slice_head(n = 2)

down_df <- res_filtered %>%
  filter(log2FoldChange < -1) %>%
  arrange(padj, log2FoldChange) %>%
  slice_head(n = 2)

plot_gene_expression <- function(gene_row, plot_type = c("box", "violin"), save_single = TRUE) {
  plot_type <- match.arg(plot_type)
  gene_id <- gene_row$gene_id[[1]]
  gene_name <- gene_row$display_name[[1]]
  category <- gene_row$category[[1]]

  expr_df <- data.frame(
    sample = sample_order,
    vst_expression = as.numeric(assay(vsd)[gene_id, sample_order]),
    Group = factor(
      ifelse(coldata[sample_order, "condition"] == "control", label_control, label_test),
      levels = c(label_control, label_test)
    )
  )

  if (category == "Upregulated") {
    box_fill <- up_box_fill
    dot_cols <- up_dot_cols
    violin_fill <- up_violin_fill
    stem <- paste0("up_", make.names(gene_name))
  } else {
    box_fill <- down_box_fill
    dot_cols <- down_dot_cols
    violin_fill <- down_violin_fill
    stem <- paste0("down_", make.names(gene_name))
  }

  if (plot_type == "box") {
    p <- ggplot(expr_df, aes(x = Group, y = vst_expression, fill = Group)) +
      geom_boxplot(width = 0.58, outlier.shape = NA, colour = "grey25", linewidth = 0.2) +
      geom_jitter(aes(colour = Group), width = 0.09, size = 2.3, alpha = 0.9, show.legend = FALSE) +
      scale_fill_manual(values = box_fill, name = label_group) +
      scale_colour_manual(values = dot_cols) +
      labs(title = NULL, x = label_group, y = "Normalized expression (VST)") +
      ggtitle(bquote(italic(.(gene_name)))) +
      theme_classic(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 0.2, colour = "black"),
        axis.ticks = element_line(linewidth = 0.2, colour = "black"),
        legend.title = element_text(face = "bold"),
        legend.position = "none"
      )

    if (!save_single) {
      ggsave(file.path(outdir, paste0("boxplot_", stem, ".png")), p, width = 4.2, height = 4.6, dpi = 300)
    }
    return(p)
  }

  if (plot_type == "violin") {
    violin_body_width <- 0.8
    whisker_width <- 0.12
    plot_width_in <- 4.2
    plot_height_in <- 4.6

    violin_stats <- expr_df %>%
      group_by(Group) %>%
      summarise(
        q1 = quantile(vst_expression, 0.25, na.rm = TRUE),
        median = median(vst_expression, na.rm = TRUE),
        q3 = quantile(vst_expression, 0.75, na.rm = TRUE),
        iqr = IQR(vst_expression, na.rm = TRUE),
        ymin = max(min(vst_expression, na.rm = TRUE), q1 - 1.5 * iqr),
        ymax = min(max(vst_expression, na.rm = TRUE), q3 + 1.5 * iqr),
        .groups = "drop"
      )

    p <- ggplot(expr_df, aes(x = Group, y = vst_expression, fill = Group)) +
      geom_violin(
        trim = FALSE,
        colour = "grey28",
        linewidth = 0.2,
        alpha = 0.92,
        bw = "nrd0",
        adjust = 1.5,
        scale = "width",
        width = violin_body_width
      ) +
      geom_crossbar(
        data = violin_stats,
        aes(x = Group, y = median, ymin = q1, ymax = q3),
        width = whisker_width,
        fill = "white",
        colour = "grey30",
        linewidth = 0.25,
        inherit.aes = FALSE
      ) +
      geom_segment(
        data = violin_stats,
        aes(x = Group, xend = Group, y = ymin, yend = q1),
        colour = "grey30",
        linewidth = 0.25,
        inherit.aes = FALSE
      ) +
      geom_segment(
        data = violin_stats,
        aes(x = Group, xend = Group, y = q3, yend = ymax),
        colour = "grey30",
        linewidth = 0.25,
        inherit.aes = FALSE
      ) +
      geom_errorbar(
        data = violin_stats,
        aes(x = Group, ymin = ymin, ymax = ymin),
        width = whisker_width * 0.6,
        colour = "grey30",
        linewidth = 0.25,
        inherit.aes = FALSE
      ) +
      geom_errorbar(
        data = violin_stats,
        aes(x = Group, ymin = ymax, ymax = ymax),
        width = whisker_width * 0.6,
        colour = "grey30",
        linewidth = 0.25,
        inherit.aes = FALSE
      ) +
      geom_jitter(
        aes(colour = Group),
        width = 0.07,
        size = 2.0,
        alpha = 0.80,
        show.legend = FALSE
      ) +
      scale_fill_manual(values = violin_fill, name = label_group) +
      scale_colour_manual(values = c(Control = "#1C1C1C", PCOS = "#1C1C1C")) +
      scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
      labs(title = NULL, x = label_group, y = "Normalized expression (VST)") +
      ggtitle(bquote(italic(.(gene_name)))) +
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

    if (!save_single) {
      ggsave(file.path(outdir, paste0("violinplot_", stem, ".png")), p, width = plot_width_in, height = plot_height_in, dpi = 300)
    }
    return(p)
  }
}

plot_targets <- bind_rows(up_df, down_df) %>%
  select(gene_id, display_name, category, log2FoldChange, padj)

write.csv(plot_targets, file.path(outdir, "top4_genes_for_expression_plots.csv"), row.names = FALSE, quote = FALSE)

box_plot_list <- vector("list", nrow(plot_targets))
violin_plot_list <- vector("list", nrow(plot_targets))

for (i in seq_len(nrow(plot_targets))) {
  box_plot_list[[i]] <- plot_gene_expression(plot_targets[i, , drop = FALSE], "box", save_single = TRUE)
  violin_plot_list[[i]] <- plot_gene_expression(plot_targets[i, , drop = FALSE], "violin", save_single = TRUE)
}

combined_expression_plot <- wrap_plots(box_plot_list, ncol = 4) /
  wrap_plots(violin_plot_list, ncol = 4)

ggsave(
  file.path(outdir, "expression_plots_single_page.pdf"),
  combined_expression_plot,
  width = 16,
  height = 8.8,
  device = "pdf"
)