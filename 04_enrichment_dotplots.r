suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)

reactome_up_file   <- args[1]
reactome_down_file <- args[2]
msigdb_up_file     <- args[3]
msigdb_down_file   <- args[4]
go_up_file         <- args[5]
go_down_file       <- args[6]

dir.create("../results", showWarnings = FALSE, recursive = TRUE)

read_enrichment_table <- function(path, source_name, direction_name) {
  if (is.na(path) || path == "" || !file.exists(path)) {
    stop(paste0(source_name, " ", direction_name, " file not found: ", path))
  }

  if (grepl("[.]xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Package readxl is required to read Excel files.")
    }
    df <- as.data.frame(readxl::read_excel(path), check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  }

  names(df) <- trimws(names(df))
  lower_names <- tolower(names(df))

  term_candidates <- c("term", "description", "pathway", "name")
  pval_candidates <- c("pvalue", "p.value", "p_value", "p-value", "pval")
  overlap_candidates <- c("overlap", "count", "gene_count", "gene count")

  pick_col <- function(candidates) {
    idx <- match(candidates, lower_names)
    idx <- idx[!is.na(idx)]
    if (length(idx) == 0) return(NA_integer_)
    idx[1]
  }

  term_idx <- pick_col(term_candidates)
  pval_idx <- pick_col(pval_candidates)
  overlap_idx <- pick_col(overlap_candidates)

  if (is.na(term_idx) || is.na(pval_idx) || is.na(overlap_idx)) {
    stop(paste0(source_name, " ", direction_name,
                " file must contain columns for term, pvalue, and overlap. Found: ",
                paste(names(df), collapse = ", ")))
  }

  df %>%
    transmute(
      term = .data[[names(df)[term_idx]]],
      pvalue = suppressWarnings(as.numeric(.data[[names(df)[pval_idx]]])),
      overlap_raw = .data[[names(df)[overlap_idx]]]
    ) %>%
    mutate(
      overlap = suppressWarnings(as.numeric(gsub("^.*/", "", as.character(overlap_raw)))),
      overlap = ifelse(is.na(overlap), suppressWarnings(as.numeric(as.character(overlap_raw))), overlap),
      category = direction_name,
      source = source_name
    ) %>%
    filter(!is.na(term), term != "", !is.na(pvalue), pvalue < 0.05, !is.na(overlap))
}

plot_enrichment_dot <- function(df, title_text) {
  plot_df <- df %>%
    filter(!is.na(category), category %in% c("Upregulated", "Downregulated")) %>%
    mutate(category = factor(category, levels = c("Upregulated", "Downregulated"))) %>%
    group_by(category) %>%
    arrange(pvalue, desc(overlap), .by_group = TRUE) %>%
    slice_head(n = 15) %>%
    ungroup()

  plot_df <- plot_df %>%
    mutate(term_wrapped = vapply(term, function(x) paste(strwrap(as.character(x), width = 34), collapse = "\n"), character(1)))

  ordered_terms <- c(
    rev(unique(plot_df$term_wrapped[plot_df$category == "Upregulated"])),
    rev(unique(plot_df$term_wrapped[plot_df$category == "Downregulated"]))
  )

  ordered_terms <- ordered_terms[!is.na(ordered_terms) & ordered_terms != ""]
  plot_df$term_wrapped <- factor(plot_df$term_wrapped, levels = unique(ordered_terms))

  ggplot(plot_df, aes(x = category, y = term_wrapped)) +
    geom_point(aes(size = overlap, colour = -log10(pvalue)), alpha = 0.9) +
    scale_size_continuous(range = c(2.5, 10), name = "Number of Genes") +
    scale_colour_gradient(low = "#6BAED6", high = "#CB181D", name = "-log10(p-value)") +
    labs(title = title_text, x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      axis.text.x = element_text(face = "bold", size = 11, colour = "black"),
      axis.text.y = element_text(face = "bold", size = 9, colour = "black"),
      axis.title = element_text(face = "bold"),
      panel.grid = element_blank(),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(face = "bold", colour = "black")
    )
}

reactome_up_df <- read_enrichment_table(reactome_up_file, "Reactome", "Upregulated")
reactome_down_df <- read_enrichment_table(reactome_down_file, "Reactome", "Downregulated")
msigdb_up_df <- read_enrichment_table(msigdb_up_file, "MSigDB", "Upregulated")
msigdb_down_df <- read_enrichment_table(msigdb_down_file, "MSigDB", "Downregulated")
go_up_df <- read_enrichment_table(go_up_file, "GO", "Upregulated")
go_down_df <- read_enrichment_table(go_down_file, "GO", "Downregulated")

reactome_plot <- plot_enrichment_dot(bind_rows(reactome_up_df, reactome_down_df), "Reactome Pathways")
msigdb_plot <- plot_enrichment_dot(bind_rows(msigdb_up_df, msigdb_down_df), "MSigDB Hallmark Pathways")
go_plot <- plot_enrichment_dot(bind_rows(go_up_df, go_down_df), "GO Biological Process")

ggsave("../results/reactome_dotplot.pdf", reactome_plot, width = 9, height = 10, device = "pdf")
ggsave("../results/msigdb_dotplot.pdf", msigdb_plot, width = 9, height = 10, device = "pdf")
ggsave("../results/go_dotplot.pdf", go_plot, width = 9, height = 10, device = "pdf")