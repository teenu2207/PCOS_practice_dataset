library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)

a1 <- args[1]
a2 <- args[2]
a3 <- args[3]
a4 <- args[4]
a5 <- args[5]
a6 <- args[6]

dir.create("../results", showWarnings = FALSE, recursive = TRUE)

rd <- function(p, src, dr) {
  if (is.na(p) || p == "" || !file.exists(p)) {
    stop(paste0(src, " ", dr, " file not found: ", p))
  }

  if (grepl("[.]xlsx?$", p, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("need readxl package for excel files")
    }
    df <- as.data.frame(readxl::read_excel(p))
  } else {
    df <- read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
  }

  names(df) <- trimws(names(df))
  ln <- tolower(names(df))

  c1 <- c("term", "description", "pathway", "name")
  c2 <- c("pvalue", "p.value", "p_value", "p-value", "pval")
  c3 <- c("overlap", "count", "gene_count", "gene count")

  i1 <- NA
  for (k in c1) {
    if (k %in% ln) {
      i1 <- match(k, ln)
      break
    }
  }

  i2 <- NA
  for (k in c2) {
    if (k %in% ln) {
      i2 <- match(k, ln)
      break
    }
  }

  i3 <- NA
  for (k in c3) {
    if (k %in% ln) {
      i3 <- match(k, ln)
      break
    }
  }

  if (is.na(i1) || is.na(i2) || is.na(i3)) {
    stop(paste0(src, " ", dr, " file must have term, pvalue and overlap columns. Found: ",
                paste(names(df), collapse = ", ")))
  }

  tm <- as.character(df[[i1]])
  pv <- suppressWarnings(as.numeric(df[[i2]]))
  ov <- suppressWarnings(as.numeric(sub("/.*$", "", as.character(df[[i3]]))))

  ok <- !is.na(tm) & tm != "" & !is.na(pv) & pv < 0.05 & !is.na(ov)

  data.frame(
    term = tm[ok],
    pvalue = pv[ok],
    overlap = ov[ok],
    category = dr,
    source = src,
    stringsAsFactors = FALSE
  )
}

pl <- function(df, tt) {
  df <- df[!is.na(df$category) & df$category %in% c("Upregulated", "Downregulated"), ]

  pd <- data.frame()
  for (cc in c("Upregulated", "Downregulated")) {
    s <- df[df$category == cc, ]
    s <- s[order(s$pvalue, -s$overlap), ]
    s <- head(s, 15)
    pd <- rbind(pd, s)
  }

  pd$category <- factor(pd$category, levels = c("Upregulated", "Downregulated"))

  pd$tw <- vapply(pd$term, function(x) paste(strwrap(as.character(x), width = 34), collapse = "\n"),
                  character(1))

  ot <- c(
    rev(unique(pd$tw[pd$category == "Upregulated"])),
    rev(unique(pd$tw[pd$category == "Downregulated"]))
  )
  ot <- ot[!is.na(ot) & ot != ""]
  pd$tw <- factor(pd$tw, levels = unique(ot))

  ggplot(pd, aes(x = category, y = tw)) +
    geom_point(aes(size = overlap, colour = -log10(pvalue)), alpha = 0.9) +
    scale_size_continuous(range = c(2.5, 10), name = "Number of Genes") +
    scale_colour_gradient(low = "#6BAED6", high = "#CB181D", name = "-log10(p-value)") +
    labs(title = tt, x = NULL, y = NULL) +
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

r1 <- rd(a1, "Reactome", "Upregulated")
r2 <- rd(a2, "Reactome", "Downregulated")
m1 <- rd(a3, "MSigDB", "Upregulated")
m2 <- rd(a4, "MSigDB", "Downregulated")
g1 <- rd(a5, "GO", "Upregulated")
g2 <- rd(a6, "GO", "Downregulated")

pr <- pl(rbind(r1, r2), "Reactome Pathways")
pm <- pl(rbind(m1, m2), "MSigDB Hallmark Pathways")
pg <- pl(rbind(g1, g2), "GO Biological Process")

ggsave("../results/reactome_dotplot.pdf", pr, width = 9, height = 10, device = "pdf")
ggsave("../results/msigdb_dotplot.pdf", pm, width = 9, height = 10, device = "pdf")
ggsave("../results/go_dotplot.pdf", pg, width = 9, height = 10, device = "pdf")
