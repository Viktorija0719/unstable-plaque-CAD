#!/usr/bin/env Rscript
# Volcano plots: Figure 2 (all patients; A FDR, B nominal p) and Figure 3 (four-group model; A early, B late).

suppressPackageStartupMessages({
  library(EnhancedVolcano)
  library(ggplot2)
  library(patchwork)
})

volcano <- function(res, title, y = "FDR_BH", ylab = "-Log10 Adjusted P-value") {
  res$ID <- sub("^hsa-", "", res$miRNA)
  lab <- ifelse(res[[y]] < 0.05 & abs(res$log2FC) > 1, res$ID, "")
  EnhancedVolcano(res,
                  lab = lab,
                  x = "log2FC",
                  y = y,
                  xlim = c(-1, 1) * ceiling(max(abs(res$log2FC)) + 0.5),
                  ylim = c(0, max(1.5, ceiling(max(-log10(res[[y]])) + 0.5))),
                  title = title,
                  subtitle = NULL,
                  caption = NULL,
                  xlab = "Log2 Fold Change",
                  ylab = ylab,
                  pCutoff = 0.05,
                  FCcutoff = 1,
                  pointSize = 2.5,
                  labSize = 3.5,
                  drawConnectors = TRUE,
                  max.overlaps = 30) +
    theme_minimal() +
    theme(plot.title = element_text(size = 16, face = "bold"),
          axis.title = element_text(size = 12),
          legend.position = "none")
}

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  if (length(argv) != 3) stop("Usage: Rscript 09_volcano_plots.R <DE_dir> <figure2.png> <figure3.png>")
  model <- "age_sex_adjusted"

  s <- read.csv(file.path(argv[1], "DE_strata.csv"))
  all <- s[s$cohort == "all" & s$model == model, ]
  fig2 <- volcano(all, "A") + volcano(all, "B", "p", "-Log10 P-value")
  ggsave(argv[2], fig2, width = 12, height = 5.5, dpi = 300, bg = "white")

  f <- read.csv(file.path(argv[1], "DE_fourgroup.csv"))
  f <- f[f$model == model, ]
  fig3 <- volcano(f[f$cohort == "early", ], "A") + volcano(f[f$cohort == "late", ], "B")
  ggsave(argv[3], fig3, width = 12, height = 5.5, dpi = 300, bg = "white")
}

main()
