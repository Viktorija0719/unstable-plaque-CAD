#!/usr/bin/env Rscript
# TMM normalization, log2(CPM + 1).

suppressPackageStartupMessages(library(edgeR))

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  if (length(argv) != 2) stop("Usage: Rscript 03_normalize_tmm.R <kept_counts.txt> <output.csv>")

  counts <- read.delim(argv[1], row.names = 1, check.names = FALSE)
  dge <- calcNormFactors(DGEList(counts = counts), method = "TMM")
  out <- data.frame(mirna = rownames(counts), log2(cpm(dge) + 1), check.names = FALSE)

  write.csv(out, argv[2], row.names = FALSE, quote = FALSE)
}

main()
