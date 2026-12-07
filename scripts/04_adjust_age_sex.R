#!/usr/bin/env Rscript
# Regress covariates (default Age + Sex) out of normalized miRNA expression.

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  if (!length(argv) %in% 3:4) stop("Usage: Rscript 04_adjust_age_sex.R <tmm.csv> <clinical.csv> <output.csv> [covariates, e.g. Age+Sex]")
  covariates <- if (length(argv) == 4) argv[4] else "Age+Sex"

  mirna <- read.csv(argv[1], row.names = 1, check.names = FALSE)
  meta <- read.csv(argv[2], check.names = FALSE)
  meta <- meta[, names(meta) != "", drop = FALSE]

  samples <- intersect(colnames(mirna), meta$sample)
  mirna <- mirna[, samples]
  meta <- meta[match(samples, meta$sample), ]
  meta$Sex <- factor(meta$Sex)

  f <- as.formula(paste(".y ~", covariates))
  adj <- t(apply(t(mirna), 2, function(y) residuals(lm(f, data = cbind(meta, .y = y)))))
  dimnames(adj) <- dimnames(mirna)

  write.csv(adj, argv[3])
}

main()
