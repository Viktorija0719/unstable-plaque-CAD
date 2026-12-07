#!/usr/bin/env Rscript
# miRNA vs clinical correlations: Kendall's tau (continuous), point-biserial (binary).
# BH correction within each method.

continuous_vars <- c(
  "PRS", "Age", "Weight", "Height", "BMI", "WBC", "RBC", "HGB", "HCT", "PLT",
  "NE_abs", "LY_abs", "MO_abs", "Eo_Abs", "Total_cholesterol", "LDL", "HDL", "TG",
  "Creatinine", "ALAT", "ASAT", "Glucose", "HbA1c", "LAD_stenosis", "LCX_stenosis", "RCA_stenosis",
  "Target_fibrotic", "Target_lipidic", "Target_necrotic", "Target_Calcific", "Plaque_necrolipidic_tissue"
)
binary_vars <- c("Sex", "Art_hipert", "Previous_PCI", "Previous_MI")

safe_cor <- function(x, y, method) {
  ok <- complete.cases(x, y)
  if (sum(ok) < 3) return(c(NA, NA))
  ct <- try(cor.test(x[ok], y[ok], method = method), silent = TRUE)
  if (inherits(ct, "try-error")) c(NA, NA) else c(unname(ct$estimate), ct$p.value)
}

run_block <- function(data, vars, mirnas, method, label) {
  res <- do.call(rbind, lapply(vars, function(v) {
    x <- data[[v]]
    if (method == "pearson") {
      lev <- sort(unique(na.omit(x)))
      if (length(lev) != 2) return(NULL)
      x <- as.integer(factor(x, levels = lev)) - 1L
    }
    r <- t(sapply(mirnas, function(m) safe_cor(as.numeric(x), data[[m]], method)))
    data.frame(Variable1 = v, Variable2 = mirnas, r = r[, 1], p.value = r[, 2])
  }))
  if (is.null(res)) return(NULL)
  if (method == "pearson") res <- res[!is.na(res$p.value), ]
  res$p.adjusted <- p.adjust(res$p.value, "BH")
  res$Method <- label
  res
}

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  if (length(argv) != 3) stop("Usage: Rscript 06_mirna_clinical_correlation.R <mirna.csv> <clinical.csv> <output.csv>")

  expr <- read.csv(argv[1], row.names = 1, check.names = FALSE)
  clin <- read.csv(argv[2], check.names = FALSE)
  clin <- clin[, names(clin) != "", drop = FALSE]

  expr <- as.data.frame(t(expr), check.names = FALSE)
  expr$sample <- rownames(expr)
  data <- merge(clin, expr, by = "sample")
  mirnas <- setdiff(names(expr), "sample")

  out <- rbind(
    run_block(data, intersect(continuous_vars, names(data)), mirnas, "kendall", "Kendall"),
    run_block(data, intersect(binary_vars, names(data)), mirnas, "pearson", "Point-Biserial")
  )
  names(out)[3] <- "Correlation Coefficient"
  write.csv(out, argv[3], row.names = FALSE)
}

main()
