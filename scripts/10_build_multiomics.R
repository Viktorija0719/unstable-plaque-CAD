#!/usr/bin/env Rscript
# Build miRNA + clinical blocks (samples x features) for DIABLO.

suppressPackageStartupMessages(library(caret))

clinical_continuous <- c(
  "PRS", "Age", "Weight", "Height", "BMI", "Pack_years", "WBC", "RBC", "HGB", "HCT", "PLT",
  "NE_abs", "LY_abs", "MO_abs", "Eo_Abs", "Total_cholesterol", "LDL", "HDL", "TG",
  "Creatinine", "ALAT", "ASAT", "Glucose", "HbA1c", "LAD_stenosis", "LCX_stenosis", "RCA_stenosis",
  "Target_fibrotic", "Target_lipidic", "Target_necrotic", "Target_Calcific", "Plaque_necrolipidic_tissue",
  "Dist_fibrotic", "Dist_lipidic", "Dist_necrotic", "Dist_calcific"
)
clinical_binary <- c("Sex", "Smoking_1", "Smoking_2", "Positive_family_history",
                     "Art_hipert", "Congestive_heart_failure", "Previous_PCI", "Previous_MI")

drop_nzv <- function(x) {
  nzv <- nearZeroVar(x)
  if (length(nzv) > 0) x[, -nzv, drop = FALSE] else x
}

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  if (length(argv) != 4) stop("Usage: Rscript 10_build_multiomics.R <mirna.csv> <clinical.csv> <status.csv> <output.rds>")

  mirna <- read.csv(argv[1], row.names = 1, check.names = FALSE)
  clinical <- read.csv(argv[2], check.names = FALSE)
  status <- read.csv(argv[3], check.names = FALSE, fileEncoding = "UTF-8-BOM")
  samples <- status$sample

  clinical <- clinical[match(samples, clinical$sample), , drop = FALSE]
  rownames(clinical) <- samples

  multiomics <- list(data = list(
    mirna = as.matrix(t(mirna[, samples])),
    clinical_cont = as.matrix(drop_nzv(clinical[, intersect(clinical_continuous, names(clinical))])),
    clinical_binary = as.matrix(drop_nzv(clinical[, intersect(clinical_binary, names(clinical))])),
    status = as.factor(status$status)
  ))
  saveRDS(multiomics, argv[4])
}

main()
