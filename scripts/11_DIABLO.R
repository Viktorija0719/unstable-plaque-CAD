#!/usr/bin/env Rscript
# Two-block (miRNA + clinical) DIABLO in early- and late-onset CAD.
# Tuning (tune.block.splsda, 10-fold CV) -> final 2-component model (design 0.1)
# -> loadings / CIRCOS / network plots (Suppl. Figures 1-2)
# -> miRNA selection frequency across 200 stratified 80% subsamples.

source("scripts/utils.R")
suppressPackageStartupMessages(library(mixOmics))

N_SUBSAMPLES <- 200
CUTOFF <- 0.65
COHORTS <- c("early", "late")

LABELS <- c(
  WBC = "White blood cell count", LY_abs = "Lymphocyte count", NE_abs = "Neutrophil count",
  MO_abs = "Monocyte count", Eo_Abs = "Eosinophil count", RBC = "Red blood cell count",
  HGB = "Haemoglobin", HCT = "Haematocrit", PLT = "Platelet count",
  Total_cholesterol = "Total cholesterol", Target_fibrotic = "Fibrotic tissue",
  Target_lipidic = "Lipidic tissue", Target_necrotic = "Necrotic tissue", Target_Calcific = "Calcific tissue",
  Dist_fibrotic = "Distal fibrotic", Dist_lipidic = "Distal lipidic", Dist_necrotic = "Distal necrotic",
  Dist_calcific = "Distal calcific", Pack_years = "Pack years"
)

tune_model <- function(X, Y, design, tune_file) {
  if (file.exists(tune_file)) {
    env <- new.env()
    load(tune_file, envir = env)
    return(env$tune.model)
  }
  set.seed(42)
  tune.model <- tune.block.splsda(X = X, Y = Y, ncomp = 2, design = design,
                                  test.keepX = list(miRNA = c(5:9, seq(10, 20, 2), seq(25, 50, 5)),
                                                    Clinical = c(5:9, seq(10, 20, 2))),
                                  validation = "Mfold", folds = 10, nrepeat = 1, dist = "centroids.dist")
  save(tune.model, file = tune_file)
  tune.model
}

fit_cohort <- function(cohort, data_dir, tune_dir) {
  inp <- readRDS(file.path(data_dir, paste0("stability_", cohort, "_multiomics_inputed.rds")))$data
  X <- list(miRNA = inp$mirna, Clinical = inp$clinical_cont)
  X <- lapply(X, function(z) z[, is.finite(apply(z, 2, var, na.rm = TRUE)) & apply(z, 2, var, na.rm = TRUE) > 1e-12, drop = FALSE])
  Y <- factor(as.character(inp$status), levels = c("0", "1"), labels = c("Stable", "Unstable"))

  design <- matrix(0.1, 2, 2, dimnames = list(names(X), names(X)))
  diag(design) <- 0
  tune <- tune_model(X, Y, design, file.path(tune_dir, paste0("tune_", cohort, ".RData")))
  keepX <- lapply(tune$choice.keepX[c("miRNA", "Clinical")], function(z) z[1:2])

  fit <- block.splsda(X = X, Y = Y, ncomp = 2, keepX = keepX, design = design, scale = TRUE, max.iter = 1000)
  list(X = X, Y = Y, fit = fit)
}

selection_frequency <- function(m, cohort) {
  X <- m$X
  Y <- m$Y
  keepX <- lapply(m$fit$loadings[c("miRNA", "Clinical")], function(z) colSums(abs(z) > 1e-12))
  design <- m$fit$design[c("miRNA", "Clinical"), c("miRNA", "Clinical")]
  selected <- setNames(numeric(ncol(X$miRNA)), colnames(X$miRNA))
  nfit <- 0L
  for (r in seq_len(N_SUBSAMPLES)) {
    tr <- unlist(lapply(levels(Y), function(y) {
      ii <- which(Y == y)
      sample(ii, max(3L, floor(.8 * length(ii))), replace = FALSE)
    }))
    fit <- tryCatch({
      xr <- lapply(X, function(z) {
        z <- z[tr, , drop = FALSE]
        for (j in seq_len(ncol(z))) {
          if (all(!is.finite(z[, j]))) next
          z[!is.finite(z[, j]), j] <- median(z[is.finite(z[, j]), j])
        }
        v <- apply(z, 2, var)
        z[, is.finite(v) & v > 1e-12, drop = FALSE]
      })
      kx <- Map(function(k, z) pmin(k, ncol(z)), keepX, xr)
      block.splsda(X = xr, Y = Y[tr], ncomp = 2, keepX = kx, design = design, scale = TRUE, max.iter = 1000)
    }, error = function(e) NULL)
    if (is.null(fit)) next
    nfit <- nfit + 1L
    L <- fit$loadings$miRNA
    hit <- rownames(L)[rowSums(abs(L) > 1e-12) > 0]
    selected[hit] <- selected[hit] + 1L
  }
  assert(nfit / N_SUBSAMPLES >= 1 - MAX_FAIL, "Too many failed DIABLO subsamples")
  data.frame(cohort = cohort, miRNA = names(selected), selected_count = as.integer(selected),
             successful_fits = nfit, selection_frequency = selected / nfit)
}

relabel <- function(fit) {
  rn <- function(x) ifelse(x %in% names(LABELS), LABELS[x], gsub("_", " ", sub("^hsa-", "", x)))
  for (b in c("miRNA", "Clinical")) {
    colnames(fit$X[[b]]) <- rn(colnames(fit$X[[b]]))
    rownames(fit$loadings[[b]]) <- rn(rownames(fit$loadings[[b]]))
    fit$names$colnames[[b]] <- rn(fit$names$colnames[[b]])
  }
  fit
}

plot_cohort <- function(fit, cohort, out_dir) {
  fit <- relabel(fit)
  cols <- c("brown1", "lightgreen")
  f <- function(x) file.path(out_dir, paste0("DIABLO_", cohort, "_", x, ".png"))

  png(f("loadings"), width = 3000, height = 1400, res = 300)
  plotLoadings(fit, comp = 1, contrib = "max", method = "median", legend.color = c("#388ECC", "#F68B33"))
  dev.off()

  png(f("circos"), width = 2400, height = 2400, res = 300)
  circosPlot(fit, cutoff = CUTOFF, line = TRUE, color.blocks = cols, color.cor = c("chocolate3", "grey20"),
             size.labels = 1.5, size.variables = 0.6, size.legend = 0.8)
  dev.off()

  png(f("network"), width = 2400, height = 2400, res = 300)
  network(fit, blocks = c(1, 2), color.node = cols, cutoff = CUTOFF, show.edge.labels = TRUE)
  dev.off()
}

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  options(device = function(...) pdf(NULL))
  data_dir <- if (length(argv) >= 1) argv[1] else "data/processed/multiomics"
  out_dir <- if (length(argv) >= 2) argv[2] else "results/DIABLO"
  tune_dir <- if (length(argv) >= 3) argv[3] else out_dir
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tune_dir, recursive = TRUE, showWarnings = FALSE)

  models <- setNames(lapply(COHORTS, fit_cohort, data_dir = data_dir, tune_dir = tune_dir), COHORTS)

  set.seed(SEED)
  freq <- do.call(rbind, lapply(COHORTS, function(k) selection_frequency(models[[k]], k)))
  save_csv(freq, out_dir, "DIABLO_selection_frequency.csv")

  for (k in COHORTS) {
    saveRDS(models[[k]]$fit, file.path(out_dir, paste0("DIABLO_", k, ".rds")))
    L <- models[[k]]$fit$loadings$miRNA
    save_csv(data.frame(miRNA = rownames(L), comp1 = L[, 1], comp2 = L[, 2]), out_dir, paste0("DIABLO_", k, "_loadings.csv"))
    plot_cohort(models[[k]]$fit, k, out_dir)
  }
}

main()
