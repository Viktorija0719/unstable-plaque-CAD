#!/usr/bin/env Rscript
# Differential expression, unstable vs stable, on log2(TMM-CPM + 1) of 183 miRNAs.
#  - DE_strata.csv: all (n=57), early (n=37), late (n=20); without and with Age + Sex
#  - DE_fourgroup.csv: joint stability x onset model on all 57; without and with Age + Sex

source("scripts/utils.R")
suppressPackageStartupMessages(library(limma))

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  out_dir <- if (length(argv) >= 1) argv[1] else "results/DE"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  d <- load_inputs()

  tidy <- function(tt) data.frame(miRNA = rownames(tt), log2FC = tt$logFC, CI_low = tt$CI.L, CI_high = tt$CI.R,
                                  p = tt$P.Value, FDR_BH = tt$adj.P.Val,
                                  passes_FDR = tt$adj.P.Val < .05,
                                  passes_FDR_FC = tt$adj.P.Val < .05 & abs(tt$logFC) > 1)
  model_name <- function(adj) if (adj) "age_sex_adjusted" else "unadjusted"

  strata <- list()
  for (cohort in c("all", "early", "late")) {
    idx <- if (cohort == "all") seq_len(nrow(d$meta)) else which(d$meta$age_group == cohort)
    m <- d$meta[idx, ]
    for (adj in c(FALSE, TRUE)) {
      design <- if (adj) model.matrix(~status + Age + Sex, m) else model.matrix(~status, m)
      fit <- eBayes(lmFit(d$expression[, idx], design), trend = TRUE)
      tt <- topTable(fit, coef = "status", number = Inf, sort.by = "none", confint = TRUE)
      strata[[length(strata) + 1]] <- data.frame(cohort = cohort, model = model_name(adj), n = nrow(m), tidy(tt))
    }
  }
  save_csv(do.call(rbind, strata), out_dir, "DE_strata.csv")

  m <- d$meta
  grp <- factor(paste0(ifelse(m$status == 1, "Unstable", "Stable"), "_", m$age_group))
  four <- list()
  for (adj in c(FALSE, TRUE)) {
    design <- if (adj) model.matrix(~0 + grp + Age + Sex, m) else model.matrix(~0 + grp)
    colnames(design) <- sub("^grp", "", colnames(design))
    cm <- makeContrasts(early = Unstable_early - Stable_early, late = Unstable_late - Stable_late, levels = design)
    fit <- eBayes(contrasts.fit(lmFit(d$expression, design), cm), trend = TRUE)
    for (k in colnames(cm)) {
      tt <- topTable(fit, coef = k, number = Inf, sort.by = "none", confint = TRUE)
      four[[length(four) + 1]] <- data.frame(cohort = k, model = model_name(adj), n = nrow(m), tidy(tt))
    }
  }
  save_csv(do.call(rbind, four), out_dir, "DE_fourgroup.csv")
}

main()
