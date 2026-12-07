#!/usr/bin/env Rscript
# Prediction models (miR-191-5p; 11 clinical variables; both) with Firth-type logistic regression.
# Bootstrap optimism correction (1000), nested bootstrap CIs (500 x 100, location-shifted),
# permutation p-values (999, Holm), complete-case sensitivity.
# Outputs Table 3, Figure 4 (ROC) and Suppl. Figure 3 (calibration, decision curves).
# Optional 2nd argument "quick" runs a few resamples to test the code.

source("scripts/utils.R")
suppressPackageStartupMessages({
  library(brglm2)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})

MODELS <- c("miRNA", "clinical", "combined")
LABELS <- c(miRNA = "miR-191-5p", clinical = "Clinical model (11 variables)", combined = "Clinical model + miR-191-5p")
COLORS <- c(miRNA = "#B2262E", clinical = "#24558A", combined = "#2D7543")

main <- function(argv = commandArgs(trailingOnly = TRUE)) {
  out_dir <- if (length(argv) >= 1) argv[1] else "results/prediction"
  quick <- length(argv) >= 2 && argv[2] == "quick"
  B <- if (quick) 8 else 1000
  B_OUTER <- if (quick) 5 else 500
  B_INNER <- if (quick) 5 else 100
  N_PERM <- if (quick) 9 else 999
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(SEED)

  d <- load_inputs()
  d$tmm_pairs <- cache_tmm_pairs(d$counts)
  y <- d$meta$status
  base <- seq_along(y)

  bootstrap_correct <- function(idx, B) {
    full <- fit_prediction(d, idx, idx, y)
    apparent <- metric_matrix(y[idx], full$train)
    err <- array(NA_real_, c(dim(apparent), B), list(rownames(apparent), colnames(apparent), NULL))
    for (b in seq_len(B)) {
      tr <- sample(idx, length(idx), replace = TRUE)
      fit <- tryCatch(fit_prediction(d, tr, idx, y), error = function(e) NULL)
      if (!is.null(fit)) err[, , b] <- metric_matrix(y[tr], fit$train) - metric_matrix(y[idx], fit$test)
    }
    assert(mean(is.finite(err["AUC", 1, ])) >= 1 - MAX_FAIL, "Too many failed bootstrap resamples")
    optimism <- apply(err, c(1, 2), function(z) if (sum(is.finite(z)) >= ceiling(.9 * B)) mean(z, na.rm = TRUE) else NA)
    list(apparent = apparent, optimism = optimism, corrected = apparent - optimism, train = full$train)
  }

  main_fit <- bootstrap_correct(base, B)

  outer <- array(NA_real_, c(nrow(main_fit$corrected), 3, B_OUTER), list(rownames(main_fit$corrected), MODELS, NULL))
  for (b in seq_len(B_OUTER)) {
    ii <- sample(base, length(base), replace = TRUE)
    z <- tryCatch(bootstrap_correct(ii, B_INNER), error = function(e) NULL)
    if (!is.null(z)) outer[, , b] <- z$corrected
    if (b %% 50 == 0) message("Outer bootstrap ", b, "/", B_OUTER)
  }

  null_auc <- matrix(NA_real_, N_PERM, 3, dimnames = list(NULL, MODELS))
  for (b in seq_len(N_PERM)) {
    yp <- sample(y)
    z <- tryCatch(fit_prediction(d, base, base, yp), error = function(e) NULL)
    if (!is.null(z)) null_auc[b, ] <- vapply(MODELS, function(m) auc_fixed(yp, z$train[, m]), numeric(1))
  }
  pv <- vapply(MODELS, function(m) {
    z <- null_auc[is.finite(null_auc[, m]), m]
    (1 + sum(z >= main_fit$apparent["AUC", m])) / (1 + length(z))
  }, numeric(1))
  save_csv(data.frame(model = MODELS, p_permutation = pv, p_holm = p.adjust(pv, "holm")), out_dir, "permutation_pvalues.csv")

  # Location-shifted CI: outer percentile interval shifted by (bootstrap mean - corrected estimate).
  shifted_ci <- function(z, est, bounded) {
    ok <- is.finite(z)
    if (mean(ok) < .9) return(c(NA, NA))
    ci <- quantile(z[ok], c(.025, .975)) - (mean(z[ok]) - est)
    if (bounded) ci <- pmin(pmax(ci, 0), 1)
    unname(ci)
  }
  rows <- list()
  for (m in MODELS) for (k in rownames(main_fit$corrected)) {
    ci <- shifted_ci(outer[k, m, ], main_fit$corrected[k, m], k %in% c("AUC", "Brier", "sensitivity", "specificity"))
    rows[[length(rows) + 1]] <- data.frame(model = m, metric = k, apparent = main_fit$apparent[k, m],
                                           optimism_corrected = main_fit$corrected[k, m],
                                           CI_low = ci[1], CI_high = ci[2])
  }
  met <- do.call(rbind, rows)
  save_csv(met, out_dir, "validated_model_metrics.csv")

  delta <- outer["AUC", "combined", ] - outer["AUC", "clinical", ]
  est <- main_fit$corrected["AUC", "combined"] - main_fit$corrected["AUC", "clinical"]
  ci <- shifted_ci(delta, est, FALSE)
  pct <- quantile(delta[is.finite(delta)], c(.025, .975))
  save_csv(data.frame(comparison = "combined - clinical", delta_AUC = est, CI_low = ci[1], CI_high = ci[2],
                      CI_low_percentile = pct[1], CI_high_percentile = pct[2]), out_dir, "incremental_AUC.csv")

  pred <- data.frame(sample = d$meta$sample, status = y, main_fit$train)
  save_csv(pred, out_dir, "apparent_predictions.csv")

  cc <- which(complete.cases(d$meta[, CLINICAL_PREDICTORS]))
  cc_fit <- bootstrap_correct(cc, B)
  save_csv(data.frame(model = MODELS, n = length(cc), apparent_AUC = cc_fit$apparent["AUC", ],
                      corrected_AUC = cc_fit$corrected["AUC", ]), out_dir, "complete_case_AUC.csv")

  plot_figures(pred, met, pv, out_dir)
}

plot_figures <- function(pred, met, pv, out_dir) {
  get <- function(m, k) met[met$model == m & met$metric == k, ]

  lab <- vapply(MODELS, function(m) {
    a <- get(m, "AUC")
    sprintf("%s\napparent AUC %.3f; corrected AUC %.3f (95%% CI %.3f-%.3f); p = %.3f",
            LABELS[m], a$apparent, a$optimism_corrected, a$CI_low, a$CI_high, pv[m])
  }, character(1))
  roc_df <- do.call(rbind, lapply(MODELS, function(m) {
    r <- roc(pred$status, pred[[m]], levels = c(0, 1), direction = "<", quiet = TRUE)
    data.frame(model = m, fpr = 1 - r$specificities, tpr = r$sensitivities)
  }))
  roc_df <- roc_df[order(roc_df$model, roc_df$fpr, roc_df$tpr), ]
  roc_df$model <- factor(roc_df$model, levels = MODELS)

  p_roc <- ggplot(roc_df, aes(fpr, tpr, color = model)) +
    geom_abline(linetype = "dashed", color = "grey70") +
    geom_step(linewidth = 1) +
    scale_color_manual(values = COLORS, labels = lab) +
    coord_equal(expand = FALSE) +
    labs(x = "1 - Specificity", y = "Sensitivity", color = NULL) +
    theme_minimal() +
    theme(legend.position = c(0.62, 0.15),
          legend.background = element_rect(fill = "white", color = NA),
          legend.text = element_text(size = 7),
          legend.key.height = unit(0.9, "cm"),
          axis.title = element_text(size = 12),
          plot.margin = margin(10, 20, 10, 10))
  ggsave(file.path(out_dir, "Figure4_ROC.png"), p_roc, width = 7, height = 7, dpi = 300, bg = "white")

  y <- pred$status
  cal <- do.call(rbind, lapply(MODELS, function(m) {
    p <- pred[[m]]
    b <- cut(rank(p, ties.method = "first"), 3, labels = FALSE)
    data.frame(model = m, predicted = tapply(p, b, mean), observed = tapply(y, b, mean))
  }))
  nb <- met[grepl("^NB_", met$metric), ]
  nb$threshold <- as.numeric(sub("NB_", "", nb$metric))
  thr <- sort(unique(nb$threshold))
  ref <- rbind(data.frame(model = "Treat all", threshold = thr, optimism_corrected = mean(y) - (1 - mean(y)) * thr / (1 - thr)),
               data.frame(model = "Treat none", threshold = thr, optimism_corrected = 0))

  p_cal <- ggplot(cal, aes(predicted, observed, color = model)) +
    geom_abline(linetype = "dashed", color = "grey60") +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    scale_color_manual(values = COLORS, labels = LABELS) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = "A", x = "Mean predicted probability (apparent)", y = "Observed proportion unstable", color = NULL) +
    theme_minimal() + theme(legend.position = "bottom", legend.direction = "vertical", plot.title = element_text(face = "bold"))
  p_dca <- ggplot(nb, aes(threshold, optimism_corrected, color = model)) +
    geom_line(linewidth = 0.9) +
    geom_line(data = ref, aes(linetype = model), color = "grey30") +
    scale_color_manual(values = COLORS, labels = LABELS) +
    scale_linetype_manual(values = c("Treat all" = "dashed", "Treat none" = "dotted")) +
    labs(title = "B", x = "Threshold probability", y = "Optimism-corrected net benefit", color = NULL, linetype = NULL) +
    theme_minimal() + theme(legend.position = "bottom", legend.direction = "vertical", plot.title = element_text(face = "bold"))
  ggsave(file.path(out_dir, "SupplFigure3_calibration_decision.png"), p_cal + p_dca, width = 11, height = 5.5, dpi = 300, bg = "white")
}

main()
