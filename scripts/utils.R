# Shared settings and functions for scripts 08-13.

SEED <- 20260916
CANDIDATE <- "hsa-miR-191-5p"
CLINICAL_PREDICTORS <- c("Age", "Sex", "Total_cholesterol", "LDL", "HDL", "TG",
                         "Creatinine", "ALAT", "ASAT", "Glucose", "HbA1c")
THRESHOLD <- 0.5
MAX_FAIL <- 0.05

rd <- function(path) {
  z <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  names(z) <- trimws(names(z))
  z <- z[, !grepl("^Unnamed:|^$", names(z)), drop = FALSE]
  if ("sample" %in% names(z)) z$sample <- trimws(as.character(z$sample))
  z
}
assert <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
save_csv <- function(x, dir, name) write.csv(x, file.path(dir, name), row.names = FALSE, na = "")

# 57 patients: status (0 stable, 1 unstable) and onset group, counts and log2(TMM-CPM + 1).
load_inputs <- function(data_dir = "data/processed") {
  p <- function(...) file.path(data_dir, ...)
  s <- rd(p("status", "stability_status_1.csv"))
  early <- rd(p("status", "stability_status_early.csv"))$sample
  s$age_group <- ifelse(s$sample %in% early, "early", "late")

  m <- rd(p("clinical", "stability_meta_missing.csv"))
  m <- m[match(s$sample, m$sample), , drop = FALSE]
  assert(identical(m$sample, s$sample), "Clinical alignment failed")
  m$status <- as.integer(s$status)
  m$age_group <- factor(s$age_group, levels = c("early", "late"))
  m$Sex <- factor(m$Sex, levels = c(0, 1))

  cts <- as.matrix(read.delim(p("mirna", "stability_countData.txt"), row.names = 1, check.names = FALSE))
  kept <- as.matrix(read.delim(p("mirna", "stability_kept_data.txt"), row.names = 1, check.names = FALSE))
  cts <- cts[rownames(kept), s$sample, drop = FALSE]
  e <- rd(p("mirna", "stability_tmm_normalized_data.csv"))
  rownames(e) <- e[[1]]
  e <- as.matrix(e[, -1, drop = FALSE])[rownames(cts), s$sample, drop = FALSE]
  assert(nrow(cts) == 183L && ncol(cts) == 57L, "Unexpected analysis dimensions")
  list(meta = m, counts = cts, expression = e)
}

# TMM reference and factors are learned on training samples only.
tmm_ref <- function(ct) {
  z <- ct[rowSums(ct) > 0, , drop = FALSE]
  q75 <- apply(z, 2, quantile, probs = .75) / colSums(ct)
  if (median(q75) < 1e-20) which.max(colSums(sqrt(z))) else which.min(abs(q75 - mean(q75)))
}
cache_tmm_pairs <- function(counts) {
  n <- ncol(counts)
  ans <- matrix(1, n, n, dimnames = list(colnames(counts), colnames(counts)))
  for (ref in seq_len(n)) for (obs in seq_len(n)) if (ref != obs) {
    f <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts[, c(ref, obs), drop = FALSE]),
                                method = "TMM", refColumn = 1)$samples$norm.factors
    ans[obs, ref] <- f[2] / f[1]
  }
  ans
}

# Fit the three models (miRNA, clinical, combined) with Firth-type logistic regression.
# Imputation, TMM, centring and scaling are all estimated in the training sample.
fit_prediction <- function(d, train, test, y = d$meta$status) {
  assert(length(unique(y[train])) == 2, "Training sample lacks an outcome class")
  ct <- d$counts[, train, drop = FALSE]
  sizes <- colSums(ct)
  ref_index <- train[tmm_ref(ct)]
  raw <- d$tmm_pairs[train, ref_index]
  centre <- exp(mean(log(raw)))
  train_mir <- log2(d$counts[CANDIDATE, train] / (sizes * raw / centre) * 1e6 + 1)
  test_mir <- log2(d$counts[CANDIDATE, test] /
                     (colSums(d$counts[, test, drop = FALSE]) * d$tmm_pairs[test, ref_index] / centre) * 1e6 + 1)

  cx <- d$meta[, CLINICAL_PREDICTORS, drop = FALSE]
  cx$Sex <- as.numeric(as.character(cx$Sex))
  a <- as.matrix(cx[train, , drop = FALSE])
  b <- as.matrix(cx[test, , drop = FALSE])
  for (j in seq_len(ncol(a))) {
    z <- a[is.finite(a[, j]), j]
    assert(length(z) > 0, paste("Training variable entirely missing:", colnames(a)[j]))
    fill <- if (colnames(a)[j] == "Sex") as.numeric(names(which.max(table(z)))) else median(z)
    a[!is.finite(a[, j]), j] <- fill
    b[!is.finite(b[, j]), j] <- fill
  }
  a <- cbind(a, miR191 = train_mir)
  b <- cbind(b, miR191 = test_mir)
  means <- colMeans(a)
  sds <- apply(a, 2, sd)
  varying <- is.finite(sds) & sds > 1e-10
  assert(varying["miR191"], "Candidate has no training variation")
  sds[!varying] <- 1
  a <- sweep(sweep(a, 2, means, "-"), 2, sds, "/")
  b <- sweep(sweep(b, 2, means, "-"), 2, sds, "/")

  specs <- list(miRNA = "miR191", clinical = CLINICAL_PREDICTORS, combined = c(CLINICAL_PREDICTORS, "miR191"))
  train_p <- test_p <- list()
  for (name in names(specs)) {
    vars <- intersect(specs[[name]], names(varying)[varying])
    x <- cbind(`(Intercept)` = 1, a[, vars, drop = FALSE])
    xt <- cbind(`(Intercept)` = 1, b[, vars, drop = FALSE])
    assert(qr(x)$rank == ncol(x), paste("Rank-deficient design:", name))
    fit <- brglm2::brglmFit(x = x, y = y[train], family = binomial(),
                            control = brglm2::brglmControl(type = "AS_mean", maxit = 1000, epsilon = 1e-8))
    assert(isTRUE(fit$converged) && all(is.finite(fit$coefficients)), paste("Fit did not converge:", name))
    train_p[[name]] <- plogis(drop(x %*% fit$coefficients))
    test_p[[name]] <- plogis(drop(xt %*% fit$coefficients))
  }
  list(train = as.matrix(as.data.frame(train_p)), test = as.matrix(as.data.frame(test_p)))
}

auc_fixed <- function(y, p) {
  sum(rank(p, ties.method = "average")[y == 1]) / (sum(y == 1) * sum(y == 0)) - (sum(y == 1) + 1) / (2 * sum(y == 0))
}
calibration <- function(y, p) {
  lp <- qlogis(pmin(1 - 1e-10, pmax(1e-10, p)))
  intercept <- tryCatch(uniroot(function(a) sum(plogis(a + lp) - y), c(-50, 50))$root, error = function(e) NA_real_)
  f <- suppressWarnings(tryCatch(glm(y ~ lp, family = binomial()), error = function(e) NULL))
  slope <- if (!is.null(f) && isTRUE(f$converged) && all(is.finite(coef(f)))) unname(coef(f)[2]) else NA_real_
  c(calibration_intercept = intercept, calibration_slope = slope)
}
metric_vector <- function(y, p) {
  pos <- p >= THRESHOLD
  thr <- seq(.10, .60, .05)
  nb <- vapply(thr, function(t) mean(y == 1 & p >= t) - mean(y == 0 & p >= t) * t / (1 - t), numeric(1))
  c(AUC = auc_fixed(y, p), Brier = mean((y - p)^2), sensitivity = mean(pos[y == 1]),
    specificity = mean(!pos[y == 0]), calibration(y, p), setNames(nb, sprintf("NB_%.2f", thr)))
}
metric_matrix <- function(y, p) {
  z <- vapply(seq_len(ncol(p)), function(j) metric_vector(y, p[, j]), metric_vector(y, p[, 1]))
  colnames(z) <- colnames(p)
  z
}
