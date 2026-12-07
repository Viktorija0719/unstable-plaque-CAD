#!/usr/bin/env Rscript

# DESCRIPTION:
#   Differential expression analysis of normalized miRNA data using limma.
#   Inputs:
#     (1) Normalized miRNA matrix (rows = miRNAs, first column = miRNA ID; columns = samples).
#     (2) Status file (CSV with columns {sample, status}, where 'status' can be 0/1 or >2 groups).
#     (3) Output directory.

#   If the status file contains only 0/1 → performs one comparison (Group1 vs Group0).
#   If more than two unique statuses are present → performs all pairwise comparisons
#   (both directions) and outputs one CSV file per contrast.

# OUTPUT:
#   For each contrast, a CSV with limma results (logFC, P.Value, adj.P.Val) and
#   median expression for the compared groups.

# USAGE:
#   docker run -it --rm \
#     -v $(pwd):/app \
#     cad-omics \
#     Rscript scripts/limma_DE_analysis.R <mirna_file> <status_file.csv> <output_directory>

# EXAMPLE:
#   docker run -it --rm \
#     -v $(pwd):/app \
#     cad-omics \
#     Rscript scripts/limma_DE_analysis.R \
#       data/processed/mirna/lipid_tmm_normalized_adj_sex_age_data.csv \
#       data/processed/status/lipid_status.csv \
#       results/limma_output

# DEPENDENCIES: limma









# suppressPackageStartupMessages({
#   library(limma)
# })

# main <- function(argv = commandArgs(trailingOnly = TRUE)) {
#   if (length(argv) != 3) {
#     stop("Usage: Rscript limma_DE_analysis.R <mirna_file> <status_file.csv> <output_directory>")
#   }

#   mirna_file <- argv[1]
#   status_file <- argv[2]
#   output_dir  <- argv[3]
#   if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

#   # ---- Load normalized miRNA matrix (first col = ID, the rest = samples) ----
#   read_mirna <- function(path) {
#     if (grepl("\\.csv$", path, ignore.case = TRUE)) {
#       m <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
#     } else {
#       m <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
#     }
#     if (ncol(m) < 3) stop("miRNA file must have 1 feature column + >=2 sample columns.")
#     expr <- as.matrix(m[, -1, drop = FALSE])
#     rownames(expr) <- m[[1]]
#     suppressWarnings(storage.mode(expr) <- "numeric")
#     expr
#   }

#   # ---- Load status file (sample, status) ----
#   status_df <- read.csv(status_file, stringsAsFactors = FALSE, check.names = FALSE)
#   colnames(status_df) <- tolower(trimws(colnames(status_df)))
#   if (!all(c("sample","status") %in% colnames(status_df))) {
#     stop("Status file must contain columns: 'sample' and 'status'.")
#   }

#   # ---- Align samples ----
#   expr_mat <- read_mirna(mirna_file)
#   common <- intersect(colnames(expr_mat), status_df$sample)
#   if (length(common) < 3) stop("Not enough overlapping samples between miRNA data and status (need >= 3).")
#   expr_mat  <- expr_mat[, common, drop = FALSE]
#   status_df <- status_df[match(common, status_df$sample), , drop = FALSE]

#   # ---- Build groups from status ----
#   levs <- sort(unique(status_df$status))
#   group_names <- paste0("Group", seq_along(levs) - 1L)
#   status_to_group <- setNames(group_names, levs)
#   groups <- factor(status_to_group[as.character(status_df$status)], levels = group_names)

#   # ---- Print sample->group membership (requested) ----
#   message("\nSample -> Group mapping:")
#   grp_map <- data.frame(
#     sample = status_df$sample,
#     status = status_df$status,
#     group  = as.character(groups),
#     stringsAsFactors = FALSE
#   )
#   print(grp_map, row.names = FALSE)

#   message("\nGroup sizes:")
#   print(table(groups))

#   message("\nSamples per group:")
#   for (g in levels(groups)) {
#     smp <- status_df$sample[groups == g]
#     message("  ", g, " (n=", length(smp), "): ", paste(smp, collapse = ", "))
#   }

#   # ---- Design & fit ----
#   design <- model.matrix(~0 + groups)
#   colnames(design) <- levels(groups)

#   logCPM <- expr_mat
#   fit <- lmFit(logCPM, design)
#   fit$genes <- rownames(logCPM)

#   # ---- Build contrasts (fix: do NOT use ':=') ----
#   make_pair_name <- function(a, b) sprintf("%svs%s", a, b)

#   if (nlevels(groups) == 2) {
#     g <- levels(groups)

#     # If original statuses are {0,1}, enforce naming/contrast as Group0vsGroup1
#     lev_status <- sort(unique(status_df$status))
#     is01 <- length(lev_status) == 2 && all(as.character(lev_status) %in% c("0","1"))
#     if (is01) {
#       g0 <- status_to_group[["0"]]
#       g1 <- status_to_group[["1"]]

#       # CHANGED HERE: Group0vsGroup1 and contrast = Group0 - Group1
#       contr_vec <- paste0(g0, "-", g1)                      # Group0-Group1
#       contrast_matrix <- makeContrasts(contrasts = contr_vec, levels = design)
#       colnames(contrast_matrix) <- make_pair_name(g0, g1)   # "Group0vsGroup1"
#       comparison_names <- colnames(contrast_matrix)
#     } else {
#       contr_vec <- paste0(g[2], "-", g[1])                  # default behavior unchanged
#       contrast_matrix <- makeContrasts(contrasts = contr_vec, levels = design)
#       colnames(contrast_matrix) <- make_pair_name(g[2], g[1])
#       comparison_names <- colnames(contrast_matrix)
#     }

#   } else {
#     pairs <- t(combn(levels(groups), 2))
#     contr_vec <- character(0)
#     comp_names <- character(0)
#     for (i in seq_len(nrow(pairs))) {
#       A <- pairs[i, 1]; B <- pairs[i, 2]
#       contr_vec  <- c(contr_vec,  paste0(A, "-", B), paste0(B, "-", A))
#       comp_names <- c(comp_names, make_pair_name(A, B), make_pair_name(B, A))
#     }
#     contrast_matrix <- makeContrasts(contrasts = contr_vec, levels = design)
#     colnames(contrast_matrix) <- comp_names
#     comparison_names <- comp_names
#   }

#   fit2 <- contrasts.fit(fit, contrast_matrix)
#   eBayesFit <- eBayes(fit2, trend = TRUE)

#   # ---- Medians per group for annotation ----
#   group_medians <- lapply(levels(groups), function(g) {
#     idx <- which(groups == g)
#     apply(logCPM, 1, function(v) median(v[idx], na.rm = TRUE))
#   })
#   names(group_medians) <- levels(groups)

#   add_medians <- function(res, comp_name) {
#     parts <- strsplit(comp_name, "vs", fixed = TRUE)[[1]]
#     gA <- parts[1]; gB <- parts[2]
#     if (gA %in% names(group_medians)) {
#       res[[paste0("Median_", gA)]] <- group_medians[[gA]][rownames(res)]
#     }
#     if (gB %in% names(group_medians)) {
#       res[[paste0("Median_", gB)]] <- group_medians[[gB]][rownames(res)]
#     }
#     res
#   }

#   # ---- Output per contrast ----
#   for (comp in comparison_names) {
#     res <- topTable(eBayesFit, coef = comp, number = Inf, sort.by = "none")
#     res$ID <- rownames(res)
#     res <- res[, c("ID", setdiff(names(res), "ID"))]
#     res <- add_medians(res, comp)

#     out_path <- file.path(output_dir, paste0("limma_DEGs_", comp, ".csv"))
#     write.table(res, out_path, sep = ",", quote = FALSE, row.names = FALSE)
#     message(" Saved: ", out_path)
#   }
# }

# main()










# suppressPackageStartupMessages({
#   library(limma)
#   library(edgeR)
# })

# main <- function(argv = commandArgs(trailingOnly = TRUE)) {
#   if (length(argv) != 4) {
#     stop("Usage: Rscript limma_DE_analysis.R <count.txt> <status_file.csv> <gender_age_file.csv> <output_directory>")
#   }

#   count_file   <- argv[1]
#   status_file  <- argv[2]
#   ga_file      <- argv[3]
#   output_dir   <- argv[4]
#   if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

#   # ---- Load RAW count matrix (first col = ID, the rest = samples) ----
#   read_counts <- function(path) {
#     if (grepl("\\.csv$", path, ignore.case = TRUE)) {
#       m <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
#     } else {
#       m <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
#     }
#     if (ncol(m) < 3) stop("Count file must have 1 feature column + >=2 sample columns.")
#     counts <- as.matrix(m[, -1, drop = FALSE])
#     rownames(counts) <- m[[1]]
#     suppressWarnings(storage.mode(counts) <- "numeric")
#     if (anyNA(counts)) stop("Counts contain NA after numeric conversion. Check the file.")
#     counts
#   }

#   # ---- Load status file (sample, status) ----
#   status_df <- read.csv(status_file, stringsAsFactors = FALSE, check.names = FALSE)
#   colnames(status_df) <- tolower(trimws(colnames(status_df)))
#   if (!all(c("sample","status") %in% colnames(status_df))) {
#     stop("Status file must contain columns: 'sample' and 'status'.")
#   }

#   # ---- Load Gender/Age file (expects ID + Gender + Age) ----
#   ga_df <- read.csv(ga_file, stringsAsFactors = FALSE, check.names = FALSE)
#   colnames(ga_df) <- tolower(trimws(colnames(ga_df)))

#   id_col <- if ("id" %in% colnames(ga_df)) "id" else colnames(ga_df)[1]
#   if (!all(c("gender", "age") %in% colnames(ga_df))) {
#     stop("Gender/Age file must contain columns: 'Gender' and 'Age' (case-insensitive).")
#   }

#   # ---- Align samples ----
#   counts_mat <- read_counts(count_file)
#   common <- intersect(colnames(counts_mat), status_df$sample)
#   if (length(common) < 3) stop("Not enough overlapping samples between counts and status (need >= 3).")

#   counts_mat <- counts_mat[, common, drop = FALSE]
#   status_df  <- status_df[match(common, status_df$sample), , drop = FALSE]

#   # ---- Align Gender/Age to same samples ----
#   ga_sub <- ga_df[, c(id_col, "gender", "age"), drop = FALSE]
#   ga_sub[[id_col]] <- as.character(ga_sub[[id_col]])

#   missing_ga <- setdiff(common, ga_sub[[id_col]])
#   if (length(missing_ga) > 0) {
#     stop("Gender/Age file is missing these samples: ", paste(missing_ga, collapse = ", "))
#   }
#   ga_sub <- ga_sub[match(common, ga_sub[[id_col]]), , drop = FALSE]

#   gender <- factor(ga_sub$gender)
#   age <- suppressWarnings(as.numeric(ga_sub$age))
#   if (anyNA(age)) stop("Age has NA or non-numeric values after loading/alignment.")

#   # ---- Build groups from status ----
#   levs <- sort(unique(status_df$status))
#   group_names <- paste0("Group", seq_along(levs) - 1L)
#   status_to_group <- setNames(group_names, levs)
#   groups <- factor(status_to_group[as.character(status_df$status)], levels = group_names)

#   # ---- Print sample->group membership ----
#   message("\nSample -> Group mapping:")
#   grp_map <- data.frame(
#     sample = status_df$sample,
#     status = status_df$status,
#     group  = as.character(groups),
#     stringsAsFactors = FALSE
#   )
#   print(grp_map, row.names = FALSE)

#   message("\nGroup sizes:")
#   print(table(groups))

#   message("\nSamples per group:")
#   for (g in levels(groups)) {
#     smp <- status_df$sample[groups == g]
#     message("  ", g, " (n=", length(smp), "): ", paste(smp, collapse = ", "))
#   }

#   # ---- TMM normalization (RAW counts -> log2-CPM) ----
#   dge <- DGEList(counts = counts_mat)
#   dge <- calcNormFactors(dge, method = "TMM")
#   logCPM <- cpm(dge, log = TRUE)   # log2-CPM after TMM

#   # ---- Design & fit (adjust for Gender and Age) ----
#   design <- model.matrix(~0 + groups + gender + age)

#   # rename group columns so contrasts can refer to Group0 / Group1
#   grp_cols <- grep("^groups", colnames(design))
#   if (length(grp_cols) != nlevels(groups)) {
#     stop("Unexpected design matrix columns for groups; cannot safely rename group coefficients.")
#   }
#   colnames(design)[grp_cols] <- levels(groups)
#   colnames(design) <- make.names(colnames(design))

#   fit <- lmFit(logCPM, design)
#   fit$genes <- rownames(logCPM)

#   # ---- Build contrasts ----
#   make_pair_name <- function(a, b) sprintf("%svs%s", a, b)

#   if (nlevels(groups) == 2) {
#     g <- levels(groups)

#     # If original statuses are {0,1}, enforce Group0vsGroup1 and contrast = Group0 - Group1
#     lev_status <- sort(unique(status_df$status))
#     is01 <- length(lev_status) == 2 && all(as.character(lev_status) %in% c("0","1"))
#     if (is01) {
#       g0 <- status_to_group[["0"]]
#       g1 <- status_to_group[["1"]]
#       contr_vec <- paste0(g0, "-", g1)                    # Group0-Group1
#       contrast_matrix <- makeContrasts(contrasts = contr_vec, levels = design)
#       colnames(contrast_matrix) <- make_pair_name(g0, g1) # "Group0vsGroup1"
#       comparison_names <- colnames(contrast_matrix)
#     } else {
#       contr_vec <- paste0(g[2], "-", g[1])
#       contrast_matrix <- makeContrasts(contrasts = contr_vec, levels = design)
#       colnames(contrast_matrix) <- make_pair_name(g[2], g[1])
#       comparison_names <- colnames(contrast_matrix)
#     }

#   } else {
#     pairs <- t(combn(levels(groups), 2))
#     contr_vec <- character(0)
#     comp_names <- character(0)
#     for (i in seq_len(nrow(pairs))) {
#       A <- pairs[i, 1]; B <- pairs[i, 2]
#       contr_vec  <- c(contr_vec,  paste0(A, "-", B), paste0(B, "-", A))
#       comp_names <- c(comp_names, make_pair_name(A, B), make_pair_name(B, A))
#     }
#     contrast_matrix <- makeContrasts(contrasts = contr_vec, levels = design)
#     colnames(contrast_matrix) <- comp_names
#     comparison_names <- comp_names
#   }

#   fit2 <- contrasts.fit(fit, contrast_matrix)
#   eBayesFit <- eBayes(fit2, trend = TRUE)

#   # ---- Medians per group for annotation ----
#   group_medians <- lapply(levels(groups), function(g) {
#     idx <- which(groups == g)
#     apply(logCPM, 1, function(v) median(v[idx], na.rm = TRUE))
#   })
#   names(group_medians) <- levels(groups)

#   add_medians <- function(res, comp_name) {
#     parts <- strsplit(comp_name, "vs", fixed = TRUE)[[1]]
#     gA <- parts[1]; gB <- parts[2]
#     if (gA %in% names(group_medians)) {
#       res[[paste0("Median_", gA)]] <- group_medians[[gA]][rownames(res)]
#     }
#     if (gB %in% names(group_medians)) {
#       res[[paste0("Median_", gB)]] <- group_medians[[gB]][rownames(res)]
#     }
#     res
#   }

#   # ---- Output per contrast ----
#   for (comp in comparison_names) {
#     res <- topTable(eBayesFit, coef = comp, number = Inf, sort.by = "none")
#     res$ID <- rownames(res)
#     res <- res[, c("ID", setdiff(names(res), "ID"))]
#     res <- add_medians(res, comp)

#     out_path <- file.path(output_dir, paste0("limma_adj_DEGs_", comp, ".csv"))
#     write.table(res, out_path, sep = ",", quote = FALSE, row.names = FALSE)
#     message(" Saved: ", out_path)
#   }
# }

# main()



























#!/usr/bin/env Rscript


suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(DESeq2)
})

usage <- function() {
  cat(
    "USAGE:\n",
    "  Rscript integrated_DEA_miRNA.R <expr_norm.csv> <status.csv> <meta.csv> <out_dir> [expr_counts_raw.csv]\n\n",
    "INPUTS:\n",
    "  expr_norm.csv      : CSV/TSV; first column = miRNA ID; other columns = samples (normalized matrix: CPM/logCPM etc.)\n",
    "  status.csv         : CSV with columns {sample,status} (status can be 0/1 or multi-group)\n",
    "  meta.csv           : CSV with columns {sample,Age,Sex} (case-insensitive)\n",
    "  out_dir            : directory to write outputs\n",
    "  expr_counts_raw.csv: (optional) RAW counts matrix; if supplied, edgeR & DESeq2 will be run\n\n",
    "NOTES:\n",
    "  - Models include covariates directly: ~ 0 + group + Age + Sex\n",
    "  - limma uses the normalized matrix (log2-transformed if needed).\n",
    "  - edgeR/DESeq2 REQUIRE integer counts; if fractional, they will be rounded automatically.\n",
    sep = ""
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4 || length(args) > 5) { usage(); stop("Invalid arguments.") }

expr_norm_path   <- args[1]
status_path      <- args[2]
meta_path        <- args[3]
out_dir          <- args[4]
expr_counts_path <- if (length(args) == 5) args[5] else NA
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---------- Helpers ----------
read_table_auto <- function(path) {
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
}
to_numeric_safely <- function(x) suppressWarnings(as.numeric(x))
is_integer_matrix <- function(m) all(is.finite(m)) && all(abs(m - round(m)) < 1e-8)
write_csv <- function(df, path) {
  write.table(df, file = path, sep = ",", quote = FALSE, row.names = FALSE)
  message(" Saved: ", path)
}
build_pairs_and_contrasts <- function(levels_vec) {
  if (length(levels_vec) == 2) {
    A <- levels_vec[1]; B <- levels_vec[2]
    list(pairs = rbind(c(A,B)),
         contr = c(paste0(B,"-",A)),
         labels = c(paste0(B,"vs",A)))
  } else {
    cmb <- t(combn(levels_vec, 2))
    contr <- character(0); labels <- character(0)
    for (i in seq_len(nrow(cmb))) {
      A <- cmb[i,1]; B <- cmb[i,2]
      contr  <- c(contr,  paste0(A,"-",B), paste0(B,"-",A))
      labels <- c(labels, paste0(A,"vs",B), paste0(B,"vs",A))
    }
    list(pairs = cmb, contr = contr, labels = labels)
  }
}

# ---------- Load inputs ----------
mi_norm <- read_table_auto(expr_norm_path)
if (ncol(mi_norm) < 3) stop("Normalized matrix must have: 1 ID column + >=2 sample columns.")
expr_norm <- as.matrix(mi_norm[, -1, drop = FALSE])
rownames(expr_norm) <- mi_norm[[1]]
storage.mode(expr_norm) <- "numeric"

status <- read.csv(status_path, stringsAsFactors = FALSE, check.names = FALSE)
colnames(status) <- tolower(trimws(colnames(status)))
if (!all(c("sample","status") %in% colnames(status))) {
  stop("Status file must contain columns: 'sample' and 'status'.")
}

meta <- read.csv(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
colnames(meta) <- tolower(trimws(colnames(meta)))
if (!all(c("sample","age","sex") %in% colnames(meta))) {
  stop("Meta file must contain columns: 'sample','Age','Sex' (case-insensitive).")
}

# Optional raw counts
expr_counts <- NULL
if (!is.na(expr_counts_path)) {
  mi_counts <- read_table_auto(expr_counts_path)
  if (ncol(mi_counts) < 3) stop("Raw counts matrix must have: 1 ID column + >=2 sample columns.")
  expr_counts <- as.matrix(mi_counts[, -1, drop = FALSE])
  rownames(expr_counts) <- mi_counts[[1]]
  storage.mode(expr_counts) <- "numeric"
}

# ---------- Align samples across all inputs ----------
if (is.null(expr_counts)) {
  common <- Reduce(intersect, list(colnames(expr_norm), status$sample, meta$sample))
} else {
  common <- Reduce(intersect, list(colnames(expr_norm), colnames(expr_counts), status$sample, meta$sample))
}
if (length(common) < 4) stop("Not enough overlapping samples across inputs (need >= 4).")

expr_norm  <- expr_norm[, common, drop = FALSE]
status     <- status[match(common, status$sample), , drop = FALSE]
meta       <- meta[match(common, meta$sample), , drop = FALSE]
if (!is.null(expr_counts)) expr_counts <- expr_counts[, common, drop = FALSE]

# ---------- Ensure covariate types ----------
meta$age <- to_numeric_safely(meta$age)
if (any(is.na(meta$age))) stop("meta$Age contains non-numeric/NA values after conversion.")
meta$sex <- as.factor(meta$sex)

# ---------- Build group factor from status ----------
levs_raw <- sort(unique(as.character(status$status)))
group_names <- paste0("Group", seq_along(levs_raw) - 1L)  # Group0, Group1, ...
map <- setNames(group_names, levs_raw)
groups <- factor(map[as.character(status$status)], levels = group_names)
if (nlevels(groups) < 2) stop("Need at least two unique statuses to perform DE.")

# ---------- Contrast bookkeeping ----------
cinfo <- build_pairs_and_contrasts(levels(groups))

# ---------- LIMMA on normalized matrix (adjust Age & Sex) ----------
message("\n[limma] Fitting model with Age and Sex on normalized expression...")

expr_norm_use <- expr_norm
# If not on log scale (e.g., CPM with large values), log2-transform
if (max(expr_norm_use, na.rm = TRUE) > 100) {
  message("[limma] Detected large values; applying log2(x + 0.5) transform.")
  expr_norm_use <- log2(expr_norm_use + 0.5)
}

df_limma <- data.frame(groups = groups, Age = meta$age, Sex = meta$sex)
design_limma <- model.matrix(~ 0 + groups + Age + Sex, data = df_limma)

# Rename "groupsGroupX" -> "GroupX" so contrasts like "Group1-Group0" work
grp_cols <- grepl("^groups", colnames(design_limma))
colnames(design_limma)[grp_cols] <- sub("^groups", "", colnames(design_limma)[grp_cols])
colnames(design_limma) <- make.names(colnames(design_limma))

fit <- lmFit(expr_norm_use, design_limma)
contr_limma <- makeContrasts(contrasts = cinfo$contr, levels = design_limma)
colnames(contr_limma) <- cinfo$labels
fit2 <- contrasts.fit(fit, contr_limma)
fit2 <- eBayes(fit2, trend = TRUE)

for (lab in cinfo$labels) {
  tt <- topTable(fit2, coef = lab, number = Inf, sort.by = "none")
  tt$ID <- rownames(tt)
  tt <- tt[, c("ID", setdiff(colnames(tt), "ID"))]
  out <- file.path(out_dir, paste0("limma_DE_", lab, ".csv"))
  write_csv(tt, out)
}

# ---------- edgeR GLM on RAW COUNTS (adjust Age & Sex) ----------
if (!is.null(expr_counts)) {
  # Auto-coerce to integers if needed
  if (!is_integer_matrix(expr_counts)) {
    message("[edgeR/DESeq2] Raw counts are fractional; coercing to integers via round().")
    expr_counts <- round(expr_counts)
    expr_counts[!is.finite(expr_counts) | expr_counts < 0] <- 0
    storage.mode(expr_counts) <- "integer"
  }
  message("\n[edgeR-GLM] Fitting model with Age and Sex on integer counts...")
  y <- DGEList(expr_counts)
  y <- calcNormFactors(y, method = "TMM")

  df_edger <- data.frame(groups = groups, Age = meta$age, Sex = meta$sex)
  design_edger <- model.matrix(~ 0 + groups + Age + Sex, data = df_edger)

  grp_cols <- grepl("^groups", colnames(design_edger))
  colnames(design_edger)[grp_cols] <- sub("^groups", "", colnames(design_edger)[grp_cols])
  colnames(design_edger) <- make.names(colnames(design_edger))

  y <- estimateDisp(y, design_edger)
  fitg <- glmQLFit(y, design_edger)

  contr_edger <- makeContrasts(contrasts = cinfo$contr, levels = design_edger)
  colnames(contr_edger) <- cinfo$labels

  for (j in seq_along(cinfo$labels)) {
    lab <- cinfo$labels[j]
    qlf <- glmQLFTest(fitg, contrast = contr_edger[, j])
    tt <- topTags(qlf, n = Inf)$table
    tt$ID <- rownames(tt)
    tt <- tt[, c("ID", setdiff(colnames(tt), "ID"))]
    out <- file.path(out_dir, paste0("edgeR_DE_", lab, ".csv"))
    write_csv(tt, out)
  }
} else {
  message("\n[edgeR-GLM] Skipped: no raw counts file provided.")
}

# ---------- DESeq2 on RAW COUNTS (adjust Age & Sex) ----------
if (!is.null(expr_counts)) {
  # expr_counts already coerced above if needed
  message("\n[DESeq2] Fitting model with Age and Sex on integer counts...")

  coldata <- data.frame(
    sample = common,
    groups = groups,
    Age = meta$age,
    Sex = meta$sex,
    row.names = common
  )
  dds <- DESeqDataSetFromMatrix(countData = expr_counts,
                                colData = coldata,
                                design = ~ Age + Sex + groups)
  dds <- DESeq(dds)

  levs_groups <- levels(groups)
  if (length(levs_groups) == 2) {
    A <- levs_groups[1]; B <- levs_groups[2]
    lab <- paste0(B, "vs", A)
    res <- as.data.frame(results(dds, contrast = c("groups", B, A)))
    res$ID <- rownames(res)
    res <- res[, c("ID", setdiff(colnames(res), "ID"))]
    out <- file.path(out_dir, paste0("DESeq2_DE_", lab, ".csv"))
    write_csv(res, out)
  } else {
    cmb <- t(combn(levs_groups, 2))
    for (i in seq_len(nrow(cmb))) {
      A <- cmb[i, 1]; B <- cmb[i, 2]

      labBA <- paste0(B, "vs", A)
      resBA <- as.data.frame(results(dds, contrast = c("groups", B, A)))
      resBA$ID <- rownames(resBA)
      resBA <- resBA[, c("ID", setdiff(colnames(resBA), "ID"))]
      outBA <- file.path(out_dir, paste0("DESeq2_DE_", labBA, ".csv"))
      write_csv(resBA, outBA)

      labAB <- paste0(A, "vs", B)
      resAB <- as.data.frame(results(dds, contrast = c("groups", A, B)))
      resAB$ID <- rownames(resAB)
      resAB <- resAB[, c("ID", setdiff(colnames(resAB), "ID"))]
      outAB <- file.path(out_dir, paste0("DESeq2_DE_", labAB, ".csv"))
      write_csv(resAB, outAB)
    }
  }
} else {
  message("\n[DESeq2] Skipped: no raw counts file provided.")
}

message("\n✅ Done.")

























# #!/usr/bin/env Rscript

# suppressPackageStartupMessages({
#   library(edgeR)
#   library(limma)
# })

# main <- function(argv = commandArgs(trailingOnly = TRUE)) {
#   if (length(argv) != 3) {
#     stop("Usage: Rscript limma_voom_DEA.R <count.txt> <metadata.(csv|tsv)> <output_dir>")
#   }

#   count_file <- argv[1]
#   meta_file  <- argv[2]
#   outdir     <- argv[3]
#   if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

#   read_table_auto <- function(path) {
#     if (grepl("\\.csv$", path, ignore.case = TRUE)) {
#       read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
#     } else {
#       read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
#     }
#   }

#   # -------------------------
#   # Load counts: 1st col = feature ID, remaining cols = samples (raw counts)
#   # -------------------------
#   ct <- read_table_auto(count_file)
#   if (ncol(ct) < 3) stop("count.txt must have 1 ID column + >=2 sample columns.")

#   feature_id <- ct[[1]]
#   counts <- as.matrix(ct[, -1, drop = FALSE])
#   rownames(counts) <- feature_id
#   suppressWarnings(storage.mode(counts) <- "numeric")

#   if (anyNA(counts)) stop("Counts contain NA after numeric conversion. Check the file.")
#   if (any(counts < 0, na.rm = TRUE)) stop("Counts contain negative values. Expected non-negative raw counts.")

#   # -------------------------
#   # Load metadata: must contain 'sample' and a group column
#   # -------------------------
#   meta <- read_table_auto(meta_file)
#   colnames(meta) <- tolower(trimws(colnames(meta)))

#   if (!("sample" %in% colnames(meta))) stop("Metadata must contain a column named 'sample'.")

#   group_col <- NULL
#   for (cand in c("status", "group", "condition", "class")) {
#     if (cand %in% colnames(meta)) { group_col <- cand; break }
#   }
#   if (is.null(group_col)) stop("Metadata must contain one of: status, group, condition, class.")

#   # -------------------------
#   # Align samples
#   # -------------------------
#   common <- intersect(colnames(counts), meta$sample)
#   if (length(common) < 2) stop("Not enough overlapping samples between counts and metadata.")

#   counts <- counts[, common, drop = FALSE]
#   meta   <- meta[match(common, meta$sample), , drop = FALSE]

#   # -------------------------
#   # Build groups
#   # Special rule: if groups are {0,1}, force comparison 1 vs 0
#   # Also: make group level names syntactically valid for limma::makeContrasts
#   # -------------------------
#   g_chr <- trimws(as.character(meta[[group_col]]))
#   if (length(unique(g_chr)) < 2) stop("Group column has <2 unique values; cannot run DEA.")

#   is_01 <- length(unique(g_chr)) == 2 && all(sort(unique(g_chr)) %in% c("0", "1"))

#   if (is_01) {
#     groups_raw <- factor(g_chr, levels = c("0", "1"))     # ensure 0 then 1
#   } else {
#     groups_raw <- factor(g_chr)
#   }

#   # Make safe level names (e.g. 0 -> X0, 1 -> X1)
#   orig_levels <- levels(groups_raw)
#   safe_levels <- make.names(orig_levels)
#   groups <- groups_raw
#   levels(groups) <- safe_levels

#   # -------------------------
#   # Best-practice limma-voom DEA
#   # -------------------------
#   dge <- DGEList(counts = counts, group = groups)

#   #keep <- filterByExpr(dge, group = groups)
#   #dge  <- dge[keep, , keep.lib.sizes = FALSE]

#   dge <- calcNormFactors(dge, method = "TMM")

#   design <- model.matrix(~0 + groups)
#   colnames(design) <- levels(groups)

#   v <- voom(dge, design, plot = FALSE)
#   fit <- lmFit(v, design)

#   if (nlevels(groups) != 2) stop("This script supports 2-group DEA only (your data has >2 groups).")

#   # Contrast:
#   # - if {0,1}: enforce 1 vs 0 => (safe '1') - (safe '0')
#   # - otherwise: second level vs first level (in factor order)
#   lev_safe <- levels(groups)

#   if (is_01) {
#     # orig: 0,1 => safe: X0,X1 (or similar)
#     safe_0 <- safe_levels[match("0", orig_levels)]
#     safe_1 <- safe_levels[match("1", orig_levels)]
#     contrast_str  <- paste0(safe_1, "-", safe_0)  # e.g. X1-X0
#     contrast_name <- "1vs0"
#   } else {
#     contrast_str  <- paste0(lev_safe[2], "-", lev_safe[1])
#     contrast_name <- paste0(orig_levels[2], "vs", orig_levels[1])
#   }

#   cm <- makeContrasts(contrasts = contrast_str, levels = design)
#   colnames(cm) <- contrast_name

#   fit2 <- contrasts.fit(fit, cm)
#   fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE)

#   res <- topTable(fit2, coef = contrast_name, number = Inf, sort.by = "P", adjust.method = "BH")
#   res$ID <- rownames(res)
#   res <- res[, c("ID", setdiff(names(res), "ID"))]

#   out_path <- file.path(outdir, paste0("limma_voom_DEA_2_", contrast_name, ".csv"))
#   write.table(res, out_path, sep = ",", quote = FALSE, row.names = FALSE)

#   message("Saved: ", out_path)
# }

# main()
