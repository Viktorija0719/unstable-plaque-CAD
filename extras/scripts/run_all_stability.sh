#!/usr/bin/env bash
# =============================================================================
# Plaque-stability project — stability-only pipeline
#
# Extracted from the multi-project scratch log ../../scripts/run_all.sh, which
# interleaved commands for the CAD, lipid-rich, sepsis, CHIP and stability
# analyses. Only the stability commands are kept here, reordered into pipeline
# order and repointed at this directory.
#
# STATUS: this is a RECONSTRUCTION of what was run, not a script that was ever
# executed end to end. Steps marked [NOT RECOVERED] call scripts that are
# missing from the original repository (see README.md § Gaps). Steps marked
# [INFERRED] were not in run_all.sh at all; the output file exists but the exact
# command was not logged. Verify before trusting any of it.
#
# All commands assume you are in the stability_project/ directory and that the
# cad-omics image is built from env/Dockerfile:
#   docker build -t cad-omics env/
# =============================================================================

set -euo pipefail
DOCKER="docker run -it --rm -u $(id -u):$(id -g) -v $(pwd):/app cad-omics"

# -----------------------------------------------------------------------------
# STEP 1 — Merge per-sample miRDeep2 outputs into a count table
# -----------------------------------------------------------------------------
# [NOT RECOVERED] run_all.sh line 1 called scripts/mergeMiRPrecursors.py, which
# does not exist. merge_miRPrecursors_matrix.py (line 150) is the surviving
# variant and is what the CAD arm used. Confirm which one produced
# stability_countData.txt (2656 precursor rows x 57 samples).
$DOCKER python scripts/merge_miRPrecursors_matrix.py \
  data/raw/miRNA/ \
  data/raw/miRNA/Combined_Sample_IDs_plaque_stability.csv \
  data/processed/mirna/stability_countTable.txt

# [NOT RECOVERED] scripts/table_to_matrix.R (run_all.sh line 33) is missing.
# It converted *_countTable.txt -> *_countData.txt.
#   Rscript scripts/table_to_matrix.R \
#     data/processed/mirna/stability_countTable.txt \
#     data/processed/mirna/stability_countData.txt

# -----------------------------------------------------------------------------
# STEP 2 — Low-expression filter (median >= 10 in at least one group)
# -----------------------------------------------------------------------------
# [INFERRED] Not logged for stability. Produces 183 miRNAs from 2656.
$DOCKER python scripts/filter_out_low_counts.py \
  data/processed/mirna/stability_countData.txt \
  data/processed/status/stability_status_1.csv \
  data/processed/mirna/stability_kept_medians.txt \
  data/processed/mirna/stability_kept_data.txt

# Age-stratified variants: same 57 samples, different miRNA sets
# (early -> 220 miRNAs, late -> 136 miRNAs). See README.md § Caveats.
$DOCKER python scripts/filter_out_low_counts.py \
  data/processed/mirna/stability_countData.txt \
  data/processed/status/stability_status_early.csv \
  data/processed/mirna/stability_early_kept_medians.txt \
  data/processed/mirna/stability_early_kept_data.txt

$DOCKER python scripts/filter_out_low_counts.py \
  data/processed/mirna/stability_countData.txt \
  data/processed/status/stability_status_late.csv \
  data/processed/mirna/stability_late_kept_medians.txt \
  data/processed/mirna/stability_late_kept_data.txt

# -----------------------------------------------------------------------------
# STEP 3 — Batch correction (ComBat-seq)
# -----------------------------------------------------------------------------
# [NOT RECOVERED] scripts/combat_seq_correct.R (run_all.sh line 42) is missing,
# and no ComBat-corrected stability count file survives in data/processed/.
# The Methods claim ComBat-seq was applied before TMM; that cannot currently be
# reproduced or even confirmed from the files. This is blocker #1 for Analysis A.
#   Rscript scripts/combat_seq_correct.R \
#     data/processed/mirna/stability_kept_data.txt \
#     data/processed/mirna/stability_ComBat_corrected_counts.txt

# -----------------------------------------------------------------------------
# STEP 4 — TMM normalization
# -----------------------------------------------------------------------------
# [INFERRED] Not logged for stability. Note the input below is the FILTERED
# counts, not a ComBat output — matching what actually exists on disk.
$DOCKER Rscript scripts/normalize_counts_tmm.R \
  data/processed/mirna/stability_kept_data.txt \
  data/processed/mirna/stability_tmm_normalized_data.csv

$DOCKER Rscript scripts/normalize_counts_tmm.R \
  data/processed/mirna/stability_early_kept_data.txt \
  data/processed/mirna/stability_early_tmm_normalized_data.csv

$DOCKER Rscript scripts/normalize_counts_tmm.R \
  data/processed/mirna/stability_late_kept_data.txt \
  data/processed/mirna/stability_late_tmm_normalized_data.csv

# -----------------------------------------------------------------------------
# STEP 5 — Residualize expression on age (and sex)
# -----------------------------------------------------------------------------
# The only stability adjustment command actually logged (run_all.sh line 220).
$DOCKER Rscript scripts/adjust_mirna_age_sex.R \
  data/processed/mirna/stability_early_tmm_normalized_data.csv \
  data/processed/clinical/stability_meta_missing.csv \
  data/processed/mirna/stability_early_tmm_normalized_adj_age_data.csv

# [INFERRED] The three other adjusted matrices exist but their commands were
# never logged. Which covariates went into each is unverified — the filename
# says age vs sex+age, the script always fits both. Blocker #2 for Analysis B/C.
#   scripts/adjust_mirna_age_sex.R -> stability_tmm_normalized_adj_age_data.csv
#   scripts/adjust_mirna_age_sex.R -> stability_tmm_normalized_adj_sex_age_data.csv
#   scripts/adjust_mirna_age_sex.R -> stability_late_tmm_normalized_adj_sex_age_data.csv

# -----------------------------------------------------------------------------
# STEP 6 — Differential expression (limma)
# -----------------------------------------------------------------------------
# [INFERRED] No stability limma call was logged; only the filter step below was.
# Signature: <expr_norm> <status> <meta> <out_dir> [<raw_counts>]
$DOCKER Rscript scripts/limma_DE_analysis.R \
  data/processed/mirna/stability_tmm_normalized_data.csv \
  data/processed/status/stability_status_1.csv \
  data/processed/clinical/stability_meta_imputed.csv \
  results/stability_limma_data \
  data/processed/mirna/stability_kept_data.txt

# Logged (run_all.sh line 321):
$DOCKER Rscript scripts/filter_limma_results.R results/stability_limma_adj_sex_age_data

# -----------------------------------------------------------------------------
# STEP 7 — PCA (logged, run_all.sh line 339)
# -----------------------------------------------------------------------------
$DOCKER Rscript scripts/PCA_plot.R \
  data/processed/mirna/stability_tmm_normalized_adj_age_data.csv \
  data/processed/status/stability_status.csv \
  "Stable" "Unstable" \
  plots/stability_PCA_age.png

# -----------------------------------------------------------------------------
# STEP 8 — Clinical group comparison (logged, run_all.sh lines 368, 379)
# -----------------------------------------------------------------------------
$DOCKER python scripts/stats_compare.py \
  --clinical data/processed/clinical/Stability_meta_missing_med.csv \
  --status   data/processed/status/stability_status_1.csv \
  --output   results/stability_statistical_comparison_med.csv

$DOCKER python scripts/stats_compare.py \
  --clinical data/processed/clinical/stability_meta_missing.csv \
  --status   data/processed/status/stability_status_1.csv \
  --output   results/stability_statistical_comparison_1.csv

# -----------------------------------------------------------------------------
# STEP 9 — miRNA / clinical correlation (logged, run_all.sh line 395)
# -----------------------------------------------------------------------------
$DOCKER Rscript scripts/mirna_clinical_correlation.R \
  --mirna data/processed/mirna/stability_tmm_normalized_adj_sex_age_data.csv \
  --clinical data/processed/clinical/stability_meta_imputed_johnsont.csv \
  --output_dir results/correlation \
  --prefix stability_miRNA_corr_adjusted_imputed

# [INFERRED] heatmap step; the logged calls were for the CAD and sepsis arms.
$DOCKER python scripts/plot_correlation_heatmap.py \
  --input results/correlation/stability_miRNA_corr_adjusted_imputed_combined_results.csv \
  --output results/correlation/stability_miRNA_corr_heatmap_adj_imputed.png \
  --method both --abs-threshold 0.25 --fdr 0.05

# -----------------------------------------------------------------------------
# STEP 10 — Build multi-omics objects for DIABLO / MOFA2
# -----------------------------------------------------------------------------
# Logged (run_all.sh line 454) — but note the miRNA input it names,
# stability_late_tmm_normalized_adj_age_data.csv, DOES NOT EXIST in the repo.
# Only ..._late_tmm_normalized_adj_sex_age_data.csv does. Blocker #3.
$DOCKER Rscript scripts/R_multi_omics.R \
  data/processed/mirna/stability_late_tmm_normalized_adj_age_data.csv \
  data/processed/snp/stability_cad_snp.csv \
  data/processed/clinical/stability_meta_imputed_johnsont_2.csv \
  data/processed/status/stability_status_late.csv \
  data/processed/multiomics/stability_late_multiomics_inputed.RData \
  data/processed/multiomics/stability_late_multiomics_inputed.rds

# [INFERRED] The overall and early objects were built the same way; commands
# not logged.

# -----------------------------------------------------------------------------
# STEP 11 — DIABLO / MOFA2
# -----------------------------------------------------------------------------
# Run interactively, not from this script. Paths are HARDCODED inside:
#   scripts/DIABLO.R                      (reads .../stability_multiomics_missing_binary.rds)
#   scripts/MOFA+.R
#   scripts/iClusterBayes.R
#   scripts/notebooks/DIABLO.ipynb        (reads .../stability_multiomics_inputed.rds)
#   scripts/notebooks/DIABLO-Copy1.ipynb
#   scripts/notebooks/MOFA2.ipynb
#   scripts/notebooks/MOFA2-Copy1.ipynb
#   scripts/notebooks/performance.ipynb   (model comparison across the RDS outputs)
# Paths are relative to the project root.

# -----------------------------------------------------------------------------
# STEP 12 — ROC
# -----------------------------------------------------------------------------
# run_all.sh (lines 475, 486) logged CLI calls of the form
#   Rscript scripts/ROC.R --mirna-csv ... --status-csv ... --mirna "hsa-miR-191-5p" ...
# but the ROC.R in this repo has NO argument parsing at all — every path is
# hardcoded at the top of the file. Either the CLI version was overwritten or
# the log was aspirational. Blocker #4. The script as it stands does:
#
#   inputs  (hardcoded): clinical/stability_meta_imputed_johnsont.csv
#                        status/stability_status_1.csv          (n=57)
#                        mirna/stability_tmm_normalized_adj_sex_age_data.csv
#   models: miR-191-5p  |  20 clinical vars  |  both
#   NOTE: the 11-variable clinical set quoted in the manuscript is present in
#         ROC.R but COMMENTED OUT; the active set has 20 predictors.
#   NOTE: AUCs come from predict(model, type="response") on the training data —
#         apparent, in-sample, no CV. This is exactly what Analysis D must replace.
#
$DOCKER Rscript scripts/ROC.R

echo "Stability pipeline reconstruction complete."
