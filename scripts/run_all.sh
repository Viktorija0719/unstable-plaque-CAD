#!/usr/bin/env bash
# Full pipeline. Run from the repository root.
set -euo pipefail

RAW=data/raw
P=data/processed
R=results
mkdir -p $R/clinical $R/correlation $R/figures

# 1. Count matrix, low-expression filter, TMM (57 plaque patients; 108 CAD patients in CAD_* files)
python scripts/01_merge_counts.py $RAW/miRNA $RAW/miRNA/Combined_Sample_IDs_plaque_stability.csv $P/mirna/stability_countData.txt

python scripts/02_filter_low_counts.py $P/mirna/stability_countData.txt $P/status/stability_status_1.csv \
  $P/mirna/stability_kept_medians.txt $P/mirna/stability_kept_data.txt
for g in early late; do
  python scripts/02_filter_low_counts.py $P/mirna/stability_countData.txt $P/status/stability_status_$g.csv \
    $P/mirna/stability_${g}_kept_medians.txt $P/mirna/stability_${g}_kept_data.txt
done

for x in stability stability_early stability_late CAD; do
  Rscript scripts/03_normalize_tmm.R $P/mirna/${x}_kept_data.txt $P/mirna/${x}_tmm_normalized_data.csv
done

# 2. Covariate-adjusted expression (correlation: age + sex; DIABLO inputs: age)
Rscript scripts/04_adjust_age_sex.R $P/mirna/CAD_tmm_normalized_data.csv $P/clinical/CAD_meta_missing.csv \
  $P/mirna/CAD_tmm_normalized_adj_sex_age_data.csv
for g in early late; do
  Rscript scripts/04_adjust_age_sex.R $P/mirna/stability_${g}_tmm_normalized_data.csv $P/clinical/stability_meta_missing.csv \
    $P/mirna/stability_${g}_tmm_normalized_adj_age_data.csv Age
done

# 3. Clinical characteristics (Table 1: early vs late onset; Suppl. Table 1: stable vs unstable)
python scripts/05_clinical_comparison.py --clinical $P/clinical/CAD_meta_missing.csv \
  --status $P/status/CAD_status_108.csv --output $R/clinical/table1_early_vs_late.csv
python scripts/05_clinical_comparison.py --clinical $P/clinical/stability_meta_missing.csv \
  --status $P/status/stability_status_1.csv --output $R/clinical/suppl_table1_stable_vs_unstable.csv

# 4. miRNA-clinical correlation (Table 2, Figure 1)
Rscript scripts/06_mirna_clinical_correlation.R $P/mirna/CAD_tmm_normalized_adj_sex_age_data.csv \
  $P/clinical/CAD_meta_missing_johnsont.csv $R/correlation/miRNA_clinical_correlation.csv
python scripts/07_plot_correlation_heatmap.py --input $R/correlation/miRNA_clinical_correlation.csv \
  --output $R/figures/Figure1_correlation.png --abs-threshold 0.25 --p 0.05

# 5. Differential expression (Figures 2-3, Suppl. Table 3)
Rscript scripts/08_limma_DE.R $R/DE
Rscript scripts/09_volcano_plots.R $R/DE $R/figures/Figure2_volcano.png $R/figures/Figure3_volcano_onset.png

# 6. DIABLO (Suppl. Figures 1-2, selection frequency)
for g in early late; do
  Rscript scripts/10_build_multiomics.R $P/mirna/stability_${g}_tmm_normalized_adj_age_data.csv \
    $P/clinical/stability_meta_imputed_johnsont_2.csv $P/status/stability_status_$g.csv \
    $P/multiomics/stability_${g}_multiomics_inputed.rds
done
Rscript scripts/11_DIABLO.R $P/multiomics $R/DIABLO $P/diablo

# 7. miR-191-5p adjusted association (Suppl. Table 2)
Rscript scripts/12_mir191_association.R $R/association

# 8. Prediction models, bootstrap validation (Table 3, Figure 4, Suppl. Figure 3); ~1 h
Rscript scripts/13_prediction_validation.R $R/prediction
