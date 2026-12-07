# Circulating miR-191-5p and unstable coronary plaque

Code for *Circulating plasma microRNA-191-5p – a candidate biomarker for unstable coronary plaque diagnostics* (Kanašniece et al., Cardiogenetics, 2026).

Plasma miRNA sequencing in 108 early- and late-onset CAD patients; plaque stability by iMAP-IVUS in 57 (31 stable / 26 unstable).

## Structure

```
scripts/   analyses reported in the article
figures/   article figures
env/       Dockerfile, R and Python dependencies
extras/    additional / exploratory analyses (MOFA2, iClusterBayes, SNP-DIABLO, PCA, re-analysis, notebooks)
```

## Scripts

| Script | Output |
|---|---|
| `01_merge_counts.py` | miRDeep2 outputs → count matrix (precursors averaged) |
| `02_filter_low_counts.py` | median ≥ 10 in at least one group (183 miRNAs) |
| `03_normalize_tmm.R` | TMM, log2(CPM + 1) |
| `04_adjust_age_sex.R` | age/sex residualised expression |
| `05_clinical_comparison.py` | Table 1, Suppl. Table 1 |
| `06_mirna_clinical_correlation.R` | Table 2 |
| `07_plot_correlation_heatmap.py` | Figure 1 |
| `08_limma_DE.R` | DE: all / early / late and four-group model, ± age and sex (Suppl. Table 3) |
| `09_volcano_plots.R` | Figures 2–3 |
| `10_build_multiomics.R` | DIABLO input blocks |
| `11_DIABLO.R` | Suppl. Figures 1–2, selection frequency (200 subsamples) |
| `12_mir191_association.R` | Firth logistic regression, Suppl. Table 2 |
| `13_prediction_validation.R` | Table 3, Figure 4, Suppl. Figure 3 |
| `utils.R` | shared functions for 08–13 |

## Run

```bash
docker build -t unstable-plaque env/
docker run --rm -v "$(pwd)":/app unstable-plaque bash scripts/run_all.sh
```

R 4.5.2: limma 3.64.3, edgeR 4.6.3, mixOmics 6.32.0, logistf 1.26.1, brglm2 1.1.0, pROC 1.19.0.1.

## Data

Patient data are not publicly available; available from the corresponding author on reasonable request.
Expected layout:

```
data/raw/miRNA/                  miRDeep2 miRNAs_expressed_all_samples_*.csv, Combined_Sample_IDs_plaque_stability.csv
data/processed/mirna/            CAD_countData.txt, CAD_kept_data.txt (108 patients)
data/processed/clinical/         CAD_meta_missing*.csv, stability_meta_missing.csv, stability_meta_imputed_johnsont_2.csv
data/processed/status/           CAD_status_108.csv, stability_status_{1,early,late}.csv
data/processed/diablo/           tune_{early,late}.RData (saved keepX tuning; re-tuned if absent)
```
