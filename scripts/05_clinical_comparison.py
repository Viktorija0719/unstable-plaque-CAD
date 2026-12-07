#!/usr/bin/env python3
# Compare clinical variables between two groups (status 0 vs 1).
# Continuous: Shapiro-Wilk -> Welch t-test (mean +/- SD) or Mann-Whitney U (median, IQR).
# Categorical: Fisher's exact (2x2) or chi-squared.

import argparse

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact, mannwhitneyu, shapiro, ttest_ind

CONTINUOUS = [
    "PRS", "Age", "Weight", "Height", "BMI", "Pack_years", "WBC", "RBC", "HGB", "HCT", "PLT",
    "NE_abs", "LY_abs", "MO_abs", "Eo_Abs", "Total_cholesterol", "LDL", "HDL", "TG",
    "Creatinine", "ALAT", "ASAT", "Glucose", "HbA1c", "LAD_stenosis", "LCX_stenosis", "RCA_stenosis",
    "Target_fibrotic", "Target_lipidic", "Target_necrotic", "Target_Calcific", "Plaque_necrolipidic_tissue",
    "Dist_fibrotic", "Dist_lipidic", "Dist_necrotic", "Dist_calcific",
    "Statin_dosage_at_discharge", "Ezetimibe_at_discharge",
]

CATEGORICAL = [
    "Sex", "Smoking_1", "Smoking_2", "Positive_family_history", "Art_hipert", "Congestive_heart_failure",
    "Previous_PCI", "Previous_MI", "Aspirin", "P2Y12", "Statins", "Ezetimib", "Ranolazine", "BAB", "ACEi",
    "ARB", "CaCB", "Nitrates", "Aldost_antag", "Metabolic_drugs", "Diuretics",
    "Aspirin_at_discharge", "Clopidogrel_at_discharge", "Ticagrelor_at_discharge",
    "Beta_blocker_at_discharge", "Ivabradin_at_discharge", "ACEi_at_discharge", "ARB_at_discharge",
    "CaCBlocker_at_discharge", "Statin_dosage", "Statins_at_discharge",
]


def summary(x, normal):
    x = x.dropna().to_numpy()
    if normal:
        return f"{np.mean(x):.2f} ± {np.std(x, ddof=1):.2f}"
    q1, q3 = np.percentile(x, [25, 75])
    return f"{np.median(x):.2f} (IQR: {q3 - q1:.2f})"


def compare_continuous(df, col):
    g0 = df.loc[df["status"] == 0, col].dropna()
    g1 = df.loc[df["status"] == 1, col].dropna()
    if len(g0) < 3 or len(g1) < 3:
        return {"Variable": col, "Test": "NA", "p-value": np.nan, "Summary": "Insufficient data"}

    normal = shapiro(g0)[1] > 0.05 and shapiro(g1)[1] > 0.05
    if normal:
        p, test = ttest_ind(g0, g1, equal_var=False)[1], "t-test"
    else:
        p, test = mannwhitneyu(g0, g1, alternative="two-sided")[1], "Mann-Whitney U"
    return {"Variable": col, "Test": test, "p-value": float(p),
            "Summary": f"status 0: {summary(g0, normal)} | status 1: {summary(g1, normal)}"}


def compare_categorical(df, col):
    tab = pd.crosstab(df["status"], df[col])
    if tab.empty or tab.shape[0] != 2:
        return {"Variable": col, "Test": "NA", "p-value": np.nan, "Summary": "Insufficient data"}
    if tab.shape == (2, 2):
        p, test = fisher_exact(tab)[1], "Fisher's exact"
    else:
        p, test = chi2_contingency(tab)[1], "Chi-sq"
    return {"Variable": col, "Test": test, "p-value": float(p), "Summary": tab.to_dict()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--status", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    clin = pd.read_csv(args.clinical)
    status = pd.read_csv(args.status, encoding="utf-8-sig")
    status["status"] = pd.to_numeric(status["status"], errors="coerce")
    df = clin.merge(status, on="sample", how="inner")

    res = [compare_continuous(df, c) for c in CONTINUOUS if c in df.columns]
    res += [compare_categorical(df, c) for c in CATEGORICAL if c in df.columns]
    pd.DataFrame(res).to_csv(args.output, index=False)
    print(f"Saved: {args.output}")


if __name__ == "__main__":
    main()
