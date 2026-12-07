#!/usr/bin/env python3
# Heatmap of miRNA-clinical correlations (Figure 1).

import argparse

import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd

RENAME = {
    "Age": "Age", "Sex": "Sex", "BMI": "BMI", "WBC": "WBC", "RBC": "RBC", "HGB": "HGB", "HCT": "HCT", "PLT": "PLT",
    "NE_abs": "NE abs", "LY_abs": "LY abs", "MO_abs": "MO abs", "Eo_Abs": "Eo Abs",
    "Total_cholesterol": "Total Cholesterol", "LDL": "LDL", "HDL": "HDL", "TG": "TG", "Creatinine": "Creatinine",
    "ALAT": "ALAT", "ASAT": "ASAT", "Glucose": "Glucose", "HbA1c": "HbA1c",
    "Target_fibrotic": "Fibrotic tissue", "Target_lipidic": "Lipidic tissue", "Target_necrotic": "Necrotic tissue",
    "Target_Calcific": "Calcific tissue", "Plaque_necrolipidic_tissue": "Necrolipidic tissue",
    "Smoking_1": "Smoking", "Smoking_2": "Quitted smoking", "Positive_family_history": "Positive family history",
    "Art_hipert": "Arterial Hypertension", "Previous_PCI": "Previous PCI", "Previous_MI": "Previous MI",
    "Congestive_heart_failure": "Congestive heart failure",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--abs-threshold", type=float, default=0.25)
    ap.add_argument("--p", type=float, default=0.05)
    args = ap.parse_args()

    df = pd.read_csv(args.input)
    df["Variable1"] = df["Variable1"].replace(RENAME)
    df["Variable2"] = df["Variable2"].str.replace("hsa-", "", n=1)
    df = df[(df["p.value"] < args.p) & (df["Correlation Coefficient"].abs() > args.abs_threshold)]

    hm = df.pivot(index="Variable2", columns="Variable1", values="Correlation Coefficient")
    cols = [v for v in RENAME.values() if v in hm.columns]
    hm = hm.reindex(columns=cols + sorted(set(hm.columns) - set(cols)))

    cmap = LinearSegmentedColormap.from_list("custom", ["#8e82fe", "white", "#ef4026"])
    plt.figure(figsize=(max(6, hm.shape[1] * 0.5), max(7, hm.shape[0] * 0.3)))
    sns.heatmap(hm, cmap=cmap, vmin=-0.4, vmax=0.4, linewidths=0.5,
                cbar_kws={"label": "Correlation Coefficient (r)"})
    plt.xlabel("Clinical Variables", fontsize=12)
    plt.ylabel("miRNAs", fontsize=12)
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig(args.output, dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
