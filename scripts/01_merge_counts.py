#!/usr/bin/env python3
# Merge miRDeep2 per-sample outputs into a miRNA x sample count matrix.
# Redundant precursors of the same mature miRNA are averaged.

import glob
import os
import sys

import pandas as pd


def main():
    if len(sys.argv) != 4:
        sys.exit("Usage: python 01_merge_counts.py <mirdeep2_dir> <sample_ids.csv> <output.txt>")

    in_dir, id_file, out_file = sys.argv[1:4]
    ids = pd.read_csv(id_file).iloc[:, :2]
    id_map = dict(zip(ids.iloc[:, 0].astype(str).str.strip(), ids.iloc[:, 1].astype(str).str.strip()))

    rows = []
    for f in sorted(glob.glob(os.path.join(in_dir, "miRNAs_expressed_all_samples_*.csv"))):
        cegat_id = os.path.basename(f).split(".")[0].split("_")[-1].replace("miRNA", "")
        if cegat_id not in id_map:
            continue
        d = pd.read_csv(f, sep="\t")
        rows.append(pd.DataFrame({"miRNA": d.iloc[:, 0], "sample": id_map[cegat_id],
                                  "count": d.iloc[:, 1].astype(float)}))

    df = pd.concat(rows)
    mat = df.groupby(["miRNA", "sample"])["count"].mean().unstack("sample")
    mat = mat.reindex(sorted(mat.columns), axis=1).sort_index()
    mat.index.name = "miRNA"
    mat.to_csv(out_file, sep="\t", float_format="%.15g")
    print(f"Saved: {out_file} ({mat.shape[0]} miRNAs x {mat.shape[1]} samples)")


if __name__ == "__main__":
    main()
