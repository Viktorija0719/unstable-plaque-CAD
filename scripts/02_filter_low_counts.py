#!/usr/bin/env python3
# Keep miRNAs with median count >= 10 in at least one group.

import sys

import pandas as pd


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: python 02_filter_low_counts.py <counts.txt> <status.csv> <medians_out.txt> <kept_out.txt>")

    counts_file, status_file, medians_out, kept_out = sys.argv[1:5]
    counts = pd.read_csv(counts_file, sep="\t", index_col=0)
    status = pd.read_csv(status_file, encoding="utf-8-sig")
    status.columns = status.columns.str.strip().str.lower()
    groups = status.set_index(status["sample"].astype(str).str.strip())["status"]
    groups = groups[groups.index.isin(counts.columns)]

    medians = pd.DataFrame({f"MedianGroup{g}": counts[s.index].median(axis=1)
                            for g, s in groups.groupby(groups)})
    keep = (medians >= 10).any(axis=1)

    medians[keep].to_csv(medians_out, sep="\t", index_label="GeneID")
    counts[keep].to_csv(kept_out, sep="\t", float_format="%.15g")
    print(f"Kept {keep.sum()} of {len(keep)} miRNAs")


if __name__ == "__main__":
    main()
