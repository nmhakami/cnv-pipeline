#!/usr/bin/env python3
"""
plot_genome.py

Render a genome-wide copy-number profile: per-bin GC-corrected log2 ratio
as points, segment means as a line, chromosome boundaries as vertical
guides. This is the standard "CNV profile plot" produced by every
read-depth CNV pipeline for quick visual QC.

Usage:
    python plot_genome.py --per-bin per_bin_segmented.bed --sample-name SAMPLE1 --out profile.png
"""
from __future__ import annotations

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BIN_COLUMNS = ["chrom", "start", "end", "gc", "count", "ratio",
               "gc_corrected_ratio", "log2_ratio", "seg_mean_log2"]


def add_genome_coordinates(df: pd.DataFrame) -> tuple[pd.DataFrame, list[tuple[str, int, int]]]:
    """Add an `abspos` column (cumulative genome-wide position) and return
    per-chromosome (name, start_abspos, end_abspos) spans for axis labels."""
    df = df.copy()
    offsets = {}
    spans = []
    running = 0
    for chrom, sub in df.groupby("chrom", sort=False):
        offsets[chrom] = running
        span_start = running
        running += int(sub["end"].max())
        spans.append((chrom, span_start, running))
    df["abspos"] = df.apply(lambda r: offsets[r["chrom"]] + (r["start"] + r["end"]) / 2, axis=1)
    return df, spans


def plot(df: pd.DataFrame, sample_name: str, out_path: str):
    df, spans = add_genome_coordinates(df)

    fig, ax = plt.subplots(figsize=(12, 4))
    ax.scatter(df["abspos"], df["log2_ratio"], s=4, color="#B0B0B0", alpha=0.6, label="per-bin ratio")
    ax.plot(df["abspos"], df["seg_mean_log2"], color="#0033AA", linewidth=1.5, label="segment mean")

    for _, start, _ in spans[1:]:
        ax.axvline(start, color="grey", linewidth=0.5, linestyle="--")
    ax.axhline(0, color="black", linewidth=0.5)

    mids = [(s + e) / 2 for _, s, e in spans]
    labels = [name for name, _, _ in spans]
    ax.set_xticks(mids)
    ax.set_xticklabels(labels, fontsize=8)

    ax.set_ylabel("log2(ratio)")
    ax.set_title(f"CNV profile: {sample_name}")
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--per-bin", required=True, help="Output of segment.py (per-bin long BED)")
    ap.add_argument("--sample-name", required=True)
    ap.add_argument("--out", required=True, help="Output PNG path")
    args = ap.parse_args()

    df = pd.read_csv(args.per_bin, sep="\t", header=None, names=BIN_COLUMNS)
    plot(df, args.sample_name, args.out)
    print(f"[plot_genome] wrote {args.out}")


if __name__ == "__main__":
    main()
