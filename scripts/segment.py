#!/usr/bin/env python3
"""
segment.py

Segment the GC-corrected, per-bin log2 ratio signal into piecewise-constant
regions using changepoint detection (PELT, via the `ruptures` package).
This plays the same role classic CNV pipelines gave to Circular Binary
Segmentation (CBS): turning a noisy per-bin signal into a small number of
regions with a single representative copy-number ratio each.

Segmentation is run independently per chromosome so that a changepoint is
never forced across a chromosome boundary.

Usage:
    python segment.py --corrected corrected.bed --out segments.bed --long-out per_bin_segmented.bed

segments.bed (one row per segment):
    chrom  start  end  num_bins  seg_mean_log2

per_bin_segmented.bed (one row per bin, segment mean joined back on):
    chrom  start  end  gc  count  ratio  gc_corrected_ratio  log2_ratio  seg_mean_log2
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd
import ruptures as rpt


COLUMNS = ["chrom", "start", "end", "gc", "count", "ratio", "gc_corrected_ratio"]


def segment_chrom(log2_values: np.ndarray, penalty: float, min_size: int) -> np.ndarray:
    """Return an array the same length as log2_values giving each bin's
    segment mean, using PELT changepoint detection with an L2 cost."""
    n = len(log2_values)
    if n < max(2, min_size):
        return np.full(n, np.nanmean(log2_values))

    algo = rpt.Pelt(model="l2", min_size=min_size, jump=1).fit(log2_values.reshape(-1, 1))
    try:
        breakpoints = algo.predict(pen=penalty)
    except Exception:
        # Degenerate/very short/constant signal: treat as one segment.
        breakpoints = [n]

    seg_means = np.empty(n)
    start = 0
    for bp in breakpoints:
        seg_means[start:bp] = np.nanmean(log2_values[start:bp])
        start = bp
    return seg_means


def segment_genome(df: pd.DataFrame, penalty: float, min_size: int) -> pd.DataFrame:
    df = df.copy()
    df["log2_ratio"] = np.log2(df["gc_corrected_ratio"].clip(lower=1e-6))
    df["seg_mean_log2"] = np.nan

    for chrom, idx in df.groupby("chrom", sort=False).groups.items():
        idx = df.loc[idx].sort_values("start").index
        vals = df.loc[idx, "log2_ratio"].to_numpy()
        df.loc[idx, "seg_mean_log2"] = segment_chrom(vals, penalty=penalty, min_size=min_size)

    return df


def collapse_segments(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse consecutive bins that share a segment mean (within
    floating-point tolerance) into one row per segment."""
    rows = []
    for chrom, sub in df.groupby("chrom", sort=False):
        sub = sub.sort_values("start")
        cur_mean = None
        cur_start = None
        cur_end = None
        cur_n = 0
        for _, row in sub.iterrows():
            if cur_mean is None or not np.isclose(row["seg_mean_log2"], cur_mean, atol=1e-9):
                if cur_mean is not None:
                    rows.append((chrom, cur_start, cur_end, cur_n, cur_mean))
                cur_mean = row["seg_mean_log2"]
                cur_start = row["start"]
                cur_n = 0
            cur_end = row["end"]
            cur_n += 1
        if cur_mean is not None:
            rows.append((chrom, cur_start, cur_end, cur_n, cur_mean))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "num_bins", "seg_mean_log2"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corrected", required=True, help="Output of gc_correct.py")
    ap.add_argument("--penalty", type=float, default=8.0,
                     help="PELT penalty; higher = fewer/larger segments [default: %(default)s]")
    ap.add_argument("--min-size", type=int, default=3, help="Minimum bins per segment [default: %(default)s]")
    ap.add_argument("--out", required=True, help="Output segments BED")
    ap.add_argument("--long-out", required=True, help="Output per-bin BED with segment mean joined on")
    args = ap.parse_args()

    df = pd.read_csv(args.corrected, sep="\t", header=None, names=COLUMNS)
    long_df = segment_genome(df, penalty=args.penalty, min_size=args.min_size)
    seg_df = collapse_segments(long_df)

    long_df.to_csv(args.long_out, sep="\t", header=False, index=False, float_format="%.6f")
    seg_df.to_csv(args.out, sep="\t", header=False, index=False, float_format="%.6f")
    print(f"[segment] {len(seg_df)} segments across {long_df['chrom'].nunique()} contigs "
          f"-> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
