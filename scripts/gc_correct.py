#!/usr/bin/env python3
"""
gc_correct.py

Correct GC-content bias in read-depth data. Sequencing coverage is not
uniform across the genome even for a perfectly diploid sample: PCR and
library-prep steps systematically under- or over-represent bins based on
their GC content. We fit a LOWESS curve of coverage ratio vs. GC fraction
and divide it out, following the standard approach used by shallow-WGS CNV
tools (e.g. Baslan et al. 2012, Nat Protoc; CNVkit).

Usage:
    python gc_correct.py --counts counts.bed --out corrected.bed

Output (BED-like, tab-separated, no header):
    chrom  start  end  gc  count  ratio  gc_corrected_ratio
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess


COLUMNS = ["chrom", "start", "end", "gc", "count"]


def gc_correct(df: pd.DataFrame, frac: float = 0.05) -> pd.DataFrame:
    df = df.copy()
    # +1 pseudocount avoids divide-by-zero / log(0) for empty bins.
    raw_ratio = (df["count"] + 1) / (df["count"] + 1).mean()
    df["ratio"] = raw_ratio

    valid = df["gc"].notna() & (df["ratio"] > 0)
    smoothed = lowess(
        np.log(df.loc[valid, "ratio"]),
        df.loc[valid, "gc"],
        frac=frac,
        return_sorted=False,
    )
    correction = pd.Series(index=df.index, dtype=float)
    correction.loc[valid] = smoothed
    correction = correction.fillna(0.0)  # bins with unknown GC: no correction applied

    df["gc_corrected_ratio"] = np.exp(np.log(df["ratio"]) - correction)
    return df


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True, help="Output of count_reads.py")
    ap.add_argument("--frac", type=float, default=0.05, help="LOWESS smoothing fraction [default: %(default)s]")
    ap.add_argument("--out", required=True, help="Output BED path")
    args = ap.parse_args()

    df = pd.read_csv(args.counts, sep="\t", header=None, names=COLUMNS)
    corrected = gc_correct(df, frac=args.frac)
    corrected.to_csv(args.out, sep="\t", header=False, index=False, float_format="%.6f")
    print(f"[gc_correct] wrote {len(corrected)} GC-corrected bins to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
