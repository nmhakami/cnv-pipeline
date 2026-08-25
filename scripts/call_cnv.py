#!/usr/bin/env python3
"""
call_cnv.py

Turn segmented log2 ratios into integer copy-number calls.

Two things happen here:
  1. Ploidy/scale estimation: search a grid of scale factors and pick the
     one that makes segment ratios land closest to integers. This is the
     same idea used in classic low-pass WGS CNV pipelines (e.g. Baslan et
     al. 2012) to convert "ratio relative to the sample's own mean" into
     an absolute estimated copy number, without a matched normal.
  2. Calling: round the scaled ratio to the nearest integer copy number and
     label it relative to an assumed baseline ploidy (2 = diploid).

A simple sample-level QC metric (MAPD: median absolute pairwise difference
of consecutive bins) is also reported -- a high value means noisy/low-depth
data and calls should be treated cautiously.

Usage:
    python call_cnv.py --segments segments.bed --per-bin per_bin_segmented.bed \
        --sample-name SAMPLE1 --out calls.bed --qc-out qc.tsv
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

SEG_COLUMNS = ["chrom", "start", "end", "num_bins", "seg_mean_log2"]
BIN_COLUMNS = ["chrom", "start", "end", "gc", "count", "ratio",
               "gc_corrected_ratio", "log2_ratio", "seg_mean_log2"]


def estimate_scale(seg_df: pd.DataFrame, min_ploidy: float, max_ploidy: float, baseline_cn: int,
                    step: float = 0.01, parsimony_tolerance: float = 0.15):
    """Grid-search a scale factor that best snaps segment ratios (weighted
    by segment size) onto integers.

    Naively taking the global error minimum is unstable: for any signal,
    doubling (or tripling, ...) the scale often fits *almost* as well simply
    because a denser integer lattice is easier to land on, not because it's
    a better ploidy estimate. This is the same degeneracy real ploidy
    callers (ichorCNA, ASCAT, Sequenza, ...) have to guard against, and they
    guard against it the same way we do here: assume most of a bulk sample's
    genome is actually at the baseline copy number, and prefer the scale
    that puts the most (segment-length-weighted) signal there, using
    fit error only as a tie-breaker among scales that do so equally well.

    NOTE: this "most of the genome is baseline" assumption is reasonable for
    typical bulk/shallow-WGS samples but can fail for heavily rearranged
    single-cell or highly aneuploid genomes -- inspect `ploidy_fit_mse` in
    the QC output and override --min-ploidy/--max-ploidy or the chosen scale
    by hand if a sample looks off.

    Returns (scale, mean_squared_error_at_chosen_scale).
    """
    linear_ratio = 2 ** seg_df["seg_mean_log2"].to_numpy()
    weights = seg_df["num_bins"].to_numpy()
    total_weight = weights.sum()

    grid = np.arange(min_ploidy, max_ploidy + step, step)
    errors = np.empty(len(grid))
    baseline_frac = np.empty(len(grid))
    for i, scale in enumerate(grid):
        scaled = linear_ratio * scale
        errors[i] = np.average((scaled - np.round(scaled)) ** 2, weights=weights)
        baseline_frac[i] = weights[np.round(scaled) == baseline_cn].sum() / total_weight

    best_frac = baseline_frac.max()
    on_plateau = baseline_frac >= best_frac - 1e-9
    # Among scales that put (essentially) the most genome at baseline, break
    # ties by fit error, then by preferring the smallest scale.
    plateau_idx = np.where(on_plateau)[0]
    best_within_plateau = plateau_idx[np.argmin(errors[plateau_idx])]

    # Guard against the plateau tie-break landing on a needlessly large scale
    # when a materially simpler one has statistically indistinguishable error.
    min_err_on_plateau = errors[best_within_plateau]
    acceptable = plateau_idx[errors[plateau_idx] <= min_err_on_plateau * (1 + parsimony_tolerance)]
    chosen_idx = acceptable[0]

    return float(grid[chosen_idx]), float(errors[chosen_idx])


def compute_mapd(bin_df: pd.DataFrame) -> float:
    vals = bin_df["log2_ratio"].dropna().to_numpy()
    if len(vals) < 2:
        return float("nan")
    return float(np.median(np.abs(np.diff(vals))))


def call_segments(seg_df: pd.DataFrame, scale: float, baseline_cn: int,
                   gain_threshold: float, loss_threshold: float) -> pd.DataFrame:
    seg_df = seg_df.copy()
    seg_df["linear_ratio"] = 2 ** seg_df["seg_mean_log2"]
    seg_df["estimated_copy_number"] = seg_df["linear_ratio"] * scale
    seg_df["integer_copy_number"] = seg_df["estimated_copy_number"].round().astype(int).clip(lower=0)

    log2_vs_baseline = np.log2(seg_df["estimated_copy_number"].clip(lower=1e-6) / baseline_cn)

    def label(x):
        if x >= gain_threshold:
            return "GAIN"
        if x <= loss_threshold:
            return "LOSS"
        return "NEUTRAL"

    seg_df["call"] = log2_vs_baseline.apply(label)
    return seg_df


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--segments", required=True, help="Output of segment.py (segments BED)")
    ap.add_argument("--per-bin", required=True, help="Output of segment.py (per-bin long BED)")
    ap.add_argument("--sample-name", required=True)
    ap.add_argument("--baseline-cn", type=int, default=2, help="Assumed baseline (e.g. diploid = 2) [default: %(default)s]")
    ap.add_argument("--min-ploidy", type=float, default=1.5)
    ap.add_argument("--max-ploidy", type=float, default=6.0)
    ap.add_argument("--ploidy-tolerance", type=float, default=0.15,
                     help="Relative error tolerance for the parsimony rule when picking among "
                          "near-equally-good scale factors [default: %(default)s]")
    ap.add_argument("--gain-threshold", type=float, default=0.2,
                     help="log2(estimated_CN / baseline) above which a segment is called GAIN [default: %(default)s]")
    ap.add_argument("--loss-threshold", type=float, default=-0.2,
                     help="log2(estimated_CN / baseline) below which a segment is called LOSS [default: %(default)s]")
    ap.add_argument("--out", required=True, help="Output calls BED")
    ap.add_argument("--qc-out", required=True, help="Output sample QC TSV")
    args = ap.parse_args()

    seg_df = pd.read_csv(args.segments, sep="\t", header=None, names=SEG_COLUMNS)
    bin_df = pd.read_csv(args.per_bin, sep="\t", header=None, names=BIN_COLUMNS)

    scale, fit_error = estimate_scale(seg_df, args.min_ploidy, args.max_ploidy, args.baseline_cn,
                                       parsimony_tolerance=args.ploidy_tolerance)
    mapd = compute_mapd(bin_df)

    calls = call_segments(seg_df, scale, args.baseline_cn, args.gain_threshold, args.loss_threshold)
    calls.insert(0, "sample", args.sample_name)
    calls.to_csv(args.out, sep="\t", index=False, float_format="%.4f")

    n_gain = int((calls["call"] == "GAIN").sum())
    n_loss = int((calls["call"] == "LOSS").sum())
    n_seg = len(calls)

    qc = pd.DataFrame([{
        "sample": args.sample_name,
        "n_segments": n_seg,
        "n_gain": n_gain,
        "n_loss": n_loss,
        "n_bins": int(bin_df.shape[0]),
        "estimated_scale_ploidy": round(scale, 3),
        "ploidy_fit_mse": round(fit_error, 5),
        "mapd_noise": round(mapd, 5),
    }])
    qc.to_csv(args.qc_out, sep="\t", index=False)

    print(f"[call_cnv] {args.sample_name}: {n_seg} segments ({n_gain} gain, {n_loss} loss), "
          f"estimated scale {scale:.2f}, MAPD {mapd:.4f}", file=sys.stderr)


if __name__ == "__main__":
    main()
