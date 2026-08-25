#!/usr/bin/env python3
"""
make_bins.py

Tile a reference genome into fixed-size bins and annotate each bin with its
GC content. This is the first step of the CNV pipeline: every downstream
read-depth signal is aggregated into these bins.

Usage:
    python make_bins.py --fasta ref.fa --bin-size 50000 --out bins.bed

Output (BED-like, tab-separated, no header):
    chrom  start  end  gc_fraction
"""
from __future__ import annotations

import argparse
import sys

import pysam


def compute_gc_fraction(seq: str) -> float:
    """Fraction of A/C/G/T bases in `seq` that are G or C. N bases are
    excluded from the denominator; a window that is all N returns NaN."""
    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")
    at = seq.count("A") + seq.count("T")
    total = gc + at
    if total == 0:
        return float("nan")
    return gc / total


def make_bins(fasta_path: str, bin_size: int, skip_contigs_over: int | None = None):
    fasta = pysam.FastaFile(fasta_path)
    bins = []
    for chrom, length in zip(fasta.references, fasta.lengths):
        if skip_contigs_over is not None and length < skip_contigs_over:
            # `skip_contigs_over` is (ab)used as a minimum-length filter to
            # drop tiny decoy/unplaced contigs; see --min-contig-length.
            continue
        start = 0
        while start < length:
            end = min(start + bin_size, length)
            seq = fasta.fetch(chrom, start, end)
            gc = compute_gc_fraction(seq)
            bins.append((chrom, start, end, gc))
            start = end
    fasta.close()
    return bins


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="Indexed reference FASTA (.fa.fai must exist or be creatable)")
    ap.add_argument("--bin-size", type=int, default=50_000, help="Bin width in bp [default: %(default)s]")
    ap.add_argument("--min-contig-length", type=int, default=0,
                     help="Skip contigs shorter than this (e.g. to drop unplaced scaffolds) [default: %(default)s]")
    ap.add_argument("--out", required=True, help="Output BED path: chrom start end gc")
    args = ap.parse_args()

    bins = make_bins(args.fasta, args.bin_size, skip_contigs_over=args.min_contig_length or None)

    with open(args.out, "w") as out:
        for chrom, start, end, gc in bins:
            out.write(f"{chrom}\t{start}\t{end}\t{gc:.6f}\n")

    print(f"[make_bins] wrote {len(bins)} bins ({args.bin_size} bp) to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
