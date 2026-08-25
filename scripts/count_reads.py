#!/usr/bin/env python3
"""
count_reads.py

Count sequencing reads per genomic bin from a coordinate-sorted, indexed BAM.
This is the read-depth signal that everything downstream (GC correction,
segmentation, copy-number calling) is built on.

Usage:
    python count_reads.py --bam sample.bam --bins bins.bed --out counts.bed

Output (BED-like, tab-separated, no header):
    chrom  start  end  gc_fraction  count
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict

import pysam


def load_bins(bins_path: str):
    bins_by_chrom: dict[str, list[tuple[int, int, float]]] = defaultdict(list)
    order: list[str] = []
    with open(bins_path) as fh:
        for line in fh:
            chrom, start, end, gc = line.rstrip("\n").split("\t")
            if chrom not in bins_by_chrom:
                order.append(chrom)
            bins_by_chrom[chrom].append((int(start), int(end), float(gc)))
    return bins_by_chrom, order


def count_reads(bam_path: str, bins_by_chrom, min_mapq: int = 20):
    """Count one tally per primary, non-duplicate alignment whose start
    position falls in a bin. Bins are assumed uniform width (except
    possibly the last bin per contig), so we can use simple integer
    division to find the containing bin instead of a per-read search."""
    bam = pysam.AlignmentFile(bam_path, "rb")
    counts_by_chrom = {chrom: [0] * len(bins) for chrom, bins in bins_by_chrom.items()}

    total = 0
    kept = 0
    for read in bam.fetch(until_eof=True):
        total += 1
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if read.mapping_quality < min_mapq:
            continue
        chrom = read.reference_name
        if chrom not in bins_by_chrom:
            continue
        bins = bins_by_chrom[chrom]
        bin_size = bins[0][1] - bins[0][0]
        idx = read.reference_start // bin_size
        if idx >= len(bins):
            idx = len(bins) - 1
        counts_by_chrom[chrom][idx] += 1
        kept += 1
    bam.close()
    print(f"[count_reads] {kept}/{total} alignments counted (min MAPQ {min_mapq}, "
          f"primary/non-dup only)", file=sys.stderr)
    return counts_by_chrom


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="Coordinate-sorted, indexed BAM")
    ap.add_argument("--bins", required=True, help="Bins BED from make_bins.py")
    ap.add_argument("--min-mapq", type=int, default=20, help="Minimum mapping quality to count a read [default: %(default)s]")
    ap.add_argument("--out", required=True, help="Output BED path: chrom start end gc count")
    args = ap.parse_args()

    bins_by_chrom, order = load_bins(args.bins)
    counts_by_chrom = count_reads(args.bam, bins_by_chrom, min_mapq=args.min_mapq)

    n = 0
    with open(args.out, "w") as out:
        for chrom in order:
            for (start, end, gc), count in zip(bins_by_chrom[chrom], counts_by_chrom[chrom]):
                out.write(f"{chrom}\t{start}\t{end}\t{gc:.6f}\t{count}\n")
                n += 1
    print(f"[count_reads] wrote counts for {n} bins to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
