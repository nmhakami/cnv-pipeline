"""
CNV pipeline — read-depth-based copy-number calling from BAM files.

Pipeline stages (see scripts/ for details on each):
    1. make_bins   — tile the reference genome into fixed-size, GC-annotated bins
    2. count_reads — count aligned reads per bin, per sample
    3. gc_correct  — remove GC-content bias from the per-bin read counts
    4. segment     — changepoint-based segmentation of the corrected signal
    5. call_cnv    — ploidy estimation + integer copy-number calling
    6. plot_genome — genome-wide profile plot per sample

Run:
    snakemake --configfile config/config.yaml --cores 4
"""

configfile: "config/config.yaml"

OUTDIR = config["output_dir"]
SAMPLES = config["samples"]
BIN_SIZE = config["bin_size"]

seg_cfg = config["segmentation"]
call_cfg = config["calling"]


rule all:
    input:
        expand(f"{OUTDIR}/{{sample}}/calls.bed", sample=SAMPLES),
        expand(f"{OUTDIR}/{{sample}}/profile.png", sample=SAMPLES),
        f"{OUTDIR}/qc_summary.tsv",


rule make_bins:
    input:
        fasta=config["reference_fasta"],
    output:
        bins=f"{OUTDIR}/bins.bed",
    params:
        bin_size=BIN_SIZE,
        min_contig=config["min_contig_length"],
    shell:
        "python scripts/make_bins.py --fasta {input.fasta} --bin-size {params.bin_size} "
        "--min-contig-length {params.min_contig} --out {output.bins}"


rule count_reads:
    input:
        bam=lambda wc: SAMPLES[wc.sample],
        bins=f"{OUTDIR}/bins.bed",
    output:
        counts=f"{OUTDIR}/{{sample}}/counts.bed",
    params:
        min_mapq=config["min_mapq"],
    shell:
        "python scripts/count_reads.py --bam {input.bam} --bins {input.bins} "
        "--min-mapq {params.min_mapq} --out {output.counts}"


rule gc_correct:
    input:
        counts=f"{OUTDIR}/{{sample}}/counts.bed",
    output:
        corrected=f"{OUTDIR}/{{sample}}/corrected.bed",
    params:
        frac=config["gc_correction_frac"],
    shell:
        "python scripts/gc_correct.py --counts {input.counts} --frac {params.frac} --out {output.corrected}"


rule segment:
    input:
        corrected=f"{OUTDIR}/{{sample}}/corrected.bed",
    output:
        segments=f"{OUTDIR}/{{sample}}/segments.bed",
        per_bin=f"{OUTDIR}/{{sample}}/per_bin_segmented.bed",
    params:
        penalty=seg_cfg["penalty"],
        min_size=seg_cfg["min_size"],
    shell:
        "python scripts/segment.py --corrected {input.corrected} --penalty {params.penalty} "
        "--min-size {params.min_size} --out {output.segments} --long-out {output.per_bin}"


rule call_cnv:
    input:
        segments=f"{OUTDIR}/{{sample}}/segments.bed",
        per_bin=f"{OUTDIR}/{{sample}}/per_bin_segmented.bed",
    output:
        calls=f"{OUTDIR}/{{sample}}/calls.bed",
        qc=f"{OUTDIR}/{{sample}}/qc.tsv",
    params:
        sample_name=lambda wc: wc.sample,
        baseline_cn=call_cfg["baseline_cn"],
        min_ploidy=call_cfg["min_ploidy"],
        max_ploidy=call_cfg["max_ploidy"],
        ploidy_tolerance=call_cfg["ploidy_tolerance"],
        gain=call_cfg["gain_threshold"],
        loss=call_cfg["loss_threshold"],
    shell:
        "python scripts/call_cnv.py --segments {input.segments} --per-bin {input.per_bin} "
        "--sample-name {params.sample_name} --baseline-cn {params.baseline_cn} "
        "--min-ploidy {params.min_ploidy} --max-ploidy {params.max_ploidy} "
        "--ploidy-tolerance {params.ploidy_tolerance} "
        "--gain-threshold {params.gain} --loss-threshold {params.loss} "
        "--out {output.calls} --qc-out {output.qc}"


rule plot_genome:
    input:
        per_bin=f"{OUTDIR}/{{sample}}/per_bin_segmented.bed",
    output:
        png=f"{OUTDIR}/{{sample}}/profile.png",
    params:
        sample_name=lambda wc: wc.sample,
    shell:
        "python scripts/plot_genome.py --per-bin {input.per_bin} --sample-name {params.sample_name} --out {output.png}"


rule aggregate_qc:
    input:
        qc=expand(f"{OUTDIR}/{{sample}}/qc.tsv", sample=SAMPLES),
    output:
        summary=f"{OUTDIR}/qc_summary.tsv",
    run:
        import pandas as pd
        frames = [pd.read_csv(f, sep="\t") for f in input.qc]
        pd.concat(frames, ignore_index=True).to_csv(output.summary, sep="\t", index=False)
