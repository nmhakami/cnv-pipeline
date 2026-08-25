# CNV Pipeline

A pipeline for calling copy number variants (CNVs) from low-pass/shallow
whole-genome sequencing data. It bins the genome, counts reads per bin,
corrects for GC content bias, segments the corrected signal, and calls
integer copy numbers from the segments.

## Pipeline stages

1. `scripts/make_bins.py` — tiles the reference genome into fixed-size bins and computes GC content per bin
2. `scripts/count_reads.py` — counts primary, non-duplicate, high-MAPQ reads per bin from a BAM
3. `scripts/gc_correct.py` — fits and removes the GC-vs-coverage bias curve (LOWESS)
4. `scripts/segment.py` — changepoint segmentation (PELT, via `ruptures`) of the corrected log2 ratio, per chromosome
5. `scripts/call_cnv.py` — grid-searches a ploidy/scale factor, rounds segments to integer copy number, calls GAIN/LOSS/NEUTRAL
6. `scripts/plot_genome.py` — genome-wide profile plot (per-bin ratio + segment means)

Everything's orchestrated by the `Snakefile`, driven by `config/config.yaml`.

## Usage

Point `reference_fasta` and `samples` in `config/config.yaml` at an aligned, sorted, indexed BAM (this pipeline starts from an aligned BAM — it doesn't do alignment itself), then:

```bash
conda env create -f envs/cnv.yaml   # or: pip install -r requirements.txt
conda activate cnv-pipeline

snakemake --configfile config/config.yaml --cores 4
```

Outputs land in `results/<sample>/`: `calls.bed` (segment calls), `profile.png` (genome-wide plot), and `qc.tsv` (ploidy estimate, noise score, segment count). `results/qc_summary.tsv` combines QC across samples.
