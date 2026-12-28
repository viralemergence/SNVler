# SNVler

SNVler is a Python package and command-line pipeline for assembling segmented or non-segmented viral genomes from Nanopore, Illumina, or PacBio reads. It handles read QC and trimming, platform-aware mapping with `minimap2`, amplicon primer soft-clipping, consensus calling, primer-dropout reporting, and per-segment mapping reports.

It works with any viral reference (single FASTA or multi-record FASTA, plain or `.gz`), with or without primer BED files (none for shotgun/capture, one combined BED across segments, or one BED per segment, 4–7 columns). The package can be used from a terminal, a Python script, or a notebook.

## Requirements

SNVler installs these Python dependencies with `pip`:

- Biopython
- openpyxl
- pandas

CSV batch runs and standard assembly commands use Python's standard library at startup; `pandas`, `openpyxl`, and Biopython are only imported when reading Excel tables or building primer BED files.

When a C++17 compiler and `zlib` headers are available during installation, SNVler compiles a native C++17 extension (`snvler._native`) that streams `minimap2` SAM output directly into primer soft-clipping, pileup, consensus calling, depth summaries, and primer-dropout reports. If the extension is not compiled, SNVler falls back to `samtools` and `ivar`.

External command-line tools on `PATH`:

- Required: `minimap2` (plus `samtools` and `ivar` when using `--engine ivar` or when `snvler._native` is not compiled; `samtools` is also needed when `--keep-bams` is set)
- Optional fast QC tools: `chopper` (Nanopore) and `fastp` (Illumina); built-in QC (`--qc-tool builtin`) works without external QC binaries
- Optional legacy QC tools: `nanoQC` and `porechop` (for `--qc-tool legacy`)

A Conda/Bioconda environment is the simplest way to install the compiler and external tools:

```bash
conda create -n snvler python=3.11 -y
conda activate snvler
conda install -c conda-forge -c bioconda cxx-compiler zlib minimap2 samtools ivar fastp chopper -y
```

Add `nanoqc porechop` to that command if you want the legacy Nanopore QC backend.

## Installation

For local development:

```bash
python -m pip install -e ".[dev]"
```

From GitHub:

```bash
python -m pip install "git+https://github.com/viralemergence/SNVler.git"
```

After installation, check the native extension and external tools:

```bash
snvler doctor
```

`snvler doctor` prints whether `snvler._native` was compiled, checks `minimap2`, `samtools`, and `ivar`, and lists available QC backends (`builtin`, `chopper`, `fastp`, and legacy `nanoQC`/`porechop`). Missing optional QC tools do not cause a non-zero exit code; `snvler doctor` only exits with status 1 if `minimap2` is missing, or if `samtools` or `ivar` is missing when the native extension is unavailable.

## Quick Tutorial

An example Nanopore amplicon dataset from a Pacific Northwest Sin Nombre virus sample (`PEMA_180`) is included in `examples/tutorial_SNV_PEMA_180.fastq.gz`. To assemble all three segments (L, M, S) with the bundled references and primer BEDs:

```bash
snvler assemble \
  --input examples/tutorial_SNV_PEMA_180.fastq.gz \
  --platform ont \
  --references Reference/NM11_LRef.fasta Reference/NM11_MRef.fasta Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_L_primers.bed Primers/SNV_M_primers.bed Primers/SNV_S_primers.bed \
  --output Results/tutorial_run
```

This writes consensus FASTAs under `Results/tutorial_run/Consensus/`, QC metrics under `QCReports/`, and mapping plus primer-dropout reports under `Reports/`.

## Command-Line Usage

Assemble a single- or multi-segment virus from separate reference FASTAs (or pass one multi-record FASTA such as an 8-segment influenza file with `--references flu_8seg.fasta`, plain or `.gz`, and either one shared BED, per-segment BEDs, or no `--primer-bed` for shotgun/capture reads):

```bash
snvler assemble \
  --input sample.fastq.gz \
  --platform ont \
  --references Reference/NM11_LRef.fasta Reference/NM11_MRef.fasta Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_L_primers.bed Primers/SNV_M_primers.bed Primers/SNV_S_primers.bed \
  --threads 4 \
  --output Results/sample
```

Supported `--platform` values are `ont` (or `nanopore`), `illumina` (or `illumina-single`), `illumina-paired`, `pacbio-hifi`, and `pacbio`.

For Illumina single-end reads, use minimap2's short-read preset:

```bash
snvler assemble \
  --input sample.fastq.gz \
  --platform illumina \
  --references Reference/NM11_LRef.fasta Reference/NM11_MRef.fasta Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_L_primers.bed Primers/SNV_M_primers.bed Primers/SNV_S_primers.bed \
  --threads 4 \
  --output Results/sample
```

For Illumina paired-end reads, pass R1 and R2 together:

```bash
snvler assemble \
  --input sample_R1.fastq.gz sample_R2.fastq.gz \
  --platform illumina-paired \
  --references Reference/NM11_LRef.fasta Reference/NM11_MRef.fasta Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_L_primers.bed Primers/SNV_M_primers.bed Primers/SNV_S_primers.bed \
  --threads 4 \
  --output Results/sample
```

Preview commands without running external tools:

```bash
snvler assemble \
  --input examples/tutorial_SNV_PEMA_180.fastq.gz \
  --references Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_S_primers.bed \
  --skip-qc \
  --dry-run \
  --output Results/dryrun
```

Assemble samples listed in a CSV or Excel file:

```bash
snvler batch \
  --samplefile samples.xlsx \
  --col sample \
  --base-path Reads \
  --references Reference/NM11_LRef.fasta Reference/NM11_MRef.fasta Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_L_primers.bed Primers/SNV_M_primers.bed Primers/SNV_S_primers.bed \
  --output Results
```

For paired-end Illumina batch runs, use a table with R1 and R2 columns:

```bash
snvler batch \
  --samplefile illumina_samples.csv \
  --r1-col r1 \
  --r2-col r2 \
  --platform illumina-paired \
  --references Reference/NM11_LRef.fasta Reference/NM11_MRef.fasta Reference/NM11_SRef.fasta \
  --primer-bed Primers/SNV_L_primers.bed Primers/SNV_M_primers.bed Primers/SNV_S_primers.bed \
  --output Results
```

### Engine, QC, Consensus, and Performance Options

`--engine {auto,native,ivar}` chooses the assembly backend. The default `auto` uses the compiled C++17 streaming engine when available and falls back to `ivar` otherwise. In native mode, intermediate BAM files are skipped by default (`--no-bams`); pass `--keep-bams` if you want sorted and indexed BAM files written to disk.

`--qc-tool {auto,builtin,chopper,fastp,legacy}` selects read QC and trimming. The default `auto` picks a fast backend for the active platform (`chopper` or `builtin` for ONT, `fastp` or `builtin` for Illumina). Pass `--skip-qc` to skip read filtering.

Consensus calling applies depth and base-quality filters by default:

- Standard defaults: `--min-depth 5`, `--min-freq 0.6`, `--min-indel-freq 0.6`, `--min-qual 10`, `--min-trimmed-len 30`, `--max-depth 100000`
- With `--stringent`: `--min-depth 10`, `--min-freq 0.75`, `--min-indel-freq 0.75`, `--min-qual 15`
- Any explicit threshold flag overrides the preset value

For multi-segment references, combined-reference mapping is enabled automatically (`--combined-reference` / `--no-combined-reference`), and minimap2 `.mmi` index caching is on by default (`--use-index` / `--no-index`). During `snvler batch`, all samples share one index cache directory (`--index-dir`, defaulting to `<output>/.snvler_indexes`), and `--jobs` and `--threads` are budgeted from available CPU cores unless specified explicitly. `--report-mode {auto,flagstat,idxstats}` defaults to `auto`, which uses in-memory streaming counts when running the native engine and falls back to indexed or flagstat counts otherwise.

### Generating Primer BED Files

Generate a 0-based primer BED file from an Excel, CSV, or TSV primer table:

```bash
snvler primers-to-bed \
  --excel-file Primers/Primers_tiling.xlsx \
  --fasta-file Reference/NM11_SRef.fasta \
  --max-mismatches 2 \
  --bed-output Primers/SNV_S_primers.generated.bed
```

`--max-mismatches` defaults to `2` (with IUPAC degenerate-base support) so primers with minor divergence from the reference can still be placed. Set `--max-mismatches 0` to require exact matches.

## Python Usage

```python
from snvler import Segment, assemble_sample

segments = [
    Segment("L", "Reference/NM11_LRef.fasta", "Primers/SNV_L_primers.bed"),
    Segment("M", "Reference/NM11_MRef.fasta", "Primers/SNV_M_primers.bed"),
    Segment("S", "Reference/NM11_SRef.fasta", "Primers/SNV_S_primers.bed"),
]

result = assemble_sample(
    ["sample.fastq"],
    segments,
    "Results/sample",
    platform="ont",
    stringent=True,
    engine="auto",
    qc_tool="auto",
    threads=4,
    index_dir="Results/indexes",
)
```

For paired-end Illumina reads in Python:

```python
result = assemble_sample(
    ["sample_R1.fastq.gz", "sample_R2.fastq.gz"],
    segments,
    "Results/sample",
    platform="illumina-paired",
    threads=4,
)
```

Bundled SNV reference and primer files are also available through `snvler.resources`:

```python
from snvler.resources import data_file

with data_file("reference", "NM11_SRef.fasta") as reference:
    print(reference)
```

## Building the Package

```bash
python -m build
snvler doctor
```

## Docker

Build from the repository root:

```bash
docker build -f src/dockerfile -t snvler .
```

Run the CLI:

```bash
docker run --rm snvler doctor
```
