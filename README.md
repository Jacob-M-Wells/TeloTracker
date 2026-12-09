<p align="center"><img src="images/telotracker_banner_v1.png" alt="TeloTracker" width="70%"></p>



# TeloTracker
A pipeline for long-read sequencing data of yeast telomeres.

`TeloTracker` is a Python package designed to track and visualize long read sequencing data (Oxford Nanopore Technology (ONT) and PacBio) sequencing of yeast telomeres. `TeloTracker` was specifically developed to track and analyze the development of Alternative Lengthening of Telomeres in yeast, but the program can be appied/adapted to follow the dynamics of yeast telomeres in general.

## Installation
To install `TeloTracker`, you can clone this repository by running the command below.

```bash
git clone https://github.com/Jacob-M-Wells/TeloTracker.git
cd TeloTracker
```

### Installing with conda (Recommended)
```bash
conda env create -n telotracker -f environment.yml
conda activate telotracker
```

## Installing Dorado (Required if doing basecalling)

[Dorado](https://github.com/nanoporetech/dorado) is a high-performance, open source basecaller for Oxford Nanopore reads. Dorado can be run with a docker container or installed locally.

Dorado must be used to basecall (rather than using MinKnow), as basecalling without trimming adapters/barcode sequences is required.

📝 Detailed instructions and usage examples are available in the [Dorado documentation](https://dorado-docs.readthedocs.io/en/latest/).

#### Option 1. Run with Docker Container (using singularity)
📦 Download the latest release for your platform from the [Dorado Docker Releases page](https://hub.docker.com/r/nanoporetech/dorado/tags).
```bash
singularity pull dorado.sif docker://nanoporetech/dorado:latest
singularity exec dorado.sif dorado --help
```

#### Option 2. Run with local installation
📦 Download the latest release for your platform from the [Dorado GitHub Releases page](https://github.com/nanoporetech/dorado/releases).
The current version as of 03/13/2025: Dorado 0.9.1 @ https://cdn.oxfordnanoportal.com/software/analysis/dorado-0.9.1-linux-x64.tar.gz
```bash
wget https://cdn.oxfordnanoportal.com/software/analysis/dorado-0.9.1-linux-x64.tar.gz
gunzip https://cdn.oxfordnanoportal.com/software/analysis/dorado-0.9.1-linux-x64.tar.gz
tar -xvf https://cdn.oxfordnanoportal.com/software/analysis/dorado-0.9.1-linux-x64.tar.gz
mv dorado-0.9.1-linux-x64/ ~/bin/
ln -s ~/bin/dorado-0.9.1-linux-x64/bin/dorado ~/bin/dorado
source ~/.bashrc
dorado --help
```

## Overview

TeloTracker processes long-read sequencing data (tested with ONT and PacBio) to analyze reads for telomere and sub-telomere features. Run telotracker with `telomere_analysis.sh`

Running `telomere_analysis.sh` begins with a core analysis step that identifies basic telomere features (telomere length and Y' element count). If additional reference files are provided/available, then analysis for recombination will be performed.  

- **`Core Analysis`** : Gets chromosome-end-specific telomere lengths and Y' counts in idividual reads
- **`Recombination Analysis`** : Labels Y' elements, X elements, and their recombination points. Requires additional reference files.

## Requirements

TeloTracker is designed to run on an HPC cluster (tested on the University of Iowa Argon HPC) but can also be run on a local machine. Set the number of CPU threads with the `THREADS` environment variable (see [Configuration](#configuration)).

---

## Quick Start

### 1. Activate the environment

```bash
conda activate telotracker
```

### 2. Run the pipeline

```bash
bash telomere_analysis.sh [--profile NAME] <input> <base_name> <output_dir> <strain_number> [strain_ref_dir]
```

**Examples:**

Telomerase shutoff strains (6991, 7172, 7302) use the default `telomerase_shutoff` profile, so no `--profile` is needed:

```bash
# Core analysis only (steps 0–6)
bash telomere_analysis.sh data/6991_day0_with_selection-subset.fastq.gz 6991_day0 ./results/6991_day0 6991

# Full analysis including recombination (steps 0–10)
bash telomere_analysis.sh data/6991_day0_with_selection-subset.fastq.gz 6991_day0 ./results/6991_day0 6991 references/6991_features
bash telomere_analysis.sh data/7172_day0_with_selection-subset.fastq.gz 7172_day0 ./results/7172_day0 7172 references/7172_features
bash telomere_analysis.sh data/7302_day0_with_selection-subset.fastq.gz 7302_day0 ./results/7302_day0 7302 references/7302_features
```

AM1003-background strains (17 chromosomes; 1003 WT, 2191, 5968, 6098, …) need `--profile 1003`. Recombination analysis (steps 7–10) is not available for this reference, so leave out `strain_ref_dir`:

```bash
bash telomere_analysis.sh --profile 1003 data/1003_with_selection-subset.fastq.gz 1003 ./results/1003 1003
```

Give each sample its own `output_dir`: steps 7–10 clear and reuse folders inside it, so two samples sharing one `output_dir` can overwrite each other's results.

### 3. Compare samples or mutants (optional)

```bash
python scripts/compare_samples.py --samples samples.tsv --outdir comparisons/pif1 --name pif1 --reference-genotype WT
```

See [Comparing samples](#comparing-samples).

---

## Arguments

| Argument | Required | Description |
|----------|----------|-------------|
| `input` | Yes | Path to input `.bam`, `.fastq`, or `.fastq.gz` file |
| `base_name` | Yes | Sample name used for all output file naming (e.g. `6991_day0`) |
| `output_dir` | Yes | Directory where all outputs will be written |
| `strain_number` | Yes | Strain identifier (e.g. `6991`, `7172`, `7302`, `2191`). Also used to pick the expected Y′ row if `base_name` doesn't contain a strain key. |
| `strain_ref_dir` | No | Path to strain-specific reference directory for steps 7–10 (e.g. `references/6991_features`). Omit or pass `none` to run core analysis only. |
| `--profile NAME` | No | Reference profile (default `telomerase_shutoff`). A name from `references/profiles/` or a path to a `.conf` file. The `PROFILE` environment variable also works. |

---

## Configuration

`THREADS` (default `80`) sets CPU threads for BLAST and Porechop: `THREADS=32 bash telomere_analysis.sh ...`

Everything specific to a reference genome is set by a **reference profile**.

## Reference profiles

A profile is a small bash file in `references/profiles/` that `telomere_analysis.sh` loads with `--profile`. The chromosome ends analysed are taken from the anchor names in the profile's anchor FASTA, so references with any number of chromosomes work (e.g. 17 for AM1003).

| Profile | Use for | Anchors | Anchor BLAST | Read pre-filter | Fine-trim input | Good telomere | Expected Y′ table |
|---------|---------|---------|--------------|-----------------|-----------------|---------------|-------------------|
| `telomerase_shutoff` (default) | 6991 and transformants | `telomerase_shutoff_anchors` (32 ends) | dc-megablast, 85%, score ≥ 5000 | ≥ 2 kb, Q ≥ 10 | Porechop-trimmed | repeat ≥ 30 bp | `telomerase_shutoff.tsv` |
| `telomerase_deletion` | 6212 (tlc1) | `telomerase_deletion_anchors` (32 ends) | same as shutoff | same | same | same | same |
| `1003` | AM1003 background mutants (1003, 2191, 5968, 6098, …) | `1003_anchors` (34 ends, chr1–17) | megablast, 90%, score ≥ 3000 | off | untrimmed (pre-Porechop) | repeat > 40 bp | `1003.tsv` |

Profile settings:

| Variable | Description |
|----------|-------------|
| `ANCHOR_DB` | Anchor FASTA (with `makeblastdb` files alongside). Sequences named `chr<N><L\|R>_anchor`. |
| `ANCHOR_BLAST_TASK`, `ANCHOR_PERC_IDENTITY`, `ANCHOR_MIN_RAW_GAPPED_SCORE` | blastn settings for finding anchors in reads |
| `PROBE_DB`, `PROBE_PERC_IDENTITY` | Y′ probe database and identity cutoff |
| `ADAPTER_SEQ_FILE` | Porechop-ABI custom adapter file |
| `PREFILTER_READS`, `PREFILTER_MIN_LENGTH`, `PREFILTER_MIN_QSCORE` | Optional length / qscore read filter (Step 0) |
| `TRIM_INPUT` | `porechop` or `untrimmed`: which reads fine telomere trimming searches |
| `MIN_TELOMERE_REPEAT_LENGTH` | Good telomere reads have `repeat_length` ≥ this and an adapter after the telomere |
| `Y_PRIME_EXPECTED_TSV` | Expected Y′ count per chromosome end, one row per strain (see the file header for how rows are chosen) |

The settings used are written to `<output_dir>/<base_name>_run_settings.txt` on every run.

### Adding a new reference

1. Make anchors: one sequence per chromosome end named `chr<N>L_anchor` / `chr<N>R_anchor`, and build the database with `makeblastdb -in my_anchors.fasta -dbtype nucl`.
2. Make an expected Y′ table (copy `references/y_prime_expected/1003.tsv`; one column per chromosome end, a `default` row).
3. Copy `references/profiles/1003.conf` to `references/profiles/<name>.conf` and point it at your files.
4. Run with `--profile <name>`.

## Comparing samples

`scripts/compare_samples.py` compares telomere lengths between samples and genotypes, typically mutants against WT, using the `*_post_y_prime_probe.tsv` files from the pipeline.

Sample sheet (tab-separated; row order sets the plot order; samples sharing a genotype are replicates; relative paths are resolved from the sheet's folder):

```
sample_id	genotype	file
1003_rep1	WT	results/1003_rep1/1003_rep1_post_y_prime_probe.tsv
1003_rep2	WT	results/1003_rep2/1003_rep2_post_y_prime_probe.tsv
2191_rep1	pif1_delta	results/2191_rep1/2191_rep1_post_y_prime_probe.tsv
2191_rep2	pif1_delta	results/2191_rep2/2191_rep2_post_y_prime_probe.tsv
```

| Option | Default | Description |
|--------|---------|-------------|
| `--reference-genotype` | first genotype in the sheet | Genotype the others are compared to |
| `--min-repeat-length` | `30` | Good telomere cutoff (with adapter after telomere) |
| `--outlier-quantiles LOW HIGH` | `0.05 0.95` | Per sample and chromosome end, keep reads between these quantiles; `0 1` keeps all |
| `--hue` | `genotype` | Group violins by `genotype` (replicates pooled) or `sample` |
| `--ends-per-panel` | `6` | Chromosome ends per panel figure |
| `--max-plot-length` | `2000` | Upper length limit for plots (bp) |

Outputs:

| File | Contents |
|------|----------|
| `<name>_telomere_lengths_used.tsv` | Every read used, with sample, genotype and replicate |
| `<name>_sample_chr_end_summary.tsv` | n, mean, median, SD, 5th/95th percentile per sample and chromosome end (plus `all`) |
| `<name>_genotype_chr_end_stats.tsv` | Mean of replicate means, SD, SE and 95% CI per genotype and chromosome end |
| `<name>_stats_vs_<reference>.tsv` | Per chromosome end and `all`: Mann–Whitney U on reads (BH-adjusted across ends) and a linear mixed model (`repeat_length ~ genotype`, random intercept per sample; `all` also adjusts for chromosome end) giving the length difference in bp |
| `figures/` | Violins by chromosome end (all ends and in panels), mean ± 95% CI per end, genotype length densities, per-sample histograms |

Mixed-model p values need at least 2 replicates per genotype; rows with fewer are flagged in the `note` column.

---

## Pipeline Steps

### Core analysis (steps 0–6)

| Step | Description |
|------|-------------|
| **0** | Prepare input — convert BAM/FASTQ, filter reads if the profile asks for it (`telomerase_shutoff`/`telomerase_deletion`: ≥2000 bp, Q≥10; `1003`: no filter), convert to FASTA |
| **1** | BLAST reads against chromosome anchor sequences |
| **2** | Filter BLAST results for reads with confirmed chromosome anchors |
| **3** | Split and label chromosome-anchored reads by arm |
| **4** | Trim adapters with Porechop-ABI; check adapter calls; perform fine telomere trimming |
| **5** | BLAST chromosome-anchored reads against Y′ probe sequences (per chromosome arm) |
| **6** | Y′ analysis (delta vs. expected Y′ count per end) and telomere length plots |

### Recombination analysis (steps 7–10, requires `strain_ref_dir`)

| Step | Description |
|------|-------------|
| **7** | RepeatMasker — identify Y′ elements in anchored reads; compute recombination stats and Y′ pairings |
| **8** | RepeatMasker — identify X element ends in paired reads |
| **9** | RepeatMasker — identify spacer sequences in paired reads |
| **10** | Determine recombination switch locations |

Steps 7–10 are skipped automatically if `strain_ref_dir` is not provided or the directory does not exist.

### Re-running only the Y′ analysis (step 6)

`scripts/y_prime_analysis.py` can be re-run on its own, for example after changing an expected-Y′ table. `--profile` picks the expected-Y′ table and repeat-length cutoff for that reference; `--strain` picks the strain's row.

```bash
# A TeloTracker output folder
python scripts/y_prime_analysis.py 6991_day0 ./results/6991_day0 --strain 6991
python scripts/y_prime_analysis.py 2191_repeat1 ./results/2191_repeat1 --profile 1003 --strain 2191

# Results laid out differently (e.g. an older working directory): point to the inputs directly
python scripts/y_prime_analysis.py dorado_Rosemary_B2 ./results/Rosemary_B2 --profile 1003 --strain 6930 \
    --probe-dir old_run/dorado_Rosemary_B2/y_prime_blast_results_from_chr_anchored_reads/probes \
    --telomere-table old_run/dorado_Rosemary_B2/dorado_Rosemary_B2_post_telo_trimming.tsv
```

---

## Repository Structure

```
telotracker/
├── telomere_analysis.sh
├── data/                       # Test subsets: 10,000 random Q≥10 reads each (6991, 7172, 7302, 1003)
├── scripts/                    # Python analysis scripts (compare_samples.py for multi-sample comparisons)
└── references/
    ├── universal/              # Shared reference files
    │   ├── nanopore_sqk-slk114_adapter_sequence_truncated.txt
    │   └── y_prime_probe.fasta
    ├── profiles/               # Reference profiles (--profile)
    │   ├── telomerase_shutoff.conf
    │   ├── telomerase_deletion.conf
    │   └── 1003.conf
    ├── y_prime_expected/       # Expected Y′ counts per chromosome end, per strain
    │   ├── telomerase_shutoff.tsv
    │   └── 1003.tsv
    ├── genomes/                # Reference genomes (6212, 6991, 7172, 7302, 1003)
    ├── anchors/                # Anchor sequence databases
    │   ├── telomerase_shutoff_anchors.fasta
    │   ├── telomerase_deletion_anchors.fasta
    │   ├── 1003_anchors.fasta
    │   └── 1003_anchors.bed    # 1003 anchor coordinates on genomes/1003.fasta
    ├── 6991_features/          # Strain-specific reference files
    │   ├── 6991_final_features.bed
    │   ├── repeatmasker_6991_all_y_primes.fasta
    │   ├── 6991_x_element_ends_pairings/
    │   └── 6991_spacer_pairings/
    ├── 7172_features/
    │   ├── 7172_final_features.bed
    │   ├── repeatmasker_7172_all_y_primes.fasta
    │   ├── 7172_x_element_ends_pairings/
    │   └── 7172_spacer_pairings/
    └── 7302_features/
        ├── 7302_final_features.bed
        ├── repeatmasker_7302_all_y_primes.fasta
        ├── 7302_x_element_ends_pairings/
        └── 7302_spacer_pairings/
```
