# RNAseq

A Snakemake workflow for paired-end bulk RNA-seq. It groups FASTQ files by sample and sequencing lane, aligns reads with STAR, and estimates transcript and gene abundance with Salmon. Each run produces indexed genomic BAMs, per-sample QC reports, and a MultiQC summary across samples.

The default workflow also runs a **PAM50 breast cancer subtype classifier** on each sample. For other applications, use the [QC and quantification targets](#run-the-workflow) to skip prediction.

[Installation](#installation) · [Input files](#input-files) · [Configuration](#configuration) · [Run](#run-the-workflow) · [Results](#results) · [PAM50](#interpreting-pam50-predictions) · [Troubleshooting](#troubleshooting)

## Workflow

<img width="3758" height="1508" alt="image" src="https://github.com/user-attachments/assets/18118e85-0ea2-4e01-a0b3-6ae57f03b9ef" />


FastQC always checks the original reads. Trimming is optional. SAMtools marks duplicates and retains them in the genomic BAM. Salmon uses STAR's transcriptome alignments directly, so duplicate marking does not change the expression estimates.

## Installation

Use the `main` branch for [Conda](#conda) or switch to the [`singularity` branch](https://github.com/veteeer/RNAseq/tree/singularity) to run the pipeline with [Singularity containers](#singularity-containers). Choose your branch before editing the configuration.

```bash
git clone https://github.com/veteeer/RNAseq.git
cd RNAseq
conda env create -f enviroment.yaml
conda activate rnaseq_env
```

The [Conda environment](enviroment.yaml) pins Snakemake, FastQC, fastp, STAR, SAMtools, Salmon, MultiQC and the Python dependencies for prediction. Two additional tools need separate setup.

- Install **gffread** if you need to generate the transcriptome FASTA. For example, run `conda install -c conda-forge -c bioconda gffread` in the active environment.
- Install [RustQC](https://seqeralabs.github.io/RustQC/getting-started/installation/) for the QC reports. The [Snakefile](Snakefile) calls `rustqc` directly. Make sure the executable is on `PATH` wherever jobs run.

### Singularity containers

With Snakemake and Singularity available on the host, run the following from the repository root.

```bash
git fetch origin
git switch singularity
```

In [config/config.yaml](https://github.com/veteeer/RNAseq/blob/singularity/config/config.yaml), update the input, output, reference and RustQC paths. Set the top-level `containers_path` to the absolute directory containing the `.sif` images. For example, if the checkout is in `/work/RNAseq`, use the following setting.

```yaml
containers_path: /work/RNAseq/singularity_containers
```

After preparing the [input files](#input-files), check the job plan and run the workflow. Include `--use-singularity` in every Snakemake command on this branch, including the individual targets [below](#run-the-workflow).

```bash
snakemake --use-singularity --cores 16 --dry-run --singularity-args="--bind /path/to/project, /path/to/ref, /path/to/input"
snakemake --use-singularity --cores 16 --rerun-incomplete --resources mem_mb=64000 --singularity-args="--bind /path/to/project, /path/to/ref/, /path/to/input"
```

## Input files

### Paired-end FASTQ

Place all gzipped FASTQ files directly in one directory. [utils.smk](utils.smk) discovers samples from filenames without a sample sheet. It scans only the top level and accepts `.fastq.gz` and `.fq.gz` by default.

| Example filenames | Sample | Lane |
| --- | --- | --- |
| `Tumor01_L001_R1.fastq.gz`, `Tumor01_L001_R2.fastq.gz` | `Tumor01` | `L001` |
| `Tumor01_L002_R1.fastq.gz`, `Tumor01_L002_R2.fastq.gz` | `Tumor01` | `L002` |
| `Tumor02_R1.fq.gz`, `Tumor02_R2.fq.gz` | `Tumor02` | `L000` |

This example produces **two samples and three lane pairs**. STAR receives the lanes of each sample in matching R1/R2 order.

- Use exactly three digits for an explicit lane. In `Tumor01_L00_R1.fq.gz`, `L00` becomes part of the sample name and the lane defaults to `L000`.
- Use sample IDs without dots or spaces. Keep paths free of spaces and commas.
- Supply one file per sample, lane and mate.
- A lane missing R1 or R2 is skipped with a warning. A sample with no complete pair is excluded.

### Reference files

Use one genome assembly and annotation release throughout. For human samples, [Ensembl](https://www.ensembl.org/info/data/ftp/index.html) provides genome FASTA and GTF files. Place the following files in the directory set by `reference`. The workflow expects these exact names.

| File or directory | Purpose | How to provide it |
| --- | --- | --- |
| `genome.fa` | Genome sequence | Supply an uncompressed FASTA |
| `genes.gtf` | Gene and transcript annotation | Supply the matching GTF |
| `genome.fa.fai` | FASTA index | Generate with SAMtools |
| `transcriptome.fa` | Transcript sequences for Salmon | Generate with gffread |
| `STAR_index/` | STAR genome index | Snakemake builds it when absent |
| `ensembl_tx2gene.tsv` | Gene ID to gene symbol mapping for PAM50 | Supply or generate for prediction |

After placing `genome.fa` and `genes.gtf` in [reference/](reference/README.md), generate the FASTA index and transcript sequences.

```bash
samtools faidx reference/genome.fa
gffread reference/genes.gtf -g reference/genome.fa -w reference/transcriptome.fa
```

Leave `STAR_index/` absent on the first run unless you have a complete, compatible index. Use a separate reference directory when switching assemblies or annotation releases.


## Configuration

Edit [config/config.yaml](config/config.yaml) before running.

- **Trimming** is off by default. Set `to_trim: true` to run fastp on each pair before alignment.
- **STAR indexing** passes `star.read_length` directly to `--sjdbOverhang`. For 100 bp reads, use `99`. The workflow does not subtract one for you.
- **Memory** is requested per STAR indexing or alignment job. Both rules use `mem_mb.star`. Adjust the resource budget below to match the available hardware.
- **RustQC** uses [config/rustqc.yaml](config/rustqc.yaml). Review `rna.stranded` for your library protocol. The supplied configuration assumes unstranded paired-end reads.

## Run the workflow

Preview the jobs and shell commands first. Check that every expected sample and lane is present, especially if you see an incomplete-pair warning.

```bash
snakemake --dry-run --printshellcmds --cores 16
```

If everything is ok, run pipeline:
```bash
snakemake --cores 16
```
