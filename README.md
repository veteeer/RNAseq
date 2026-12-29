# RNAseq

A Snakemake workflow for paired-end bulk RNA-seq. It groups FASTQ files by sample and sequencing lane, aligns reads with STAR, and estimates transcript and gene abundance with Salmon. Each run produces indexed genomic BAMs, per-sample QC reports, and a MultiQC summary across samples.

The default workflow also runs a **PAM50 breast cancer subtype classifier** on each sample. For other applications, use the [QC and quantification targets](#run-the-workflow) to skip prediction.

[Installation](#installation) · [Input files](#input-files) · [Configuration](#configuration) · [Run](#run-the-workflow) · [Results](#results) · [PAM50](#interpreting-pam50-predictions) · [Troubleshooting](#troubleshooting)

## Workflow

```mermaid
flowchart TD
    reads["Paired FASTQ files per lane"] --> fastqc["FastQC on raw reads"]
    reads -->|to_trim = true| fastp["fastp per lane"]
    reads -->|to_trim = false| star["STAR across all lanes of a sample"]
    fastp --> star
    ref["Genome FASTA + GTF"] --> idx["STAR index"]
    idx --> star
    star -->|Genomic BAM| sam["SAMtools sort, mark duplicates and index"]
    sam --> rust["RustQC"]
    star -->|Transcriptome BAM| salmon["Salmon"]
    salmon -->|Gene TPM| pam["PAM50 classification"]
    fastqc --> qc["MultiQC per sample and across samples"]
    fastp --> qc
    star -->|Alignment metrics| qc
    rust --> qc
    salmon -->|Logs| qc
```

FastQC always checks the original reads. Trimming is optional. SAMtools marks duplicates and retains them in the genomic BAM. Salmon uses STAR's transcriptome alignments directly, so duplicate marking does not change the expression estimates.

## Installation

On Linux, use Git and Conda to set up the workflow. Run subsequent commands from the repository root.

```bash
git clone https://github.com/veteeer/RNAseq.git
cd RNAseq
conda env create -f enviroment.yaml
conda activate rnaseq_env
```

The [Conda environment](enviroment.yaml) pins Snakemake, FastQC, fastp, STAR, SAMtools, Salmon, MultiQC and the Python dependencies for prediction. Two additional tools need separate setup.

- Install **gffread** if you need to generate the transcriptome FASTA. For example, run `conda install -c conda-forge -c bioconda gffread` in the active environment.
- Install [RustQC](https://seqeralabs.github.io/RustQC/getting-started/installation/) for the QC reports. The [Snakefile](Snakefile) calls `rustqc` directly. Make sure the executable is on `PATH` wherever jobs run.

<details>
<summary>Use an existing RustQC Singularity image</summary>

If you already have a SIF image, expose it as a command for the current shell. Replace the image path and make sure the container can access the reference, output and configuration directories.

```bash
export RUSTQC_SIF=/absolute/path/to/rustqc_0.2.1.sif
singularity exec "$RUSTQC_SIF" rustqc --version

mkdir -p .local-bin
cat > .local-bin/rustqc <<'SH'
#!/usr/bin/env bash
exec singularity exec "${RUSTQC_SIF:?Set RUSTQC_SIF}" rustqc "$@"
SH
chmod +x .local-bin/rustqc
export PATH="$PWD/.local-bin:$PATH"
```

Repeat both `export` commands in new sessions. Add the necessary `--bind` options to `singularity exec` if your storage is outside the default mounts.

</details>

Check the environment before starting a full run.

```bash
snakemake --version
rustqc rna --help
python -c 'from PAM50_module.pam50_classifier import Classifier_PAM50; Classifier_PAM50()'
```

The last command checks that Python can load the bundled model. Skip it for runs without prediction.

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
- Supply one file per sample, lane and mate. Multiple chunks with the same parsed key overwrite one another during discovery. Merge chunks per mate first.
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

<details>
<summary>Generate the gene mapping for PAM50 from an Ensembl-style GTF</summary>

Despite its filename, `ensembl_tx2gene.tsv` must use **gene IDs** in the first column. [predict_subtype.py](predict_subtype.py) joins that column to the first column of Salmon's `quant.genes.sf` and reads the column named `Gene name`. Preserve ID version suffixes exactly as Salmon reports them.

The example below extracts one entry per gene from GTF records with `gene_id` and `gene_name` attributes. Run it once when preparing a new reference.

```bash
python - <<'PY'
from pathlib import Path
import re

ref = Path("reference")
genes = {}
with (ref / "genes.gtf").open() as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[2] != "gene":
            continue
        attrs = dict(re.findall(r'(\w+)\s+"([^"]+)"', fields[8]))
        if "gene_id" in attrs and "gene_name" in attrs:
            genes[attrs["gene_id"]] = attrs["gene_name"]

if not genes:
    raise SystemExit("No gene records with gene_id and gene_name found")
with (ref / "ensembl_tx2gene.tsv").open("x") as out:
    print("Gene id", "Gene name", sep="\t", file=out)
    for gene_id, symbol in sorted(genes.items()):
        print(gene_id, symbol, sep="\t", file=out)
print(f"Wrote {len(genes)} gene IDs")
PY
```

This example leaves an existing mapping untouched. Check that each symbol required by the classifier maps to a single expression value. The prediction script does not aggregate duplicate symbols.

</details>

## Configuration

Edit [config/config.yaml](config/config.yaml) before running. Replace the machine-specific paths. The example assumes you cloned the repository into `/work/RNAseq` and stored the FASTQs in `/work/fastq`.

```yaml
input:
  input_folder: /work/fastq
  fastq_extensions: [".fastq.gz", ".fq.gz"]
output: /work/results
reference: /work/RNAseq/reference
to_trim: false

threads:
  fastqc: 2
  fastp: 4
  star_index: 8
  star: 12
  samtools: 8
  salmon: 8
  rustqc: 10

mem_mb:
  star: 40000

star:
  read_length: 99

rustqc:
  params: /work/RNAseq/config/rustqc.yaml
```

- **Trimming** is off by default. Set `to_trim: true` to run fastp on each pair before alignment.
- **STAR indexing** passes `star.read_length` directly to `--sjdbOverhang`. For 100 bp reads, use `99`. The workflow does not subtract one for you.
- **Memory** is requested per STAR indexing or alignment job. Both rules use `mem_mb.star`. Adjust the resource budget below to match the available hardware.
- **RustQC** uses [config/rustqc.yaml](config/rustqc.yaml). Review `rna.stranded` for your library protocol. The supplied configuration assumes unstranded paired-end reads.

## Run the workflow

Preview the jobs and shell commands first. Check that every expected sample and lane is present, especially if you see an incomplete-pair warning.

```bash
snakemake --dry-run --printshellcmds --cores 16
```

Run all targets, including PAM50 predictions, with an example scheduling budget of 16 cores and 64,000 MB. Reuse this command after fixing an interrupted run.

```bash
snakemake --cores 16 --rerun-incomplete --printshellcmds --resources mem_mb=64000
```

**QC and quantification without PAM50.** Request the cohort report explicitly. Its dependencies include the genomic BAMs, Salmon estimates and QC metrics. Add individual report paths if you also want per-sample HTML reports.

```bash
snakemake /work/results/qc/multiqc_summary.html --cores 16 --resources mem_mb=64000
```

**Quantification for one sample.** This target skips RustQC, MultiQC and PAM50. Replace the output prefix and sample ID with the values from your run.

```bash
snakemake /work/results/salmon_counts/Tumor01/quant.genes.sf --cores 12 --resources mem_mb=64000
```

## Results

Paths below are relative to the configured output directory. Start with `qc/multiqc_summary.html` to compare samples, then open a sample report to investigate individual metrics.

| Path | Contents |
| --- | --- |
| `qc/multiqc_summary.html` | Cohort-wide MultiQC report |
| `qc/multiqc/multiqc_{sample}.html` | Individual MultiQC report |
| `qc/fastqc/{sample}/` | Raw-read HTML and ZIP reports per lane and mate |
| `qc/fastp/{sample}/` | HTML and JSON reports per lane when trimming is enabled |
| `qc/rustqc/{sample}/` | RNA-seq metrics including read distribution, duplication, transcript integrity and library complexity |
| `star_output/{sample}/{sample}.sorted.markdup.bam` | Coordinate-sorted genomic alignments with duplicate flags and an accompanying `.bam.bai` index |
| `star_output/{sample}/{sample}.Aligned.toTranscriptome.out.bam` | Transcriptome alignments used by Salmon |
| `star_output/{sample}/{sample}.Log.final.out` | STAR alignment statistics |
| `star_output/{sample}/{sample}.SJ.out.tab` | Splice junctions |
| `salmon_counts/{sample}/quant.sf` | Transcript-level abundance estimates |
| `salmon_counts/{sample}/quant.genes.sf` | Gene-level abundance estimates |
| `PAM50_prediction/{sample}_tpm.tsv` | Gene symbols and TPM values passed to the classifier |
| `PAM50_prediction/{sample}_pred_subtype.txt` | Assigned subtype |
| `PAM50_prediction/{sample}_pred_proba.tsv` | Model scores for the five subtype labels |
| `logs/` | Rule-specific logs |

Salmon reports TPM and estimated read counts (`NumReads`) per sample. The workflow does not combine them into a cohort matrix. Snakemake removes temporary trimmed FASTQs and unsorted genomic BAMs after their downstream jobs finish.

## Interpreting PAM50 predictions

The bundled [LightGBM classifier](PAM50_module/pam50_classifier.py) processes each sample independently. For each binary model, it selects the model's genes, centers their TPM values on the sample median, divides by the median absolute deviation (MAD), and clips the result to the range −3 to 3.

The classifier checks **Basal → Her2 → LumB → Normal** in order. The first positive model determines the label. If all four are negative, the classifier assigns **LumA**.

> Use `_pred_subtype.txt` for the final call. The values in `_pred_proba.tsv` do not form a normalized five-class distribution. The code computes the LumA score as `1 - P(Normal)`. Selecting the largest score can disagree with the hierarchical call.

Use these predictions for breast cancer research. The workflow runs prediction on every sample in the default target, regardless of tissue or disease status.

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| Missing samples or lanes | Check the input directory, filename extensions, three-digit lane labels and complete R1/R2 pairs. |
| RustQC exits with status 127 | Read `logs/rustqc/{sample}.log`. Run `command -v rustqc` and `rustqc rna --help` in the job environment. If using a SIF, check the wrapper and mounts. |
| Prediction fails with a missing file or gene | Verify `ensembl_tx2gene.tsv`, the exact `Gene name` header and ID suffixes. Inspect `_tpm.tsv` for missing or duplicated model genes. |
| Unexpected samples in the summary | The summary rule scans the entire output directory. Use a separate output directory for each cohort. |
