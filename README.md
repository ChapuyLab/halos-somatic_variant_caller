# ChapuyLab Somatic Variant Caller

This repository contains a Snakemake pipeline for somatic variant calling with GATK4 Mutect2 (`SplitIntervals` -> scattered `Mutect2` -> `GatherVcfs` / `MergeMutectStats` / `LearnReadOrientationModel` -> `FilterMutectCalls`), alongside cross-sample contamination estimation (`GetPileupSummaries` -> `CalculateContamination`) and tumor-normal fingerprint verification (`CrosscheckFingerprints`).

Downstream post-processing (deTiN tumor-in-normal rescue, tumor-only CNV-aware filtering, ANNOVAR annotation, MAF generation, and BLAT filtering) is handled separately in `halos-mutational-postprocessing-pipeline`.

---

## Features

* **Sample Modes:** Supports matched Tumor-Normal pairs, Tumor-Only runs (no dummy fingerprint/normal keys required), and Fake-Normal fallbacks.
* **Calling Modes:** Supports **Targeted/WES**, **Full WGS** (80-way scatter), and **WGS Coding-Only** (fast turnaround restricted to GENCODE v19 coding regions).
* **Cluster Job Grouping:** Groups connected rules (`contamination`, `merge_and_filter`, `intervals`, `fingerprint`, `mutect`) into fewer SLURM jobs (compatible with `/home/sahays/snakemake/eils-smk-profile-v0.1/`), with opt-in `group-components` scatter packing and automatic WES/WGS memory scaling for `LearnReadOrientationModel`.
* **Containerized & Reproducible:** Uses Conda/Mamba inside Singularity (`gatk4=4.3.0.0`).
* **Tested Build:** Extensively tested on `hg19` / `hs37d5_PhiX`.

---

## Installation

### 1. Clone the Repository
```bash
git clone https://github.com/ChapuyLab/somatic_variant_caller.git
cd somatic_variant_caller
```

### 2. Base Environment Setup
Create and activate the base environment from `base_env.yaml`:
```bash
mamba env create -f base_env.yaml
mamba activate base_env
```

---

## Prerequisites and Required Data

Download the GATK Best Practices somatic reference bundle (e.g., from the Google Cloud GATK Best Practices bucket):
* **Reference Genome:** `hs37d5_PhiX.fa` (or Broad `hg19`/b37 build, with `.fai` and `.dict`)
* **Germline resource:** `af-only-gnomad.raw.sites.vcf`
* **Common biallelic variants:** `small_exac_common_3.vcf`
* **Panel of Normals (optional, strongly recommended for tumor-only / FFPE):** `pon.vcf`
* **Haplotype map (matched Tumor-Normal only):** `hg19_nochr.map` (from [fingerprint_maps](https://github.com/naumanjaved/fingerprint_maps/tree/master/map_files))
* **Intervals (mode-dependent):**
  * *WES / Panel:* target/baits BED (`target_file`)
  * *Full WGS:* Broad 80-interval scatter bundle (`interval_folder`, from [GATK Legacy Bundles](https://console.cloud.google.com/storage/browser/gatk-legacy-bundles/b37/scattered_wgs_intervals/scatter-80)) or let `SplitIntervals` split the genome into 80 intervals automatically
  * *WGS Coding-Only:* GENCODE v19 coding regions BED or `interval_list` (`gencode19_coding_bed`)

---

## Calling Modes & Interval Configuration

Mutect2 **always runs in split/scatter mode** (`scatter_count >= 2`). Mode selection is controlled by `target_file` and `wgs_coding_only` in your config YAML:

| Mode | Trigger in Config | Default `scatter_count` | Default `interval_padding` | `LearnReadOrientationModel` `mem_mb` |
| :--- | :--- | :---: | :---: | :---: |
| **Targeted / WES** | `target_file: /path/to/baits.bed` | `2` (min `2`) | `100` bp (`0` for pre-padded BED) | `8000` MB (`-Xmx6400m`) |
| **WGS Coding-Only (GENCODE v19)** | `target_file: ""`, `wgs_coding_only: true`, `gencode19_coding_bed: /path/to/gencode_v19_coding.bed` | `2` (min `2`) | `100` bp (`0` for pre-padded BED) | `8000` MB (`-Xmx6400m`) |
| **Full WGS** | `target_file: ""`, `wgs_coding_only: false` | `80` (min `2`) | `0` bp | `20000` MB (`-Xmx16000m`) |

* **Fast-turnaround WGS coding-only mode:** Set `wgs_coding_only: true` and provide `gencode19_coding_bed` (or place a default BED at `referenceFiles/gencode_v19_coding.bed`). This overrides `interval_folder`, restricts Mutect2 to GENCODE v19 coding regions (with optional padding for splice sites and active-region reassembly), uses WES-scale scatter defaults (`2`) and relaxed orientation-model memory (`8000` MB), while keeping `GetPileupSummaries` genome-wide on `common_biallelic` for full contamination/segmentation accuracy.
* **Contig naming note:** Ensure contig names in `gencode19_coding_bed` match your reference FASTA (e.g., `1..22, X, Y` without `chr` prefix for `hs37d5_PhiX.fa`). To build a b37/no-`chr` CDS BED from `gencode.v19.annotation.gtf.gz`:
  ```bash
  zcat gencode.v19.annotation.gtf.gz \
    | awk -F'\t' '$0 !~ /^#/ && $3 == "CDS" { chr=$1; sub(/^chr/, "", chr); if (chr ~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/) print chr "\t" ($4-1) "\t" $5 }' \
    | sort -k1,1 -k2,2n | bedtools merge -i - > gencode_v19_coding.bed
  ```
* **Memory overrides:** All GATK rules cap JVM heap at 80% of allocated `mem_mb` (`-Xmx`) to prevent SLURM cgroup OOM kills. Override defaults via `orientation_mem_mb`, `mutect_mem_mb`, or `mutect_threads` in config (or Snakemake `--set-resources`).

---

## Cluster Job Grouping

Job grouping is enabled by default (`enable_job_grouping: true`; set `false` in config to submit every rule independently) and is compatible with `/home/sahays/snakemake/eils-smk-profile-v0.1/`:

| Group | Rules Included | SLURM Allocation (WES / Coding-Only) | SLURM Allocation (Full WGS) |
| :--- | :--- | :--- | :--- |
| `intervals` | `SplitIntervals` (skipped when `interval_folder` is used) | 1 core, 4 GB, 1 h | 1 core, 4 GB, 1 h |
| `mutect` | `mutect` (per scatter interval) | 1 core, 10 GB, 48 h per scatter | 1 core, 10 GB, 72 h per scatter |
| `contamination` | `pileupSummaries` (T [+ N in parallel]) -> `CalculateContamination` | 1–2 cores, 4–8 GB, 8 h | 1–2 cores, 4–8 GB, 14 h |
| `fingerprint` | `CrossCheckFingerprint` (matched T/N only) | 1 core, 4 GB, 4 h | 1 core, 4 GB, 8 h |
| `merge_and_filter` | `GatherVCFFiles` + `MergeMutectStats` + `learnReadOrientationModel` (parallel) -> `filter_vcf` | 3 cores, 14 GB, 8 h | 3 cores, 26 GB, 24 h |

To pack multiple `mutect` scatter intervals onto a single SLURM node (reducing cluster submissions further), pass `--group-components` or uncomment `group-components:` in `profile/config.yaml`:
```bash
# Example: pack 4 scatter intervals per SLURM job (4 cores, 40 GB per bundled job)
snakemake ... --group-components mutect=4
```

---

## Configure the Snakemake Profile

Before running jobs, edit `profile/config.yaml` for your cluster:
* **`conda-prefix` and `singularity-prefix`:** Set absolute paths so environments/images are cached once and shared across samples.
* **`default-resources`:** Set your SLURM `partition`.
* **`singularity-args`:** Bind the filesystem paths needed on your HPC (e.g., `"-B /projects:/projects"`).

---

## Setup and Pipeline Execution

### Using the Helper Notebook
Use `helper.ipynb` (launched from `base_env`) to generate per-sample config YAMLs and submission scripts.

### Running on SLURM with Job Grouping
```bash
mamba activate base_env
cd /path/to/sample/workdir
snakemake \
  --profile /home/sahays/snakemake/eils-smk-profile-v0.1/ \
  --workflow-profile /path/to/mutect2_pipeline/profile \
  --use-singularity --use-conda --conda-frontend mamba \
  --configfile /path/to/sample.yaml \
  --snakefile /path/to/mutect2_pipeline/workflow/Snakefile
```

### Local (Non-SLURM) Execution
Set `RUN_LOCAL = True` in `helper.ipynb`, or run:
```bash
mamba activate base_env
cd /path/to/sample/workdir
snakemake \
  --cores 8 \
  --workflow-profile /path/to/mutect2_pipeline/profile \
  --use-singularity --use-conda --conda-frontend mamba \
  --configfile /path/to/sample.yaml \
  --snakefile /path/to/mutect2_pipeline/workflow/Snakefile
```

### Cache Environments and Containers (Head Node)
Pre-create the Conda environment and pull the Singularity image once from a node with internet access using any generated sample config:
```bash
snakemake \
  --use-conda --use-singularity \
  --conda-create-envs-only \
  --workflow-profile /path/to/mutect2_pipeline/profile \
  -c 1 \
  --configfile /path/to/sample.yaml \
  --snakefile /path/to/mutect2_pipeline/workflow/Snakefile
```

---

## Metadata Preparation (`helper.ipynb`)

If not auto-generating metadata from the alignment pipeline output tree, provide a TSV file with:

| Column Name | Description |
| :--- | :--- |
| `BAM_FILE` | **(Required)** Absolute path to the `.bam` or `.cram` alignment file. |
| `SAMPLE_TYPE` | **(Required)** Sample type (e.g., `tumor`, `normal`, `control`). Normals must contain `normal` or `control`. Use hyphens (`-`), not underscores (`_`). |
| `PATIENT_ID` | **(Required)** Patient identifier. Use hyphens (`-`), not underscores (`_`). |
| `SAMPLE_NAME` | **(Required)** Unique identifier combining `PATIENT_ID` and `SAMPLE_TYPE` (e.g., `PATIENT-1_tumor`). |

---

## Pipeline Outputs

Each sample working directory receives:

| Output File | Description |
| :--- | :--- |
| `<prefix>_filtered.vcf` | Filtered somatic VCF from `FilterMutectCalls` (PASS + soft-filtered calls). |
| `<prefix>_filtered.vcf.idx` | Tribble index for `<prefix>_filtered.vcf`. |
| `<prefix>_filtered.vcf.filteringStats.tsv` | `FilterMutectCalls` filtering statistics summary. |
| `unfiltered.vcf` / `.idx` / `.stats` | Gathered raw Mutect2 VCF, index, and merged stats (retained for re-filtering). |
| `read-orientation-model.tar.gz` | Learned F1R2 orientation-bias prior model (for FFPE / OxoG artifacts). |
| `contamination.table` & `tumour.segments` | `CalculateContamination` cross-sample contamination and tumor segmentation tables. |
| `<sample>.pileup.table` | `GetPileupSummaries` pileup table(s) (retained for downstream QC/post-processing). |
| `<prefix>.crosscheck_metrics` | `CrosscheckFingerprints` swap-check metrics (matched Tumor-Normal only). |

---

## Special Notes

> **Important Environment Recommendation**
> Always run this pipeline with `--use-singularity --use-conda`. Running outside the Singularity container can introduce environment discrepancies across HPC nodes.
