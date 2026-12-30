# ageing-atlas

[![CI](https://github.com/AravindSuresh-Bio/ageing-atlas/actions/workflows/ci.yml/badge.svg)](https://github.com/AravindSuresh-Bio/ageing-atlas/actions/workflows/ci.yml)

Reproducible **Snakemake + SLURM** workflow and harmonized multi-cohort manifest for human ageing RNA-seq quantification (**8 cohorts, 456 samples**).

Built for decoy-aware **GRCh38 / GENCODE v47** quantification with **Salmon** on the University of Bristol **BluePebble HPC** cluster. Raw `.fastq.gz` files are streamed per sample into node-local scratch storage, QC-trimmed with `fastp`, quantified with Salmon, and deleted immediately after quantification to keep disk footprint minimal.

## Repository Structure

```text
ageing-atlas/
├── config/
│   ├── cohorts.yaml            # Cohort definitions & parameters
│   ├── cohort_summary.tsv      # Per-cohort summary table
│   └── samples.tsv             # Harmonized 456-sample run manifest
├── envs/
│   └── environment.yaml        # Reproducible Conda environment
├── scripts/
│   ├── fetch_ena_metadata.py   # ENA run metadata retrieval
│   └── harmonize_and_validate.py # Manifest harmonization & validation
└── workflow/
    ├── Snakefile               # GENCODE v47, fastp, Salmon & harmonization rules
    └── slurm_profile/
        └── config.yaml         # Snakemake SLURM execution profile (BluePebble)
```

## Workflow Overview

1. **Reference setup:** Downloads GRCh38 primary assembly, GENCODE v47 transcripts, and GTF annotation to build a decoy-aware Salmon index.
2. **Manifest generation:** `scripts/fetch_ena_metadata.py` retrieves ENA metadata and `scripts/harmonize_and_validate.py` builds a validated sample manifest.
3. **Per-sample streaming & quantification:** Streams raw FASTQs to node-local scratch, trims reads with `fastp`, quantifies with `salmon`, and removes raw FASTQs immediately.
4. **Downstream harmonization:** Prepares cross-cohort quantification outputs for ageing analysis.

## Quick Start

```bash
# 1. Create environment
conda env create -f envs/environment.yaml
conda activate ageing-atlas

# 2. Dry-run workflow
snakemake -s workflow/Snakefile --profile workflow/slurm_profile -n
```

*(Check `workflow/slurm_profile/config.yaml` and `envs/environment.yaml` to adapt cluster partition/account names for your own HPC environment.)*

## Stack
- **Workflow:** Snakemake (SLURM profile)
- **Bioinformatics:** Salmon, fastp, GENCODE v47 (GRCh38), ENA metadata
- **Environment:** Conda, Python
