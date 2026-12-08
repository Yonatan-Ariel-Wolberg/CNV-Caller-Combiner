# Parameter Configurations (`params/`)

This directory contains Nextflow parameter configuration files formatted in JSON, specifying paths, reference genomes, target BED intervals, output directories, and filtering thresholds across callers and workflows.

---

## 📁 Structure

### 1. Generic Parameter Templates (`params/general/`)
Reusable parameter templates that serve as blueprints for custom cohorts:
- **`params-full.json`**: End-to-end multi-caller and consensus execution parameters.
- **`params-survivor.json`** / **`params-truvari.json`**: Multi-caller intra-sample and inter-sample consensus merging parameters.
- **`params-filter-balanced.json`**: Balanced quality and size filtering profile (recommended default, optimizes F1-score).
- **`params-filter-high-precision.json`**: Stringent quality filtering profile (minimizes false positives, ideal for qPCR validation).
- **`params-filter-max-sensitivity.json`**: Relaxed quality filtering profile (maximizes variant discovery, ideal for undiagnosed rare disease cohorts).
- **Individual Caller & Pangenome Alignment Templates**:
  - `params-pangenome.json`: Open-source HPRC v2.1 GRCh38 pangenome graph realignment (`vg giraffe` + GRCh38 BAM/CRAM surjection) parameters (see also `params/wits/params-pangenome-wits.json` and `templates/params-pangenome-portable.json`).
  - `params-canoes.json`: CANOES negative binomial HMM calling parameters.
  - `params-clamms.json`: CLAMMS depth and mappability calling parameters.
  - `params-cnvkit.json`: CNVkit on/off-target segmentation parameters.
  - `params-exomedepth.json`: ExomeDepth beta-binomial reference selection parameters.
  - `params-gatk-gcnv.json`: GATK gCNV Bayesian interval model parameters.
  - `params-icav2-dragen.json`: Illumina DRAGEN cloud ICAv2 pipeline parameters.
  - `params-xhmm.json`: XHMM PCA normalization and HMM parameters.

### 2. Tool-Specific Runtime Configurations
- **[xhmm.conf](xhmm.conf)**: Runtime threshold definitions, PCA standard deviation variance cutoffs, and matrix normalization filters used by the XHMM engine.

---

## 🔧 Usage

Start from the portable, institution-free template [`templates/params-portable.json`](../templates/params-portable.json) (validated against [`nextflow_schema.json`](../nextflow_schema.json)), or pass any parameter configuration file using `-params-file`:

```bash
# Run full consensus + CatBoost Pathway B pipeline on any SLURM + Apptainer cluster
nextflow run main.nf \
  -params-file templates/params-portable.json \
  -profile slurm,apptainer,medium,balanced \
  --workflow local \
  --fips_strategy auto \
  -resume

# Or run locally with Docker / Podman
nextflow run main.nf \
  -params-file templates/params-portable.json \
  -profile standard,docker,small,balanced \
  --workflow local \
  -resume
```

