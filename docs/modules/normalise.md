# Normalisation & Quality Filtering Module

## Methodology
Individual exome CNV callers emit incompatible confidence metrics (`Q_SOME` in CANOES/CLAMMS, `SQ`/`NQ`/`EQ` in XHMM, `CNQ`/`GQ` in CNVkit, `QS` in GATK-gCNV, Bayes Factors `BF` in ExomeDepth, and `QUAL`/`BC` in DRAGEN).

The **Normalisation & Quality Filtering Modules** (`modules/filters/quality-filters.nf`, `modules/normalise/normalise-quality.nf`, `modules/normalise/modules-normalise.nf`) perform two sequential steps:
1. **Caller-Specific Quality & Size Gating (`FILTER_*_QUALITY`)**: Applies calibrated profile cutoffs (`-profile balanced`, `high_precision`, or `max_sensitivity`) directly on each caller's native quality statistics and minimum event sizes.
2. **Sex-Aware Unified Linear Quality Normalisation (`NORMALISE_CNV_QUALITY_SCORES`)**: Rescales disparate caller metrics onto a unified linear scale $\mathrm{QUAL}_{\mathrm{norm}} \in [0, 1000]$ with sex-aware allosomal (`chrX`) ploidy handling (preserving female heterozygous `CN=1` deletions) and optional target-aware Lander-Waterman probe-length harmonisation (`--enable_probe_length_harmonisation true`).

---

## Processes in this module
Implemented in `modules/normalise/normalise-quality.nf` (subworkflow `NORMALISE`) and `modules/filters/quality-filters.nf`:

| Process | Label | Function |
| :--- | :--- | :--- |
| `FILTER_CANOES_QUALITY`, `FILTER_CLAMMS_QUALITY`, `FILTER_XHMM_QUALITY`, `FILTER_CNVKIT_QUALITY`, `FILTER_GCNV_QUALITY`, `FILTER_DRAGEN_QUALITY`, `FILTER_EXOMEDEPTH_QUALITY` | `pysam` | Applies profile-calibrated caller-specific quality, probe-count, and size filters. |
| `NORMALISE_CNV_QUALITY_SCORES` | `pysam` | Maps native caller scores onto unified $\mathrm{QUAL}_{\mathrm{norm}} \in [0, 1000]$ with sex-aware `chrX` handling and probe-length harmonisation. |

---

## Required parameters
* `workflow`: `normalise` (or invoked automatically in Phase 2 Stages 4–5 of `local` / `full`)
* `--vcf_dir`: Input directory of caller VCF files (standalone `normalise` mode).
* `--caller`: Caller identifier (`CANOES`, `CLAMMS`, `XHMM`, `CNVKIT`, `GCNV`, `EXOMEDEPTH`, `DRAGEN`).
* `--outdir`: Output directory.

### Calibrated Filter Profile Thresholds (`nextflow.config`)

| Caller & Metric | `balanced` (default) | `high_precision` | `max_sensitivity` |
| :--- | :---: | :---: | :---: |
| **CANOES** `Q_SOME` / min size | `65` / `500 bp` | `80` / `1000 bp` | `50` / `0 bp` |
| **CLAMMS** `Q_SOME` / `Q_EXACT` (DEL/DUP) | `50` / `0.0 / -0.5` | `100` / `0.5 / -0.2` | `30` / `-1.0 / -1.0` |
| **XHMM** `SQ` / `NDQ` / `EQ` / min size | `50/30/30` / `500 bp` | `60/60/60` / `1000 bp` | `30/0/0` / `0 bp` |
| **CNVkit** min size / min probes | `5000 bp` / `3` | `10000 bp` / `5` | `1000 bp` / `2` |
| **GATK-gCNV** `QS` DEL / DUP / 1-int | `100 / 50 / 100` | `400 / 400 / 1000` | `50 / 20 / 50` |
| **ExomeDepth** `BF` / min size | `10.0` / `500 bp` | `30.0` / `1000 bp` | `5.0` / `0 bp` |
| **DRAGEN** `QUAL` / `BC` / min size | `30` / `2` / `5000 bp` | `50` / `3` / `10000 bp` | `20` / `1` / `2000 bp` |

---

## Output Files
* `out_<CALLER>/filtered/`: Profile-filtered caller VCFs.
* `out_<CALLER>/normalised/`: Unified `[0, 1000]` normalised VCFs ready for Truvari/SURVIVOR merging.
