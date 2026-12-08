# AnnotSV Clinical Annotation & ACMG Stratification Module (`annotsv.nf`)

## 1. Methodology & Algorithm
Clinical translation of CNV findings requires rigorous interpretation adhering to established genetic standards. The **AnnotSV Module** (`modules/annotation/annotsv.nf`, Part 2, Phase 6, Stage 14) integrates **AnnotSV v3.5.10** to classify variants according to the **ACMG / ClinGen 2019/2020 Standards and Guidelines for Germline CNVs** (Riggs et al., 2020):
* **Joint Gene-Level & Variant-Level Annotation**: Evaluates each CNV across both its full genomic span (`full` mode) and on an overlapping gene-by-gene basis (`split` mode), annotating impacted transcripts, coding exons, promoters, and untranslated regions (UTRs).
* **Decoupled Database Staging**: Automatically downloads, checksum-verifies, and caches the multi-gigabyte human annotation databases locally into `params.annotsv_cache_dir` (defaulting to `${projectDir}/annotsv_db`), preventing redundant downloads across Nextflow `-resume` runs.
* **Advisory 5-Tier ACMG Pathogenicity Scoring**: Computes evidence-based scores for deletions (haploinsufficiency, HI) and duplications (triplosensitivity, TS) across 5 clinical tiers (Class 5 Pathogenic, Class 4 Likely Pathogenic, Class 3 VUS, Class 2 Likely Benign, Class 1 Benign) without rigidly purging novel population-specific candidates.
* **Clinical Prioritisation Stratification**: Generates stratified VCF files and spreadsheet-ready CSV reports (`${params.cohort_prefix}_Rare_CNVs*.csv`) for downstream multidisciplinary review and Stage 15 ClassifyCNV cross-validation ([classifycnv.md](classifycnv.md)).

---

## Processes in this module
Implemented in `modules/annotation/annotsv.nf`:

| Process | Label | Function |
| :--- | :--- | :--- |
| `DOWNLOAD_ANNOTSV_DB` | `local` | Clones AnnotSV, downloads human annotations in parallel, verifies archive integrity, and publishes to `params.annotsv_cache_dir` (default `${projectDir}/annotsv_db`). |
| `RUN_ANNOTSV` | `annotsv` | Annotates filtered cohort VCFs (`AnnotSV` v3.5.10) against the local database (`cohort_rare.annotated.tsv`). |
| `ADD_ACMG_ANNOTATIONS` | `default` | Joins AnnotSV ACMG classes, ranking scores, and overlapped genes into cohort rare CSVs (`${params.cohort_prefix}_Rare_CNVs*.csv`). |
| `STRATIFY_VCF_BY_ACMG` | `pysam` | Stamps `INFO/ACMG_CLASS` onto the cohort VCF and stratifies calls into advisory ACMG tiers (`ACMG_5`, `ACMG_4`, `ACMG_3`, `ACMG_1_2`). |

---

## Output Files
* `consensus_cohort/cohort_rare.annotated.tsv`: Complete multi-column AnnotSV annotation table.
* `consensus_acmg_reports/${params.cohort_prefix}_Rare_CNVs*.csv`: Spreadsheet-ready cohort rare CNV clinical tables.
* `consensus_acmg_vcfs/cohort.annotsv-annotated.*.vcf.gz`: Annotated cohort VCF with `INFO/ACMG_CLASS` tags and per-tier split VCFs.
