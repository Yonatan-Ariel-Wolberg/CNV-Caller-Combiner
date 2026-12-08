# Feature Extraction Module

## Methodology
The **Feature Extraction Module** transforms intra-sample consensus calls, alignment depth profiles, and target capture geometry into a **41-attribute (40 chromosome-agnostic)** biophysical and multi-caller feature matrix for CatBoost / XGBoost *in silico* prioritisation:
* **Genomic & Capture Architecture**: Event span (`svlen`), GC content, exon/target overlap count, probe density, flanking gap metrics, and Lander-Waterman probe-length coverage descriptors.
* **Multi-Caller Concordance & Normalised Quality**: Total supporting callers (`num_callers`), per-caller presence indicators, and sex-aware normalised quality scores (`[0, 1000]` scale).
* **Read-Depth $\log_2$ Ratios & Soft Tractability**: Per-target Mosdepth coverage ratios, sample QC integrity weights, and soft-tractability consensus BED overlap metrics.
* **Chromosome-Agnostic Production Hygiene**: `chrom_encoded` is permanently ablated during chromosome-agnostic ML training/inference to eliminate spatial leakage across chromosomes.

---

## Processes in this module
Implemented in `modules/ml/modules-feature-extraction.nf` (subworkflow `FEATURE_EXTRACTION`) and `modules/ml/modules-cohort-database.nf`:

| Process | Label | Function |
| :--- | :--- | :--- |
| `COMPUTE_TARGET_COVERAGE` | `cnvkit` | Computes per-target read-depth statistics across BAMs for $\log_2$ ratio and depth-distribution features. |
| `EXTRACT_FEATURES` | `feature_extraction` | Extracts the 41 raw (40 chromosome-agnostic) genomic, biophysical, depth-ratio, and caller-concordance features into per-sample TSVs. |
| `BUILD_COHORT_FEATURE_DATABASE` | `feature_extraction` | Compiles per-sample feature TSVs and cohort VCF metadata into DuckDB, SQLite, and Parquet cohort databases. |

---

## Required parameters
* `workflow`: `feature_extraction` (or invoked automatically in Phase 4 of `local` / `full`)
* `--ref`: Reference genome FASTA and `.fai` index.
* `--probes_bed` (or `--probes` / `--targets`): Exome capture target BED file.
* `--outdir`: Output directory.

---

## Output Files
* `out_FEATURES/<SAMPLE_ID>_features.tsv`: Per-sample feature table.
* `consensus_cohort/cohort_features_database.{duckdb,sqlite,parquet}`: Unified cohort feature database.
