# CLAMMS (Copy Number Estimation using Lattice-Aligned Mixture Models)

## Methodology
**CLAMMS** (Packer et al., *Bioinformatics* 2016) is a scalable germline exome CNV caller designed to model both common and rare copy number variants across heterogeneous capture batches:
* **Mappability & GC-Aware Windows**: Partitions captured targets into annotated windows incorporating reference GC fraction and k-mer mappability tracks.
* **7D Picard Reference-Panel Matching**: Computes per-sample alignment QC and insert-size metrics via Picard, then builds sex-stratified, sample-specific reference panels in R (`FNN` $k$-d tree nearest-neighbour matching) so each proband is compared against technically matched controls.
* **Lattice-Aligned Finite Mixture Models**: Fits per-window expected depth distributions across each sample's matched reference panel.
* **HMM Segmentation & Genotyping**: Decodes homozygous deletions, heterozygous deletions, diploid states, and duplications with `Q_SOME` and `Q_EXACT` confidence scores.

---

## Processes in this module
Implemented in `modules/callers/modules-clamms.nf` (subworkflow `CLAMMS`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `GENERATE_WINDOWS` | `clamms_bedtools` | Builds CLAMMS target windows annotated with GC content and mappability scores. |
| `SAMTOOLS_DOC` | `clamms_bedtools` | Computes per-window read depth per sample from indexed BAMs. |
| `NORMALIZE_DOC` | `clamms_bedtools` | Normalises per-sample window depth profiles against global coverage. |
| `CREATE_PCA_DATA` | `clamms_bedtools` | Aggregates normalised coverage profiles for reference-panel selection. |
| `GET_PICARD_QC_METRICS` | `picard` | Extracts Picard `CollectHsMetrics` / alignment summary metrics (1 CPU right-sized). |
| `GET_PICARD_MEAN_INSERT_SIZE` | `picard` | Extracts Picard `CollectInsertSizeMetrics` insert-size statistics. |
| `COMBINE_PICARD_QC_METRICS` | `picard` | Compiles cohort-wide `qcs_metrics` table across all samples. |
| `CREATE_CUSTOM_REF_PANEL` | `R` | Builds sex-aware per-sample reference panel lists (`*.ref.panel.files.txt`) via `bin/custom_ref_panel.R`. |
| `TRAIN_MODELS` | `clamms_bedtools` | Runs `$CLAMMS_DIR/fit_models` per sample reference panel (stripping `chr` prefixes internally). |
| `CALL_CNVS` | `clamms_bedtools` | Runs `$CLAMMS_DIR/call_cnv` against the fitted models to detect sample CNVs. |
| `COMBINE_CLAMMS_CNVS` | `clamms_bedtools` | Consolidates per-sample raw CLAMMS calls. |
| `CONVERT_CLAMMS_TO_VCF` | `clamms_bedtools` | Converts raw CLAMMS tabular calls into standardised VCF 4.2 records (`Q_SOME`, `Q_EXACT`). |

---

## Required parameters
* `workflow`: `clamms` (or invoked automatically within `local` / `full`)
* `--samplesheet`: Tab-delimited cohort samplesheet (`sample_id`, `bam`, `bai`).
* `--ref`: Reference genome FASTA and `.fai` index.
* `--probes`: Capture target BED file.
* `--mappability` (or CLAMMS mappability BED track): Pre-computed k-mer mappability track matching read length.
* `--sexinfo`: Tab-delimited sample sex metadata file.
* `--outdir`: Output directory.

### Sexinfo file requirements
The sexinfo file must be a tab-delimited file containing at least the `sample_id` column and the sex column.
Valid values for sex are `M` (male) and `F` (female).
The sexinfo file does not need to contain exactly the same set of IDs as samplesheet.tsv; extra IDs are ignored, but the sexinfo file must include all sample IDs present in the input samplesheet.

### Quality filter parameters
* `--clamms_q_some_min`: Minimum `Q_SOME` threshold (`balanced=50`, `high_precision=100`, `max_sensitivity=30`).
* `--clamms_q_exact_del_min`: Minimum deletion `Q_EXACT` (`balanced=0.0`, `high_precision=0.5`, `max_sensitivity=-1.0`).
* `--clamms_q_exact_dup_min`: Minimum duplication `Q_EXACT` (`balanced=-0.5`, `high_precision=-0.2`, `max_sensitivity=-1.0`).

---

## Output Files
* `out_CLAMMS/<SAMPLE_ID>.clamms.vcf.gz` (+ `.tbi`): Standardised CLAMMS CNV VCFs.
* `out_CLAMMS/qcs_metrics`: Combined Picard QC matrix used for $k$-d tree reference matching.
