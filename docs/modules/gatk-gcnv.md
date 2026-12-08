# GATK gCNV (Germline CNV Caller)

## Methodology
The **Broad Institute GATK GermlineCNVCaller (gCNV)** v4.6.2.0 is a hierarchical Bayesian probabilistic framework for germline exome CNV calling supporting both **COHORT** model training and **CASE** single-sample diagnostic projection:
* **Contig Ploidy Modelling**: Estimates per-sample autosomal and allosomal (`chrX`/`chrY`) ploidy using `DetermineGermlineContigPloidy` with explicit Dirichlet priors and sex-metadata verification.
* **Hierarchical Bayesian Variational Inference (ADVI)**: Models discrete interval read counts with latent copy-number states, GC/mappability bias curves, and sample-specific unexplained variance via PyMC / PyTensor variational inference across scattered interval shards.
* **Dual-Mode Operation**: Builds reusable cohort denoising models (`COHORT` mode) and projects prospective clinical samples onto frozen models (`CASE` mode) without retraining.
* **Posterior Quality Scoring**: Emits per-segment `QS` (quality score) and `NP` (number of intervals) metrics in per-sample genotyped VCFs.

---

## Processes in this module
Implemented in `modules/callers/modules-gatk-gcnv.nf` (subworkflow `GATK_GCNV`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `GENERATE_PLOIDY_PRIORS` | `gatk` | Generates baseline contig ploidy prior table for autosomes and sex chromosomes. |
| `PREPROCESS_INTERVALS` | `gatk` | Pads (`params.padding = 250`) and formats target BED into `.interval_list`. |
| `ANNOTATE_INTERVALS` | `gatk` | Annotates preprocessed intervals with GC content and optional mappability/segmental-duplication features. |
| `COLLECT_READ_COUNTS` | `gatk` | Collects per-interval HDF5 read counts per sample (right-sized 2 CPUs / 8 GB RAM in `conf/resources.config`). |
| `FILTER_INTERVALS` | `gatk` | Filters low-count and extreme-GC intervals across the cohort. |
| `DETERMINE_PLOIDY_COHORT` | `gatk` | Infers cohort baseline contig ploidy model and sample ploidy calls. |
| `SCATTER_INTERVALS` | `gatk` | Partitions filtered intervals into shards (`params.scatter_count = 5000`) for parallel ADVI inference. |
| `GERMLINE_CNV_CALLER_COHORT` | `gatk` | Fits hierarchical Bayesian gCNV models per interval shard (8 CPUs, linear OOM escalation, opt-in local `scratch`). |
| `POSTPROCESS_CALLS` | `gatk` | Combines sharded posteriors into unified per-sample genotyped VCFs (`genotyped-segments-*.vcf.gz`). |
| `ENFORCE_SEX_METADATA` | `gatk` | Verifies consistency between inferred contig ploidy and sample sex metadata. |
| `DETERMINE_PLOIDY_CASE` | `gatk` | Projects prospective diagnostic samples against a frozen ploidy model (CASE mode). |
| `GERMLINE_CNV_CALLER_CASE` | `gatk` | Runs CASE-mode Bayesian CNV inference against frozen cohort shards. |
| `POSTPROCESS_CALLS_CASE` | `gatk` | Emits per-sample genotyped segment VCFs in CASE mode. |

---

## Required parameters
* `workflow`: `gcnv` (or invoked automatically within `local` / `full` / `diagnostic`)
* `--samplesheet`: Tab-delimited cohort samplesheet (`sample_id`, `bam`, `bai`).
* `--ref`: Reference genome FASTA with `.fai` and `.dict` files.
* `--probes`: Capture target BED file.
* `--outdir`: Output directory.

### Optional tuning & quality filter parameters
* `--bin_length`: Bin size in bp (`0` for exome targets; `>0` for WGS).
* `--padding`: Target interval padding in bp (default: `250`).
* `--scatter_count`: Max intervals per ADVI shard (default: `5000`; `biobank=2500`).
* `--gcnv_qs_del_min`, `--gcnv_qs_dup_min`, `--gcnv_single_interval_qs_min`: Quality cutoffs (`balanced=100/50/100`, `high_precision=400/400/1000`, `max_sensitivity=50/20/50`).

---

## Output Files
* `out_GCNV/postprocessed/<SAMPLE_ID>.gcnv.vcf.gz` (+ `.tbi`): Genotyped per-sample segment VCFs.
* `out_GCNV/cohort_model/` & `out_GCNV/ploidy_model/`: Reusable frozen models for prospective `diagnostic` CASE runs.
