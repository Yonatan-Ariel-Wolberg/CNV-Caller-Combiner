# ExomeDepth (Beta-Binomial Exome CNV Calling)

## Methodology
**ExomeDepth** (Plagnol et al., *Bioinformatics* 2012) calls germline copy number variants from whole-exome read counts using a **Beta-Binomial** likelihood model paired with dynamic sample-specific reference selection:
* **Beta-Binomial Over-Dispersion Model**: Models read-count proportions between a test sample and its matched reference set with an explicitly estimated dispersion parameter $\phi$, capturing technical capture variance that Poisson models underestimate.
* **Dynamic Forward Reference Selection**: For each proband, greedily selects the subset of cohort controls (restricted to `params.reference_samples` when asymmetric baseline gating is enabled) maximising pairwise read-count correlation (typically $r \ge 0.97$).
* **Hidden Markov Model & Bayes Factors**: Decodes multi-exon deletions and duplications along each chromosome and quantifies evidence via log10 Bayes Factors (`BF`).

---

## Processes in this module
Implemented in `modules/callers/modules-exomedepth.nf` (subworkflow `EXOMEDEPTH`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `PREPARE_EXOMEDEPTH_TARGETS` | `bedtools` | Formats capture intervals into a clean 4-column target BED (`chrom`, `start`, `end`, `name`). |
| `BATCH_BAMS_EXOMEDEPTH` | `canoes_R` | Splits cohort BAM lists into manageable batches (`params.exomedepth_batch_size`, default `50`). |
| `GEN_EXOMEDEPTH_COUNTS` | `bedtools` | Quantifies per-exon read counts per BAM batch via `bedtools multicov`. |
| `MERGE_EXOMEDEPTH_COUNTS` | `local` | Assembles batched counts into a unified cohort read-count matrix (runs locally, 1 CPU). |
| `RUN_EXOMEDEPTH` | `exomedepth` | Runs `bin/run_exomedepth.R` (ExomeDepth v1.1.16) to select dynamic references and call CNVs. |
| `CONVERT_EXOMEDEPTH_TO_VCF` | `pysam` | Converts ExomeDepth tabular calls into VCF 4.2 records (`SVTYPE`, `END`, `SVLEN`, `BF`, `NEXONS`). |
| `BGZIP_SORT_INDEX_VCF` | `bcftools` | Sorts, bgzips, and tabix-indexes per-sample ExomeDepth VCFs. |

---

## Required parameters
* `workflow`: `exomedepth` (or invoked automatically within `local` / `full`)
* `--samplesheet`: Tab-delimited cohort samplesheet (`sample_id`, `bam`, `bai`).
* `--ref`: Reference genome FASTA and `.fai` index.
* `--probes`: Capture target BED file.
* `--outdir`: Output directory.

### Optional tuning & quality filter parameters
* `--exomedepth_batch_size`: BAMs per `bedtools multicov` task (default: `50`; `small=25`, `medium=50`, `large=100`).
* `--exomedepth_bf_min`: Minimum Bayes Factor threshold (`balanced=10.0`, `high_precision=30.0`, `max_sensitivity=5.0`).
* `--exomedepth_min_size`: Minimum CNV size in bp (`balanced=500`, `high_precision=1000`, `max_sensitivity=0`).
* `--reference_samples`: Optional file of QC-certified baseline sample IDs for asymmetric reference selection.

---

## Output Files
* `out_EXOMEDEPTH/<SAMPLE_ID>.exomedepth.vcf.gz` (+ `.tbi`): Sorted, indexed ExomeDepth CNV VCFs.
