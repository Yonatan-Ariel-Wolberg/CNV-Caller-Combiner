# XHMM (eXome Hidden Markov Model)

## Methodology
**XHMM** (Fromer et al., *AJHG* 2012) detects germline copy-number variation from whole-exome sequencing read depth by removing systematic capture batch noise via **Principal Component Analysis (PCA) / Singular Value Decomposition (SVD)**:
* **Depth Matrix Construction**: Computes per-target read depth across all cohort samples (`GATK_DOC`) and merges them into an $N \times M$ sample-by-target depth matrix (`COMBINE_DOC`).
* **Target & Sample QC Filtering**: Removes extreme-GC, low-complexity, or high-variance targets and outlier samples (`FILTER_SAMPLES`).
* **PCA / SVD Denoising & Z-Scoring**: Decomposes the centered read-depth matrix via SVD (`RUN_PCA`), projects out top variance components driven by technical batch effects (`NORMALISE_PCA`), and z-scores residuals (`FILTER_ZSCORE`).
* **Viterbi HMM Discovery & Genotyping**: Segments z-scores into deletion, diploid, and duplication states (`DISCOVER_CNVS`) and calculates Phred-scaled quality metrics (`SQ`, `NQ`, `EQ`) via `GENOTYPE_CNVS`.

---

## Processes in this module
Implemented in `modules/callers/modules-xhmm.nf` (subworkflow `XHMM`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `GATK_DOC` | `gatk` | Runs GATK `DepthOfCoverage` per sample across target intervals (right-sized 2 CPUs / 12 GB RAM). |
| `COMBINE_DOC` | `xhmm` | Merges per-sample `sample_interval_summary` tables into a single cohort read-depth matrix. |
| `CALC_GC_XHMM` | `gatk` | Computes target GC content via GATK `AnnotateIntervals` to identify extreme-GC intervals. |
| `FILTER_SAMPLES` | `xhmm` | Centers targets and filters extreme-GC, low-depth, or high-variance intervals and outlier samples. |
| `RUN_PCA` | `xhmm` | Performs SVD/PCA decomposition on the filtered cohort depth matrix. |
| `NORMALISE_PCA` | `xhmm` | Projects out top principal components explaining systematic batch variance. |
| `FILTER_ZSCORE` | `xhmm` | Filters and z-normalises the PCA-denoised matrix by sample. |
| `FILTER_RD` | `xhmm` | Filters original read-depth matrix to match retained targets and samples. |
| `DISCOVER_CNVS` | `xhmm` | Executes Viterbi HMM CNV discovery (`xhmm --discover`) using `params.xhmm_conf`. |
| `GENOTYPE_CNVS` | `xhmm` | Genotypes discovered CNVs across all samples (`xhmm --genotype`) into a cohort VCF. |
| `SPLIT_VCF` | `bcftools` | Splits the cohort VCF into sorted, bgzipped, indexed per-sample XHMM VCFs. |

---

## Required parameters
* `workflow`: `xhmm` (or invoked automatically within `local` / `full`)
* `--samplesheet`: Tab-delimited cohort samplesheet (`sample_id`, `bam`, `bai`).
* `--ref`: Reference genome FASTA and `.fai` index.
* `--probes`: Capture target BED file.
* `--xhmm_conf`: XHMM HMM parameters file (e.g. `params/xhmm.conf`).
* `--outdir`: Output directory.

### Optional tuning & quality filter parameters
* `--xhmm_batch_size`: Batch size for GATK DepthOfCoverage grouping (`small=25`, `medium=50`, `large=100`).
* `--xhmm_sq_min`, `--xhmm_ndq_min`, `--xhmm_eq_min`: Quality cutoffs (`balanced=50/30/30`, `high_precision=60/60/60`, `max_sensitivity=30/0/0`).
* `--xhmm_min_size`: Minimum CNV length in bp (`balanced=500`, `high_precision=1000`, `max_sensitivity=0`).

---

## Output Files
* `out_XHMM/<SAMPLE_ID>.xhmm.vcf.gz` (+ `.tbi`): Per-sample genotyped XHMM CNV VCFs.
