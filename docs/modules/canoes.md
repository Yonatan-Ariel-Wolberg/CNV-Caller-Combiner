# CANOES (Copy Number Estimation with a Negative Binomial Model from Exome Sequencing)

## Methodology
**CANOES** (Backenroth et al., *Nucleic Acids Research* 2014) is a read-depth-based germline Copy Number Variation (CNV) caller engineered for whole-exome sequencing (WES) data. Because WES captures discrete exons rather than uniform whole genomes, per-interval read counts exhibit substantial over-dispersion driven by GC content, probe length, and hybrid-capture kinetics.

CANOES models discrete target read counts across a cohort using a **Negative Binomial distribution** coupled with a **Hidden Markov Model (HMM)**:
* **Negative Binomial Dispersion**: Accounts for count over-dispersion ($\mathrm{Var}(Y) > \mathbb{E}[Y]$) via target-specific dispersion parameters $\phi_i$.
* **GC-Content & Depth Covariates**: Fits expected read depth against target GC content, target length, and sample-level sequencing depth.
* **Viterbi HMM Decoding**: Segments consecutive exons into copy-loss (CN0/CN1), diploid (CN2), and duplication (CN3+) states per chromosome.
* **Likelihood Scoring**: Emits Phred-scaled likelihood confidence metrics (`Q_SOME`, `Q_EXACT`) comparing variant states against the diploid baseline.

---

## Processes in this module
Implemented in `modules/callers/modules-canoes.nf` (subworkflow `CANOES`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `CALC_GC_CANOES` | `gatk` | Computes per-target GC content per chromosome via `gatk AnnotateIntervals`. |
| `BATCH_BAMS` | `canoes_R` | Splits cohort BAM lists into fixed-size batches (`params.canoes_batch_size`, default `100`) to stay within OS file-descriptor limits. |
| `GEN_READ_COUNTS` | `bedtools` | Quantifies target read counts in parallel per chromosome and BAM batch via `bedtools multicov`. |
| `MERGE_READ_COUNTS` | `bedtools` | Combines batched read-count tables into unified per-chromosome cohort count matrices. |
| `RUN_CANOES` | `canoes` | Executes `bin/run_canoes.R` per chromosome (with optional `params.reference_samples` gating) to call raw CNVs. |
| `COMBINE_CANOES_CNVS` | `canoes` | Merges per-chromosome raw CANOES CSV tables into per-sample call files. |
| `CONVERT_CANOES_TO_VCF` | `pysam` | Converts CANOES CSV records into standardised VCF 4.2 files with `SVTYPE`, `END`, `SVLEN`, `Q_SOME`, and `Q_EXACT`. |
| `BGZIP_SORT_INDEX_VCF` | `bcftools` | Sorts, bgzips, and tabix-indexes per-sample VCFs for downstream filtering and merging. |

---

## Required parameters
* `workflow`: `canoes` (or invoked automatically within `local` / `full`)
* `--samplesheet`: Tab-delimited cohort samplesheet (`sample_id`, `bam`, `bai`).
* `--ref`: Reference genome FASTA (with companion `.fai` index).
* `--probes` (or `--probes_bed` / `--targets`): Exome capture target BED file.
* `--outdir`: Output directory.

### Optional tuning & quality filter parameters
* `--canoes_batch_size`: BAMs per `bedtools multicov` task (default: `100`; `small=50`, `medium=100`, `large=200`, `biobank=250`).
* `--canoes_q_some_min`: Minimum `Q_SOME` threshold (`balanced=65`, `high_precision=80`, `max_sensitivity=50`).
* `--canoes_min_size`: Minimum CNV length in bp (`balanced=500`, `high_precision=1000`, `max_sensitivity=0`).
* `--reference_samples`: Optional file of QC-certified baseline sample IDs for asymmetric calling.

---

## Output Files
* `out_CANOES/<SAMPLE_ID>.canoes.vcf.gz` (+ `.tbi`): Sorted, indexed CANOES CNV VCFs.
* `out_CANOES/<CHR>/`: Per-chromosome GC tables and read-count matrices.
