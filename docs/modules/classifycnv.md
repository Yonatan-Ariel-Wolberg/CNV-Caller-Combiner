# ClassifyCNV ACMG/ClinGen Rubric Cross-Validation Module (`classifycnv.nf`)

## 1. Methodology & Algorithm
To ensure diagnostic robustness and guard against single-engine annotation bias, Stage 15 (Part 2, Phase 6) cross-validates rare cohort CNVs against **ClassifyCNV** (Gurbich & Ilinsky, *BMC Genomics* 2020) — an independent, open-source implementation of the **2019/2020 ACMG / ClinGen technical standards for constitutional CNVs**.

Decoupled from `modules/annotation/annotsv.nf` under the **Single Responsibility Principle (SRP)**, `modules/annotation/classifycnv.nf` allows ClassifyCNV to be executed, upgraded, or toggled independently of AnnotSV database downloads:
* **Format Harmonisation**: Converts the Stage 14 AnnotSV-annotated cohort VCF into a strict 4-column BED (`chrom`, `start`, `end`, `DEL`/`DUP`) via `bin/vcf_to_classifycnv_bed.py`.
* **Parallel ACMG Rubric Scoring**: Executes `ClassifyCNV.py` across `--cores ${task.cpus}` for the target genome build (`hg38` or `hg19`) when `params.classifycnv_path` is provided, producing an auditable `Scoresheet.txt`.
* **VCF Integration**: Stamps independent ClassifyCNV scores and classifications back onto the cohort VCF via `bin/classifycnv_annotate_vcf.py` for direct concordance comparison against Stage 14 AnnotSV tiers ([annotsv.md](annotsv.md)).

---

## Processes in this module
Implemented in `modules/annotation/classifycnv.nf`:

| Process | Label | Function |
| :--- | :--- | :--- |
| `RUN_CLASSIFYCNV` | `pysam` | Converts rare cohort VCF to 4-column BED, runs `ClassifyCNV.py` (when `params.classifycnv_path` is configured), and annotates the cohort VCF with independent ACMG rubric scores. |

---

## Key Parameters
* `params.classifycnv_path`: Path to the local `ClassifyCNV.py` executable (optional; when absent or empty, `RUN_CLASSIFYCNV` gracefully emits pass-through annotated VCF outputs without failing the pipeline).
* `params.genome_build` / `params.build`: Reference build (`GRCh38`/`hg38` or `GRCh37`/`hg19`).
* `params.publish_dir_mode`: Nextflow publish mode (`copy`, `symlink`, `rellink`).

---

## Output Files
* `consensus_classifycnv/cohort.classifycnv-scored.*.vcf.gz` (+ `.tbi`): Cohort VCF enriched with independent ClassifyCNV ACMG scores and pathogenicity classifications.
* `consensus_classifycnv/classifycnv_out/Scoresheet.txt`: Detailed per-CNV ClassifyCNV ACMG rubric breakdown (optional; produced when `params.classifycnv_path` is configured).
