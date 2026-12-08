# SURVIVOR (Structural Variant Integration, Comparison, and Reporting)

## Methodology
**SURVIVOR** (Jeffares et al., *Nature Communications* 2017) compares and merges structural and copy-number variants across callers and across cohort samples using breakpoint proximity and SV-type matching:
* **Multi-Caller Intra-Sample Merging**: Clusters calls emitted by disparate algorithms (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth, DRAGEN) for the same proband when SV types (`DEL`/`DUP`) agree and breakpoints fall within the configured distance tolerance.
* **Union ($k \ge 1$) vs. Consensus ($k \ge 2$) Modes**: Supports full-union output (preserving single-caller signals for CatBoost ML feature extraction) as well as multi-caller intersection consensus.
* **Provenance Tracking**: Retains caller support vectors (`SUPP_VEC`, `SUPP`) and caller provenance tags for downstream feature extraction and evaluation.

---

## Processes in this module
Implemented in `modules/sv-mergers/modules-survivor.nf` (subworkflow `SURVIVOR`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `RUN_SURVIVOR_MERGE` | `survivor` | Runs `SURVIVOR merge` across normalised per-caller VCFs for each sample. |
| `BGZIP_INDEX_SURVIVOR` | `pysam` | Standardises headers/provenance tags, coordinate-sorts, bgzips, and tabix-indexes merged SURVIVOR VCFs. |

---

## Required parameters
* `workflow`: `survivor` (or selected via `--merger survivor` in `local` / `full`)
* `--outdir`: Output directory.
* Caller VCF input directories (or upstream normalised caller channels in end-to-end runs).

### Key parameters
* `--merger`: Set to `'survivor'` (default is `'truvari'`).
* `--survivor_inter_distance`: Breakpoint merge window for cohort-wide integration (default: `10000` bp).

---

## Output Files
* `out_SURVIVOR/<SAMPLE_ID>.survivor.vcf.gz` (+ `.tbi`): Intra-sample merged consensus VCFs.
