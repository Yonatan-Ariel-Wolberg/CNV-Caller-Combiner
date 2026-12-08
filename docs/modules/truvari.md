# Truvari (Structural Variant Comparison and Benchmarking Engine)

## Methodology
**Truvari** v5.4.0 (English et al., *Genome Biology* 2022) is the default geometric intra-sample structural variant merging engine in **CNV-Caller-Combiner**:
* **Geometric Reciprocal Overlap & Size Matching**: Collapses redundant multi-caller calls only when SV types agree, reciprocal overlap reaches $\ge 50\%$, and size similarity reaches $\ge 50\%$, preventing over-clustering of nested focal vs. macro-CNVs.
* **Symbolic Allele Compatibility (`--pctseq 0`)**: Explicitly sets `--pctseq 0` because exome read-depth callers emit symbolic alleles (`<DEL>`, `<DUP>`) without nucleotide sequence strings, while setting `--sizemax 50000000` (`params.truvari_sizemax`) to preserve multi-megabase syndromic CNVs.
* **Caller Provenance Preservation**: Tags merged records with contributing callers (`CALLERS`) and support counts (`NUM_CALLERS`) for both rule-based consensus ($k \ge 2$) and full-union ($k \ge 1$) Pathway B CatBoost feature extraction.

---

## Processes in this module
Implemented in `modules/sv-mergers/modules-truvari.nf` (subworkflow `TRUVARI`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `MERGE_VCFS` | `bcftools` | Harmonises sample names/headers, concatenates sorted per-caller VCFs, and normalises multi-allelic records. |
| `COLLAPSE_VCFS` | `truvari` | Executes `truvari collapse --pctseq 0 --sizemax ${params.truvari_sizemax}` with geometric overlap/size thresholds and indexes the collapsed consensus VCF. |

---

## Required parameters
* `workflow`: `truvari` (default merger in `local` / `full` via `--merger truvari`)
* `--ref`: Reference genome FASTA and `.fai` index.
* `--outdir`: Output directory.

### Key parameters
* `--merger`: `'truvari'` (default).
* `--truvari_sizemax`: Maximum SV size retained during collapse (default: `50000000` bp / 50 Mb).

---

## Output Files
* `out_TRUVARI/<SAMPLE_ID>.truvari.collapsed.vcf.gz` (+ `.tbi`): Consolidated geometric consensus VCF.
