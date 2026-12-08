# CNVkit (Copy Number Variation Toolkit)

## Methodology
**CNVkit** (Talevich et al., *PLOS Computational Biology* 2016) models both **on-target** captured exons and **off-target** intronic/intergenic ("antitarget") reads to detect CNVs across scales from single exons to whole chromosome arms:
* **Accessible Regions & Dual Binning**: Identifies sequenceable genome regions (`access`) and partitions intervals into on-target capture bins plus ~100 kb off-target antitarget bins (`autobin`). Because antitarget bins rely on off-target reads, CNVkit receives **un-sliced** whole-exome BAMs.
* **Pooled Reference & Bias Correction**: Builds a cohort pooled reference (`reference`) correcting for GC content, sequence edge effects, and repeat/mappability density, producing normalised $\log_2$ depth ratios (`.cnr`).
* **Circular Binary Segmentation (CBS) & Genotyping**: Segments $\log_2$ ratios into discrete copy-number regions (`.cns`), calls integer copy numbers, and exports standardised VCF 4.2 records.

---

## Processes in this module
Implemented in `modules/callers/modules-cnvkit.nf` (subworkflow `CNVKIT`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `GENERATE_ACCESS` | `cnvkit` | Computes sequence-accessible regions from the reference FASTA (`cnvkit.py access`). |
| `AUTOBIN` | `cnvkit` | Generates target and off-target antitarget bin BEDs (`cnvkit.py autobin`). |
| `COVERAGE` | `cnvkit` | Quantifies on-target (`.targetcoverage.cnn`) and antitarget (`.antitargetcoverage.cnn`) depth per sample (4 CPUs matching concurrent `-p 2` workers). |
| `CREATE_POOLED_REFERENCE` | `cnvkit` | Builds a cohort pooled reference baseline (`.cnn`) from control/reference samples (`params.reference_samples` supported). |
| `CALL_CNV` | `cnvkit` | Runs `cnvkit.py fix`, CBS `segment`, and integer copy-number `call` per sample. |
| `EXPORT_RESULTS` | `cnvkit` | Exports called segments to VCF format (`cnvkit.py export vcf`). |
| `FILTER_CNVKIT_CNVS` | `bcftools` | Filters diploid/non-variant records, sorts, bgzips, and indexes per-sample CNVkit VCFs. |

---

## Required parameters
* `workflow`: `cnvkit` (or invoked automatically within `local` / `full`)
* `--samplesheet`: Tab-delimited cohort samplesheet (`sample_id`, `bam`, `bai`).
* `--ref`: Reference genome FASTA and `.fai` index.
* `--probes`: Capture target BED file.
* `--refflat`: RefFlat gene annotation file for target gene labelling.
* `--outdir`: Output directory.

### Quality filter parameters
* `--cnvkit_min_size`: Minimum CNV size in bp (`balanced=5000`, `high_precision=10000`, `max_sensitivity=1000`).
* `--cnvkit_min_probes`: Minimum supporting bins/probes (`balanced=3`, `high_precision=5`, `max_sensitivity=2`).
* `--cnvkit_gq_threshold`: Genotype quality threshold (default: `1`).

---

## Output Files
* `out_CNVKIT/<SAMPLE_ID>.cnvkit.vcf.gz` (+ `.tbi`): Filtered, sorted, indexed CNVkit VCFs.
* `out_CNVKIT/*.cnr` / `*.cns`: Per-sample $\log_2$ ratio and segmented copy-number tables.
