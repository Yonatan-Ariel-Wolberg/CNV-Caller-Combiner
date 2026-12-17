# CNV-Caller-Combiner Architecture: 2 Parts, 8 Phases, 20 Stages

This document is the single source of truth for how **CNV-Caller-Combiner** is structured, how each of the **20 canonical stages** maps to modular Nextflow DSL2 subworkflows, and how to run the pipeline either **end-to-end** or **stage-by-stage** with 100% identical processes and parameters.

---

## High-Level Architecture Diagram

```mermaid
flowchart TD
    subgraph P1["PART 1: ANALYTICAL VALIDITY (Phases 1–5, Stages 1–15)"]
        direction TB
        PH1["Phase 1 (Stages 1–3): Pre-processing<br/>1. Pangenome surjection & GRCh38 BAM<br/>2. Cohort QC (Soft / Enabled / Disabled)<br/>3. Target BED (Soft / Control / Mosdepth)<br/><i>subworkflows/phase1_preprocessing.nf</i>"]
        PH2["Phase 2 (Stages 4–6): Discovery & Normalisation<br/>4. CNV Calling (6 local + DRAGEN) & SV Calling (SvABA / DRAGEN SV)<br/>5. Caller-Specific Quality Score Filtering<br/>6. Quality Score Normalisation (Adjusted Lander–Waterman)<br/><i>subworkflows/phase2_calling.nf</i>"]
        PH3["Phase 3 (Stages 7–9): Merging & Refinement<br/>7. Intra-Sample, Inter-Tool Merge (Truvari / SURVIVOR)<br/>8. Breakpoint Refinement (CNV + SV)<br/>9. Inter-Sample Cohort Merge (Truvari / SURVIVOR)<br/><i>subworkflows/phase3_merging.nf</i>"]
        PH4["Phase 4 (Stages 10–13): Machine Learning Triage<br/>10. Feature Extraction<br/>11. Cohort-Level Feature Database (DuckDB / SQLite)<br/>12. CatBoost Classifier Training<br/>13. CatBoost in silico Validation / Inference<br/><i>subworkflows/phase4_ml.nf</i>"]
        PH5["Phase 5 (Stages 14–15): Benchmarking & QC Analytics<br/>14. Quality Metric Extraction, Calculation & Plotting<br/>15. Performance Metric Calculation & Plotting (when truthset provided)<br/><i>subworkflows/phase5_evaluation.nf</i>"]

        PH1 --> PH2 --> PH3 --> PH4
        PH2 -.-> PH5
        PH3 -.-> PH5
        PH4 -.-> PH5
    end

    subgraph P2["PART 2: CLINICAL UTILITY (Phases 6–8, Stages 16–20)"]
        direction TB
        PH6["Phase 6 (Stage 16): Rare Variant Gating<br/>16. Internal Allele Frequency (IAF) Filtering<br/><i>subworkflows/phase6_to_8_clinical.nf</i>"]
        PH7["Phase 7 (Stages 17–18): Clinical ACMG Scoring<br/>17. Variant Annotation & ACMG Scoring (AnnotSV)<br/>18. Independent ACMG Scoring (ClassifyCNV)<br/><i>subworkflows/phase6_to_8_clinical.nf</i>"]
        PH8["Phase 8 (Stages 19–20): Visual Decision Support<br/>19. Static Visualisation (SeeNV Infographics)<br/>20. Interactive Visualisation (Offline IGV HTML)<br/><i>subworkflows/phase6_to_8_clinical.nf</i>"]

        PH6 --> PH7 --> PH8
    end

    PH4 -->|"Pathway CatBoost (Canonical Default)"| PH6
    PH7 -.-> PH5
```

> **Pathway CatBoost vs. Pathway IAF:** By default (`--ml_pathway catboost`, or legacy `B`), **Analytical Validity** (Stages 12–13 CatBoost) runs before **Clinical Utility** (Stage 16 IAF filtering), preserving common benign polymorphisms in the training/validation manifold. Passing `--ml_pathway iaf` (or legacy `A`) runs Stage 16 IAF filtering before Stage 13 CatBoost for high-throughput exploratory triage.

---

## Complete 20-Stage Reference Matrix

| Stage | Part & Phase | Stage Name | Subworkflow | Core Process(es) | Standalone `--workflow` |
| :---: | :--- | :--- | :--- | :--- | :--- |
| **1** | Part 1, Phase 1 | Pangenome surjection & GRCh38 BAM conversion | `subworkflows/phase1_preprocessing.nf` | `CONVERT_CRAM_TO_BAM_VERIFIED`, `VG_GIRAFFE_SURJECT_TO_BAM`, `FINALISE_PANGENOME_BAM` | `pangenome_realign`, `pangenome_align_fastq`, `cram_to_bam`, `fastq_to_bam` |
| **2** | Part 1, Phase 1 | Cohort QC (Soft Penalisation / Enabled / Disabled) | `subworkflows/phase1_preprocessing.nf` | `SAMTOOLS_QC_BAM`, `QUALIMAP`, `INFER_SEX_AND_PLOIDY`, `ESTIMATE_CONTAMINATION`, `MULTIQC` | `qc` |
| **3** | Part 1, Phase 1 | Target BED (Soft Penalisation / Control / Mosdepth Consensus) | `subworkflows/phase1_preprocessing.nf` | `RUN_MOSDEPTH`, `BUILD_CONSENSUS`, `CONVERT_BED_TO_INTERVAL_LIST` | `mosdepth_consensus` |
| **4** | Part 1, Phase 2 | CNV Calling (`CANOES`, `CLAMMS`, `CNVkit`, `ExomeDepth`, `GATK-gCNV`, `XHMM`; `DRAGEN`) & SV Calling (`SvABA`; `DRAGEN SV`) | `subworkflows/phase2_calling.nf` | `CANOES`, `CLAMMS`, `CNVKIT`, `EXOMEDEPTH`, `GATK_GCNV`, `XHMM`, `DRAGEN`, `SVABA` | `canoes`, `clamms`, `cnvkit`, `exomedepth`, `gcnv`, `xhmm`, `dragen`, `svaba` |
| **5** | Part 1, Phase 2 | Caller-Specific Quality Score Filtering | `subworkflows/phase2_calling.nf` | `FILTER_<CALLER>_QUALITY` (`balanced` / `high_precision` / `max_sensitivity`) | `filter` |
| **6** | Part 1, Phase 2 | Caller-Specific Quality Score Normalisation (Adjusted Lander–Waterman) | `subworkflows/phase2_calling.nf` | `NORMALISE_CNV_QUALITY_SCORES` (`QUAL_norm` $\in [0, 1000]$) | `normalise` |
| **7** | Part 1, Phase 3 | Intra-Sample, Inter-Tool CNV Merging (`Truvari` or `SURVIVOR`) | `subworkflows/phase3_merging.nf` | `TRUVARI` / `SURVIVOR` | `merge`, `truvari`, `survivor` |
| **8** | Part 1, Phase 3 | Breakpoint Refinement (Local CNV+SvABA or Cloud CNV+DRAGEN SV) | `subworkflows/phase3_merging.nf` | `RUN_BREAKPOINT_REFINEMENT` (`REFINE_CONSENSUS_BREAKPOINTS`) | `refine` |
| **9** | Part 1, Phase 3 | Inter-Sample Cohort CNV Merging (`Truvari` or `SURVIVOR`) | `subworkflows/phase3_merging.nf` | `MERGE_CONSENSUS_COHORT` | `cohort_merge` |
| **10** | Part 1, Phase 4 | Feature Extraction (biophysical, coverage ratio, votes, MAPQ) | `subworkflows/phase4_ml.nf` | `FEATURE_EXTRACTION` | `feature_extraction` |
| **11** | Part 1, Phase 4 | Cohort-Level Feature Database Construction | `subworkflows/phase4_ml.nf` | `BUILD_COHORT_FEATURE_DATABASE` (DuckDB / SQLite / Parquet) | `cohort_db` |
| **12** | Part 1, Phase 4 | CatBoost Classifier Training (GroupKFold CV) | `subworkflows/phase4_ml.nf` | `RUN_CATBOOST_PREDICT` (or legacy `TRAIN`) | `train` |
| **13** | Part 1, Phase 4 | CatBoost *in silico* Validation & Diagnostic Inference | `subworkflows/phase4_ml.nf` | `RUN_CATBOOST_PREDICT` (supports `--catboost_pretrained_model`) | `predict` |
| **14** | Part 1, Phase 5 | Quality Metric Extraction, Calculation & Plotting | `subworkflows/phase5_evaluation.nf` | `ASSESS_CALLSET_QUALITY_METRICS`, `COMPILE_ALL_STAGES_QUALITY_REPORT`, `GENERATE_ATTRITION_FUNNEL` | `evaluate` |
| **15** | Part 1, Phase 5 | Performance Metric Calculation & Plotting (when truthset provided) | `subworkflows/phase5_evaluation.nf` | `EVALUATE_COMPARATIVE`, `EVALUATE_ANALYTICAL_VALIDITY_COMBOS` | `evaluate` |
| **16** | Part 2, Phase 6 | Internal Allele Frequency (IAF) Filtering | `subworkflows/phase6_to_8_clinical.nf` | `BCFTOOLS_FLATTEN_COHORT`, `FILTER_RARE_CNVS`, `FILTER_VCF_BY_RARE_REGIONS` | `iaf` |
| **17** | Part 2, Phase 7 | Variant Annotation & ACMG Scoring (`AnnotSV`) | `subworkflows/phase6_to_8_clinical.nf` | `DOWNLOAD_ANNOTSV_DB`, `RUN_ANNOTSV`, `STRATIFY_VCF_BY_ACMG`, `ADD_ACMG_ANNOTATIONS` | `annotate` |
| **18** | Part 2, Phase 7 | Independent ACMG Scoring (`ClassifyCNV`) | `subworkflows/phase6_to_8_clinical.nf` | `CLASSIFYCNV_PREP_BED`, `CLASSIFYCNV_SCORE`, `CLASSIFYCNV_ANNOTATE_VCF` | `classifycnv` |
| **19** | Part 2, Phase 8 | Static Visualisation (`SeeNV`) | `subworkflows/phase6_to_8_clinical.nf` | `SEENV_BUILD_COHORT_DB`, `SEENV_GENERATE_INFOGRAPHICS` | `seenv`, `visualize` |
| **20** | Part 2, Phase 8 | Interactive Offline Visualisation (`IGV`) | `subworkflows/phase6_to_8_clinical.nf` | `SPLIT_COHORT_VCF`, `GENERATE_IGV_REPORT` | `igv`, `visualize` |

---

## Staged vs. Continuous Execution Parity

Every standalone `--workflow` mode delegates to the **exact same phase subworkflows** and process definitions used by `--workflow local`, `--workflow diagnostic`, `--workflow full`, and `--workflow full_with_dragen`.

### Example 1: Single Automated End-to-End Run (Stages 1–20)
```bash
nextflow run main.nf \
  -profile slurm,apptainer,medium,balanced \
  --workflow local \
  --samplesheet_bams samplesheet.tsv \
  --ref GRCh38.fa --probes targets.bed \
  --run_seenv true --run_igv true \
  --outdir ./results_end_to_end -resume
```

### Example 2: Reusing Stage 4 Raw Caller VCFs Across Filter / Merger Suites (`--prebuilt_caller_vcfs`)
If you already ran Stage 4 calling (e.g., `out_CANOES/`, `out_CLAMMS/`, `out_CNVKIT/`, `out_EXOMEDEPTH/`, `out_GCNV/`, `out_XHMM/`) and want to test a different filtering preset (`high_precision` vs `max_sensitivity`) or merger (`truvari` vs `survivor`) without re-running callers:
```bash
nextflow run main.nf \
  -profile slurm,apptainer,medium,high_precision \
  --workflow local \
  --prebuilt_caller_vcfs /path/to/completed_run_outdir \
  --merger survivor \
  --samplesheet_bams samplesheet.tsv \
  --ref GRCh38.fa --probes targets.bed \
  --outdir ./results_reused_stage4 -resume
```

### Example 3: Running Individual Stages Step-by-Step
```bash
# Stage 5 (filter only)
nextflow run main.nf -profile standard,docker,balanced --workflow filter \
  --canoes_dir out_CANOES/vcfs --exomedepth_dir out_EXOMEDEPTH/vcfs --outdir ./stage5

# Stage 6 (Lander-Waterman quality normalisation)
nextflow run main.nf -profile standard,docker --workflow normalise \
  --vcf_dir ./stage5/out_CANOES/vcfs --caller CANOES --outdir ./stage6

# Stage 7 (intra-sample merge; skip re-filtering/re-normalising since Stages 5-6 already ran)
nextflow run main.nf -profile standard,docker --workflow merge --merger truvari \
  --canoes_dir ./stage6/out_CANOES --exomedepth_dir ./stage6/out_EXOMEDEPTH \
  --skip_quality_filtering true --skip_normalisation true --outdir ./stage7

# Stage 8 (breakpoint refinement) -> Stage 9 (cohort merge) -> Stage 16 (IAF) -> Stages 17-18 (ACMG) -> Stages 19-20 (SeeNV + IGV)
nextflow run main.nf -profile standard,docker --workflow refine --merged_vcf_dir ./stage7/out_TRUVARI --sv_vcf_dir ./out_SVABA --outdir ./stage8
nextflow run main.nf -profile standard,docker --workflow cohort_merge --vcf_dir ./stage8/consensus_refined --outdir ./stage9
nextflow run main.nf -profile standard,docker --workflow annotate --cohort_vcf ./stage9/consensus_cohort/cohort.vcf.gz --probes targets.bed --outdir ./stage17
nextflow run main.nf -profile standard,docker --workflow visualize --cohort_vcf ./stage17/consensus_classifycnv/cohort*.vcf.gz --samplesheet_bams samplesheet.tsv --ref GRCh38.fa --probes targets.bed --outdir ./stage19_20
```

---

## Codebase Map (Where Everything Lives)

```text
CNV-Caller-Combiner/
├── main.nf                         # Thin, readable entry-point router (~680 lines)
├── lib/
│   └── WorkflowUtils.groovy        # Shared aliases, 20-stage map, caller logic & help banner
├── subworkflows/
│   ├── phase1_preprocessing.nf     # Part 1, Phase 1 (Stages 1–3)
│   ├── phase2_calling.nf           # Part 1, Phase 2 (Stages 4–6 + --prebuilt_caller_vcfs)
│   ├── phase3_merging.nf           # Part 1, Phase 3 (Stages 7–9)
│   ├── phase4_ml.nf                # Part 1, Phase 4 (Stages 10–13)
│   ├── phase5_evaluation.nf        # Part 1, Phase 5 (Stages 14–15)
│   └── phase6_to_8_clinical.nf     # Part 2, Phases 6–8 (Stages 16–20)
├── modules/                        # Atomic single-responsibility process modules
├── conf/
│   ├── resources.config            # Per-process CPU, RAM, walltime, retry & scratch rules
│   ├── executors.config            # SLURM, PBS, SGE, AWS/GCP/Azure, Docker/Podman/Apptainer
│   └── test.config                 # Self-contained synthetic chr22 smoke-test profile
├── bin/                            # Standalone Python/R/Bash worker scripts & debug libs
├── containers/                     # Dockerfiles, Apptainer .def recipes & manifest lockfile
├── templates/                      # Zero-institutional-path portable params JSON templates
└── tests/                          # Automated pytest unit, DAG & portability regression suite
```
