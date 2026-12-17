# CNV-Caller-Combiner: End-to-End Pipeline Workflow

This page explains how **CNV-Caller-Combiner** turns raw exome alignments into verified, clinically interpreted copy number variants (CNVs).

The live pipeline uses a **2-Part, 8-Phase, 20-Stage** architecture. **Part 1** measures analytical validity (whether a call is a real physical CNV). **Part 2** measures clinical utility (whether a rare CNV may explain disease).

> **Companion PhD thesis mapping:** The companion PhD thesis groups this 2-Part, 8-Phase, 20-Stage runtime layout into a consolidated **2-Part, 7-Phase, 17-Stage** taxonomy (combining Stages 1–3, grouping Stages 4–5, and pairing evaluation and clinical annotation steps).

---

## Master Workflow Diagram (2 Parts, 8 Phases, 20 Stages)

```mermaid
flowchart TD
    subgraph INPUTS["Inputs"]
        RAW["Exome Alignments or Reads<br/>(GRCh38 BAM, CRAM, or FASTQ)"]
        REF["Reference Genome FASTA (GRCh38)<br/>+ Optional HPRC v2.1 Pangenome Graph"]
        BED["Exome Capture Target BED<br/>(Agilent, Twist, or Illumina)"]
    end

    subgraph PART1["PART 1: Analytical Validity (Phases 1–5, Stages 1–15)"]
        direction TB

        subgraph PH1["Phase 1 (Stages 1–3): Alignment, Cohort QC &amp; Target BED"]
            S1["Stage 1: Alignment Prep<br/>Forensic CRAM/BAM/FASTQ prep OR<br/>HPRC v2.1 vg giraffe surjection to GRCh38 BAM"]
            S2["Stage 2: Target-Aware Cohort QC<br/>Depth, breadth, sex/ploidy, contamination<br/>Soft QC penalties Omega in [0.10, 1.00]"]
            S3["Stage 3: Target BED Preparation<br/>Control BED or Mosdepth consensus BED<br/>(&gt;= 20x depth across &gt;= 90% of samples)"]
            S1 --> S2 --> S3
        end

        subgraph PH2["Phase 2 (Stages 4–6): Discovery, Filtering &amp; Normalisation"]
            S4["Stage 4: Multi-Caller Discovery<br/>6 local CNV callers: CANOES, CLAMMS, XHMM,<br/>CNVkit, GATK-gCNV, ExomeDepth<br/>+ Optional cloud DRAGEN + SvABA SV assembly"]
            S5["Stage 5: Quality Score Filtering<br/>balanced (default), high_precision,<br/>or max_sensitivity presets"]
            S6["Stage 6: Quality Normalisation<br/>Adjusted Lander–Waterman scaling<br/>onto unified QUAL_norm in [0, 1000]"]
            S4 --> S5 --> S6
        end

        subgraph PH3["Phase 3 (Stages 7–9): Merging &amp; Breakpoint Refinement"]
            S7["Stage 7: Intra-Sample Merge<br/>Truvari (default) or SURVIVOR<br/>cross-caller consensus per sample"]
            S8["Stage 8: Breakpoint Refinement<br/>Reconcile depth calls with SvABA or DRAGEN SV<br/>(zero variant attrition)"]
            S9["Stage 9: Inter-Sample Cohort Merge<br/>Metadata-preserving reciprocal overlap &gt;= 50%<br/>(strict same-SVTYPE matching)"]
            S7 --> S8 --> S9
        end

        subgraph PH4["Phase 4 (Stages 10–13): Feature Extraction &amp; CatBoost ML"]
            S10["Stage 10: Feature Extraction<br/>46 standard features (50 with pangenome)<br/>biophysical, L2R, MAPQ &amp; caller votes"]
            S11["Stage 11: Cohort Feature Database<br/>Unified DuckDB &amp; SQLite feature tables"]
            S12_13["Stages 12–13: CatBoost ML &amp; Rescue<br/>GroupKFold CV, Optuna + TreeSHAP, P &gt;= 0.50<br/>+ Opt-in Hybrid Mb Rescue (&gt;= 1 Mb, k &gt;= 2)<br/>+ Standalone 8-arm --workflow ablation"]
            S10 --> S11 --> S12_13
        end

        subgraph PH5["Phase 5 (Stages 14–15): Dual-Track Evaluation &amp; QC Analytics"]
            S14["Stage 14: Quality Metrics &amp; Funnel<br/>Per-stage counts, DEL:DUP ratio &amp; size spread"]
            S15["Stage 15: Dual-Track Truthset Benchmarks<br/>Track 1 Probe-Level + Track 2 Discrete Variant<br/>(Recall, Precision, F1/F2, MCC, Specificity)"]
        end

        PH1 --> PH2 --> PH3 --> PH4
        PH2 -.-> PH5
        PH3 -.-> PH5
        PH4 -.-> PH5
    end

    subgraph PART2["PART 2: Clinical Utility (Phases 6–8, Stages 16–20)"]
        direction TB

        subgraph PH6["Phase 6 (Stage 16): Viability Firewall &amp; Cohort IAF"]
            S16["Stage 16: Rare Variant Gating<br/>Pre-IAF &lt;1x non-viable library quarantine<br/>+ Cohort IAF &lt;= 1% (unaffected-control &amp; sex-aware)<br/>+ Opt-in outlier sample quarantine (aneuploidy-safe)"]
        end

        subgraph PH7["Phase 7 (Stages 17–18): Parallel Clinical Scoring"]
            S17["Stage 17: AnnotSV v3.5.10<br/>Gene overlap &amp; 5-tier ACMG/ClinGen classes"]
            S18["Stage 18: ClassifyCNV v1.1.1<br/>Independent ACMG/ClinGen rubric scoring"]
            S18B["Opt-in Frequency-Agnostic Scoring<br/>StrVCTVRE v1.10, Collins pHaplo/pTriplo,<br/>EBI DDG2P &amp; offline Phen2Gene v1.2.3 (HPO)"]
        end

        subgraph PH8["Phase 8 (Stages 19–20): Offline Visualisation"]
            S19["Stage 19: SeeNV v1.0.0<br/>Static cohort-contrast PNG infographics"]
            S20["Stage 20: Offline IGV v1.16.0<br/>Standalone carrier-only HTML reports"]
        end

        S16 --> S17
        S16 --> S18
        S17 -.-> S18B
        S17 --> S19
        S18 --> S20
    end

    RAW --> S1
    REF --> S1
    BED --> S3
    S12_13 -->|"Pathway CatBoost (Default: ML before IAF)"| S16
    PH7 -.-> PH5
```

---

## Plain-English Walkthrough

### Part 1: Analytical Validity (Stages 1–15)

#### Phase 1 (Stages 1–3): Alignment, Cohort QC, and Target BED
1. **Stage 1 — Alignment preparation:** The pipeline accepts GRCh38 BAM, CRAM, or paired FASTQ files. It runs forensic checks on headers, indexes, and read counts. If you turn on pangenome mode (`--enable_pangenome_realign true`), reads map to the **HPRC v2.1 pangenome graph** via `vg giraffe` and project directly to linear GRCh38 BAMs. Every local sample uses the same graph so read-depth baselines stay consistent.
2. **Stage 2 — Target-aware cohort QC:** Each library is scored for mean target depth, 10x breadth, duplication rate, mapping rate, cross-sample depth correlation, contamination, and genetic sex/ploidy. You can drop weak libraries (hard QC), keep all libraries with soft sample penalties ($\Omega \in [0.10, 1.00]$), or disable filtering.
3. **Stage 3 — Target BED preparation:** You can use the vendor capture BED directly or build an empirical Mosdepth consensus BED. The consensus BED keeps intervals that reach at least `20x` mean depth in at least `90%` of QC-passed samples, cutting noisy dropout regions.

#### Phase 2 (Stages 4–6): Discovery, Filtering, and Normalisation
4. **Stage 4 — Multi-caller discovery:** Six local CNV callers run in parallel: `CANOES`, `CLAMMS`, `XHMM`, `CNVkit`, `GATK-gCNV`, and `ExomeDepth`. Optional split-read assembly (`SvABA`) refines breakpoints. Optional cloud **Illumina DRAGEN** (`icav2-cli-2.43.0`) can run alongside local callers.
5. **Stage 5 — Quality score filtering:** Each caller uses its own native quality metrics under one of three presets: `balanced` (default), `high_precision`, or `max_sensitivity`.
6. **Stage 6 — Quality score normalisation:** Raw caller scores live on different scales (Phred scores, Bayes Factors, Z-scores). Stage 6 applies adjusted Lander–Waterman probe-length harmonisation and sample QC weights to place every caller on a shared `[0, 1000]` scale (`QUAL_norm`). Normalisation drops zero valid calls.

#### Phase 3 (Stages 7–9): Merging and Breakpoint Refinement
7. **Stage 7 — Intra-sample merge:** Calls from all active callers for one patient are collapsed using **Truvari** (default, reciprocal overlap) or **SURVIVOR**. Provenance tags record every supporting caller (`TOOLS`), agreement count (`CONCORDANCE`), and per-caller scores.
8. **Stage 8 — Breakpoint refinement:** Exon-bounded read-depth intervals are reconciled against split-read breakends from `SvABA` (or `DRAGEN SV`). Unmatched depth calls pass through unchanged so refinement has zero attrition.
9. **Stage 9 — Inter-sample cohort merge:** Per-sample VCFs combine into one multi-sample cohort VCF via metadata-preserving bilateral reciprocal overlap (`>= 50%`) with strict same-SVTYPE matching (`DEL` with `DEL`, `DUP` with `DUP`).

#### Phase 4 (Stages 10–13): Feature Extraction and CatBoost Machine Learning
10. **Stage 10 — Feature extraction:** Each candidate CNV receives **46 standard analytical features** (or **50 features** when pangenome graph alignment is active). Features cover biophysical traits (GC, mappability, size, target/flank probe counts), read-depth log2 ratios (L2R), mapping quality, sample QC penalties, and caller concordance. Chromosome IDs and clinical pathogenicity annotations are excluded to prevent bias and circularity.
11. **Stage 11 — Cohort feature database:** Per-sample feature tables compile into queryable **DuckDB** and **SQLite** databases.
12. **Stages 12–13 — CatBoost training, validation, and Hybrid Megabase Rescue:** **CatBoost** separates true CNVs from technical artefacts using patient- or family-grouped `GroupKFold` cross-validation, Optuna hyperparameter tuning, and TreeSHAP feature selection. Calls passing the default threshold (`P >= 0.50`) advance to Part 2. When `--catboost_clinical_mb_rescue true` is enabled, **Hybrid Clinical Megabase Rescue** also keeps large multi-caller CNVs (`>= 1 Mb` with per-carrier `k >= 2` callers) even if a control-trained model scores them below `0.50`. You can also run native 8-arm linear vs. pangenome ablations with `--workflow ablation`.

#### Phase 5 (Stages 14–15): Dual-Track Evaluation and Quality Analytics
13. **Stage 14 — Callset quality metrics:** Summarises total calls, DEL:DUP balance, size distributions, and multi-stage attrition funnels across the pipeline.
14. **Stage 15 — Dual-track truthset benchmarks:** When a truthset BED is supplied, the pipeline scores every stage on two tracks: **Track 1 (Target Capture Probe-Level)** and **Track 2 (Discrete Variant-Level)**. Both tracks report Recall, Precision, F1, F2, MCC, and Specificity, stratified by type (`DEL`, `DUP`, `Total`) and size (`Small <10 kb`, `Mid-Size 10–100 kb`, `Large >=100 kb`).

---

### Part 2: Clinical Utility (Stages 16–20)

> **Pathway CatBoost (default) vs. Pathway IAF:** By default (`--ml_pathway catboost`, or legacy `B`), CatBoost runs *before* allele-frequency filtering so common benign polymorphisms stay in the analytical validation dataset. Passing `--ml_pathway iaf` (or legacy `A`) runs Stage 16 IAF filtering before CatBoost for rapid rare-only triage.

#### Phase 6 (Stage 16): Viability Quarantine and Internal Allele Frequency Filtering
15. **Stage 16 — Pre-IAF quarantine and cohort IAF (`<= 1%`):** First, a sequencing-viability firewall excludes non-viable failed libraries (`< 1x` mean target depth) *before* allele frequency counts are computed. Next, cohort-internal allele frequency filtering retains rare variants (`IAF <= 1%` by default), using unaffected controls or unrelated founders when a pedigree is given, and sex-aware allele numbers on chrX and chrY. An opt-in post-IAF sample quarantine gate (`--quarantine_outlier_samples true`) removes noisy libraries with extreme call bursts while protecting suspected aneuploidies (`>= 70%` of calls on one chromosome).

#### Phase 7 (Stages 17–18): Parallel Clinical Annotation and Prioritisation
16. **Stage 17 — AnnotSV v3.5.10:** Annotates rare CNVs against RefSeq, Ensembl, ClinVar, ClinGen HI/TS, OMIM, DGV, DECIPHER, and gnomAD-SV, and assigns 5-tier ACMG/ClinGen classes.
17. **Stage 18 — ClassifyCNV v1.1.1:** Runs an independent ACMG/ClinGen rubric check in parallel so clinicians can compare both tools side by side.
18. **Opt-in frequency-agnostic clinical scoring:** For ancestrally diverse cohorts where external frequency databases are sparse, you can enable `--enable_functional_scoring true` (or standalone `--workflow functional_scoring` and `--workflow phen2gene`). This adds **StrVCTVRE v1.10**, **Collins pHaplo/pTriplo** dosage scores, **EBI DDG2P** gene-disease curations, and offline **Phen2Gene v1.2.3** HPO phenotype prioritisation, kept strictly downstream of CatBoost.

#### Phase 8 (Stages 19–20): Offline Clinical Visualisation
19. **Stage 19 — SeeNV v1.0.0:** Generates static PNG infographics contrasting each proband's exonic read depth against the rest of the cohort.
20. **Stage 20 — Offline IGV v1.16.0:** Builds standalone HTML reports with embedded read alignments for offline browser review. Multi-sample VCFs are sliced strictly to each patient's own calls so one patient's variants never appear over another patient's BAM.

---

## Reproducibility, Containers, and Telemetry

* **28 version-pinned containers:** Every tool version is locked by SHA-256 digest in [containers/container_manifest.lock.json](../containers/container_manifest.lock.json). **27 of 28** run strictly locally via Apptainer, Singularity, Docker, or Podman; optional cloud Illumina DRAGEN (`icav2-cli-2.43.0`) is the sole cloud exception.
* **Process telemetry (`-profile denet`):** Add `denet` to `-profile` to log per-task CPU, peak RSS memory, and I/O traces and auto-generate right-sized Nextflow resource rules on completion.
