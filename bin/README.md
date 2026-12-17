# Helper Scripts and Executables (`bin/`)

This directory holds the worker scripts, forensic auditors, clinical scoring tools, telemetry analysers, and shared libraries used by **CNV-Caller-Combiner**. Nextflow adds `bin/` to `PATH` inside every pipeline task automatically.

---

## 1. Alignment, Format Conversion & Data Acquisition

These scripts align paired FASTQ files, convert between SAM, BAM, CRAM, and FASTQ under strict forensic checks, and fetch public reference or benchmark data.

| Script | Purpose |
| :--- | :--- |
| [align_fastq_to_bam_verified.sh](align_fastq_to_bam_verified.sh) | Aligns paired FASTQs to GRCh38 with BWA-MEM, sorts and indexes the BAM, and runs 20 forensic checks on reads, headers, and target coverage. |
| [align_fastq_to_bam_sanger_verified.sh](align_fastq_to_bam_sanger_verified.sh) | Runs the Sanger NPG alignment lineage (PhiX screen, `fastp` trim, BWA-MEM `-K 100000000 -Y`, `fixmate`, `markdup`, `calmd`, and 25 forensic checks) to produce a certified BAM. |
| [align_fastq_to_cram_verified.sh](align_fastq_to_cram_verified.sh) | Aligns paired FASTQs directly to reference-compressed CRAM with forensic checks and `.crai` indexing. |
| [align_fastq_to_cram_sanger_verified.sh](align_fastq_to_cram_sanger_verified.sh) | Runs the Sanger NPG FASTQ-to-BAM workflow and converts the verified BAM to reference-compressed CRAM + `.crai`. |
| [align_fastq_to_sam_verified.sh](align_fastq_to_sam_verified.sh) | Aligns paired FASTQs to forensically verified SAM format for debugging or piping. |
| [convert_bam_to_fastq_verified.sh](convert_bam_to_fastq_verified.sh) | Extracts paired FASTQ mates from BAM with `samtools collate` and verifies read conservation and gzip integrity. |
| [convert_bam_to_sam_verified.sh](convert_bam_to_sam_verified.sh) | Converts BAM to SAM while checking headers, read counts, and stream completeness. |
| [convert_cram_to_fastq_verified.sh](convert_cram_to_fastq_verified.sh) | Extracts reference-guided paired FASTQs from CRAM with 12 forensic checks before pangenome or linear realignment. |
| [convert_cram_to_sam_verified.sh](convert_cram_to_sam_verified.sh) | Decompresses CRAM to verified SAM using the matching reference FASTA. |
| [convert_sam_to_bam_verified.sh](convert_sam_to_bam_verified.sh) | Compresses and coordinate-sorts SAM to indexed BAM with BGZF EOF and flagstat checks. |
| [convert_sam_to_cram_verified.sh](convert_sam_to_cram_verified.sh) | Compresses SAM to reference-encoded CRAM + `.crai` with forensic verification. |
| [convert_sam_to_fastq_verified.sh](convert_sam_to_fastq_verified.sh) | Extracts paired FASTQ mates from SAM with strict mate-pairing and gzip checks. |
| [parallel_download.py](parallel_download.py) | Multi-threaded HTTP range-request downloader with gzip/tar and optional SHA-256 checks (used for AnnotSV databases). |
| [download_1kgp_50_exomes.sh](download_1kgp_50_exomes.sh) | Downloads 50 harmonised African 1000 Genomes Phase 3 exomes (YRI, LWK, GWD, MSL, ESN; Broad Institute HiSeq 2000, Agilent v2). |
| [download_sample_fastqs_s3.sh](download_sample_fastqs_s3.sh) | Downloads one 1000 Genomes paired FASTQ run from AWS S3 with ENA fallback and gzip auditing. |
| [sync_1kgp_multirun_fastqs_s3.py](sync_1kgp_multirun_fastqs_s3.py) | Downloads multi-lane 1000 Genomes FASTQs from S3, checks MD5 and gzip integrity, and merges lanes losslessly without breaking `-resume` mtimes. |
| [prepare_1kgp_eur_control.py](prepare_1kgp_eur_control.py) | Prepares the harmonised n=20 1000 Genomes European (CEU) control cohort and GRCh38-lifted exome truthset. |

---

## 2. Forensics & Quality Control

These scripts audit raw inputs, measure library quality, infer sex and contamination, build consensus capture BEDs, and quarantine failed samples.

| Script | Purpose |
| :--- | :--- |
| [audit_capture_kit_forensics.py](audit_capture_kit_forensics.py) | Read-only pre-flight auditor matching candidate capture BEDs against cohort BAM/CRAM coverage and bait-edge decay, with clinical IDs redacted by default. |
| [audit_fastq_pair_forensics.py](audit_fastq_pair_forensics.py) | Pre-flight paired-FASTQ auditor checking gzip EOF, modulo-4 blocks, mate sync, Phred scale, Q20/Q30 yield, GC balance, N-content, and adapters. |
| [combine_picard_qc_metrics.sh](combine_picard_qc_metrics.sh) | Aggregates Picard `CollectHsMetrics` and `CollectInsertSizeMetrics` across samples by exact header name for CLAMMS. |
| [compile_quality_summary.py](compile_quality_summary.py) | Compiles per-stage callset quality summaries (`*_quality_summary.txt`) into Markdown and TSV comparison tables. |
| [compute_sample_qc_penalties.py](compute_sample_qc_penalties.py) | Computes each library's continuous soft QC penalty $\Omega_j \in [0.10, 1.00]$ and quality tier across depth, breadth, duplication, mapping rate, and correlation. |
| [estimate_contamination.py](estimate_contamination.py) | Estimates cross-sample DNA contamination at segregating polymorphic loci (common-SNP VCF, cohort biallelic sites, or single-sample HOM-ALT anchors). |
| [generate_qc_mosdepth_bed.py](generate_qc_mosdepth_bed.py) | Builds an empirical Mosdepth consensus target BED keeping intervals at `>= 20x` depth across `>= 90%` of QC-passed libraries without bridging introns. |
| [infer_sex_and_ploidy.py](infer_sex_and_ploidy.py) | Infers genetic sex and sex-chromosome aneuploidies (`46,XX`, `46,XY`, `45,X`, `47,XXY`, `47,XXX`, `47,XYY`) and writes `clamms_sexinfo.tsv`. |
| [quarantine_outlier_samples.py](quarantine_outlier_samples.py) | Stage 16 opt-in sample quarantine gate removing noisy failed libraries (`POOR_QUALITY_LIBRARY_NOISE`) while protecting suspected aneuploidies (`>= 70%` on one chromosome). |

---

## 3. CNV Calling, Reference Prep, Normalisation & Merging

These scripts run caller helpers, convert raw caller outputs to VCF, normalise quality scores, and merge consensus calls across callers and samples.

| Script | Purpose |
| :--- | :--- |
| [CANOES.R](CANOES.R) & [run_canoes.R](run_canoes.R) | Core Negative Binomial HMM CANOES algorithm and R runner script. |
| [custom_ref_panel.R](custom_ref_panel.R) & [custom_ref_panel.sh](custom_ref_panel.sh) | Builds k-nearest-neighbour reference panels for CLAMMS calling. |
| [clamms_special_regions_liftover.sh](clamms_special_regions_liftover.sh) | Downloads CLAMMS hg19 special regions and lifts coordinates to sorted GRCh38/hg38 BED format. |
| [get_mappability.sh](get_mappability.sh) | Downloads UCSC ENCODE Crg mappability tracks (36–100mer) and converts them into sorted CLAMMS-ready BED files. |
| [canoes_csv_to_vcf.py](canoes_csv_to_vcf.py) | Converts raw CANOES CSV calls to standardised VCF format. |
| [clamms_bed_to_vcf.py](clamms_bed_to_vcf.py) | Converts CLAMMS BED/TSV outputs to standardised VCF format. |
| [vcf_to_bed.py](vcf_to_bed.py) | Extracts genomic intervals from VCF files into BED format. |
| [standardise_vcf_pysam.py](standardise_vcf_pysam.py) | Pure-pysam VCF reheadering, `INFO/TOOL` tagging, coordinate sorting, bgzip compression, and tabix indexing for fused intra-caller tasks. |
| [normalise_cnv_caller_quality_scores.py](normalise_cnv_caller_quality_scores.py) | Scales caller confidence scores onto `[0, 1000]` (`QUAL_norm`) using adjusted Lander–Waterman probe-length harmonisation and optional sample QC penalties. |
| [vcf_filter_merge.py](vcf_filter_merge.py) | Applies quality filters and merges candidate callsets. |
| [merge_sample_vcfs_pysam.py](merge_sample_vcfs_pysam.py) | Pure-pysam multi-caller pre-merge (biallelic splitting, `INFO/TOOL` tagging, sorting, indexing) fused inside Truvari tasks to save SLURM job hops. |
| [annotate_intra_merged_vcf.py](annotate_intra_merged_vcf.py) | Collapses multi-caller columns into one sample column and stamps `TOOLS`, `CONCORDANCE`, `QUAL_NORM`, `QS_<CALLER>`, `OQ_<CALLER>`, and `CN`. |
| [merge_consensus_cohort.py](merge_consensus_cohort.py) | Stage 9 cohort merger using metadata-preserving bilateral reciprocal overlap (`>= 50%`), strict same-SVTYPE matching, and full sample-column preservation. |

---

## 4. Machine Learning, Feature Extraction & Evaluation

These scripts extract analytical features, train and score CatBoost models, run pangenome ablations, and evaluate accuracy on both probe and variant tracks. Offline model-comparison research scripts live in [benchmarks/model_comparisons/](../benchmarks/model_comparisons/).

| Script | Purpose |
| :--- | :--- |
| [feature_extraction.py](feature_extraction.py) | Extracts **46 standard** (or **50 pangenome**) biophysical, depth log2 ratio (L2R), MAPQ, sample QC, and caller-concordance features. |
| [build_cohort_feature_database.py](build_cohort_feature_database.py) | Compiles per-sample feature TSVs into unified DuckDB and SQLite cohort feature databases. |
| [train_predict_catboost.py](train_predict_catboost.py) | Trains chromosome-agnostic CatBoost models (`GroupKFold` CV, Optuna tuning, TreeSHAP selection), scores calls (`P >= 0.50` default), and supports Hybrid Clinical Megabase Rescue (`>= 1 Mb`, `k >= 2`). |
| [run_pangenome_catboost_ablation.py](run_pangenome_catboost_ablation.py) | Runs the native `--workflow ablation` 8-arm `StratifiedGroupKFold` linear vs. pangenome CatBoost evaluation with SHA-256 schema locks and optional zero-shot scoring. |
| [assess_callset_quality_metrics.py](assess_callset_quality_metrics.py) | Computes multi-stage callset quality metrics across Total, DEL, and DUP strata plus sample-burden QC diagnostics. |
| [evaluate_caller_performance.py](evaluate_caller_performance.py) | Benchmarks callsets against a truthset BED (Recall, Precision, F1, F2, MCC, Specificity). |
| [evaluate_separated_helper.py](evaluate_separated_helper.py) | Evaluates probe-level accuracy on AnnotSV ACMG score-separated CSV files restricted to active cohort samples. |
| [evaluate_all_suites_combinations_stratified.py](evaluate_all_suites_combinations_stratified.py) | Dual-track (Probe-Level + Discrete Variant-Level) engine scoring all 194 configurations (192 local subsets + DRAGEN + CatBoost) across 3 CNV types and 4 size strata. |
| [evaluate_analytical_validity_stages_by_combo.py](evaluate_analytical_validity_stages_by_combo.py) | Evaluates all 192 caller combinations at every Analytical Validity stage (`1_raw` to `8_af_filtered`) and checks conservation invariants. |

---

## 5. Clinical Annotation & Frequency-Agnostic Scoring

These scripts join ACMG tiers into cohort tables, split population databases by ancestry, and score rare CNVs using intrinsic biological constraint and patient phenotypes.

| Script | Purpose |
| :--- | :--- |
| [add-acmg-annotations.py](add-acmg-annotations.py) | Joins AnnotSV ACMG classes into rare CNV CSV reports via strict SVTYPE-keyed matching and splits rows by ACMG class (`5`, `4`, `3`, `2`, `1`, `NA`, `4_5`). |
| [stratify-vcf-by-acmg.py](stratify-vcf-by-acmg.py) | Stamps `INFO/ACMG_CLASS` onto cohort VCFs and splits variants into per-tier clinical VCFs. |
| [decompose_population_database.py](decompose_population_database.py) | Splits multi-population reference VCFs (1000 Genomes Phase 3, gnomAD-SV, H3Africa) into fine-scale ancestral subpopulation tracks for `AF_POPMAX` contrast. |
| [annotate_strvctvre.py](annotate_strvctvre.py) | Annotates exonic CNVs with StrVCTVRE v1.10 deleteriousness scores (`0.0–1.0`) using `>= 50%` bilateral reciprocal overlap and strict SVTYPE matching. |
| [score_frequency_agnostic.py](score_frequency_agnostic.py) | Computes a 0–100 frequency-agnostic biological score from pLI/LOEUF, ClinGen HI/TS, Collins pHaplo/pTriplo, EBI DDG2P, OMIM, StrVCTVRE, coding impact, and caller votes. |
| [run_phen2gene_wrapper.py](run_phen2gene_wrapper.py) | Wraps offline Phen2Gene v1.2.3 to convert a patient HPO manifest into per-sample gene priority weights (`0.0–1.0`). |

---

## 6. Production Plotting & Performance Visualisation

These scripts create QC summaries, overlap charts, and accuracy figures. Historical plotting scripts live in [benchmarks/visualization/](../benchmarks/visualization/).

| Script | Purpose |
| :--- | :--- |
| [plot_cnv_qc_metrics.py](plot_cnv_qc_metrics.py) | Plots exome coverage, breadth, and sequencing QC metrics. |
| [plot_combination_performance.py](plot_combination_performance.py) | Plots multi-caller overlap and combination accuracy charts. |
| [plot_evaluation_performance.py](plot_evaluation_performance.py) & [plot_evaluation_performance_dynamic.py](plot_evaluation_performance_dynamic.py) | Generates precision-recall and ROC evaluation curves. |
| [plot_caller_upset.py](plot_caller_upset.py) | Builds UpSet plots showing cross-caller concordance sets. |
| [render_cnv_infographics.py](render_cnv_infographics.py) | Creates high-resolution publication infographics and Pareto frontier charts. |

---

## 7. Telemetry, HPC Operations & User CLI Tools

These tools process `denet` resource traces, manage workflow-scoped Nextflow locks and container caches, and help users set up and monitor runs.

| Script | Purpose |
| :--- | :--- |
| [aggregate_denet_telemetry.py](aggregate_denet_telemetry.py) | Pure-stdlib aggregator turning per-task `denet` JSONL traces into TSV/JSON summaries and per-process rollups. |
| [optimise_resources_from_denet.py](optimise_resources_from_denet.py) | Analyses `denet` and Nextflow traces to flag waste, OOM risk, and CPU oversubscription, writing a drop-in `resources.recommended.config`. |
| [nxf_lock_manager.py](nxf_lock_manager.py) | Strictly workflow-scoped Nextflow lock and Apptainer/Singularity cache manager (never touches foreign runs or non-manifest images). |
| User CLI helpers | `make_samplesheet.py`, `make_sexinfo.py`, `validate_run.py`, `monitor_run.py`, `diagnose_failure.py`, and `summarize_results.py`. |

---

## 8. Manifest & SQLite Benchmarking

These scripts build, populate, audit, query, and export tables from the combinatorial SQLite benchmark databases.

| Script | Purpose |
| :--- | :--- |
| [generate_cnv_benchmark_manifest.py](generate_cnv_benchmark_manifest.py) | Builds the combinatorial manifest and `cnv_benchmark_manifest.sqlite` schema across 3 QC regimes, 12 suites, 194 caller configs, and 12 strata. |
| [ingest_suite_metrics_to_sqlite.py](ingest_suite_metrics_to_sqlite.py) | Ingests dual-track empirical suite metrics into `cnv_benchmark_manifest.sqlite` (live per-suite or bulk TSV sync). |
| [ingest_1kgp_metrics_to_sqlite.py](ingest_1kgp_metrics_to_sqlite.py) | Populates the 1000 Genomes African exome transferability database (`1kgp_benchmark_manifest.sqlite`) across Analytical Validity stages. |
| [add_performance_metrics_to_manifest_db.py](add_performance_metrics_to_manifest_db.py) | Computes vectorised Recall, Precision, F2, MCC, Specificity, FPR, and FNR across long and wide tables in `cnv_benchmark_manifest.sqlite`. |
| [audit_cnv_benchmark_manifest_integrity.py](audit_cnv_benchmark_manifest_integrity.py) | Runs 9 integrity layers (B-Tree, schema parity, foreign keys, probe conservation, rate complementarity, bounds, long-to-wide parity, completeness, mirror hash). |
| [query_manifest.py](query_manifest.py) | CLI and SQL query interface for `manifest` and `evaluation_grid` in `cnv_benchmark_manifest.sqlite`. |
| [generate_thesis_tables_from_benchmarks.py](generate_thesis_tables_from_benchmarks.py) | Generates LaTeX thesis tables directly from verified dual-track SQLite benchmark views. |

---

## 9. Shared Libraries (`bin/lib/`) & Containers

Shared Python, Bash, and R libraries enforce consistent error handling, fast interval search, sample-burden QC rules, and safe SLURM checkpointing. All Dockerfiles, Apptainer `.def` files, and the `28/28` SHA-256 lockfile live in [containers/](../containers/).

| File | Purpose |
| :--- | :--- |
| [lib/__init__.py](lib/__init__.py) | Marks `bin/lib/` as an importable Python package for pipeline worker scripts. |
| [lib/error_handling.py](lib/error_handling.py) | Uniform Python logging, `sysexits` codes (`65`, `66`, `74`, `137`), `CNV_DEBUG=1` tracing, and JSON error sidecars. |
| [lib/interval_utils.py](lib/interval_utils.py) | Exact $O(\log N + k)$ 0-based half-open genomic interval index (`IntervalIndex`) and PanSN-aware chromosome normalisation (`norm_chrom`). |
| [lib/sample_burden_qc.py](lib/sample_burden_qc.py) | Pure-stdlib caller-aware sample-burden QC rules (adaptive Tukey outer fence, homozygous deletion bursts, DEL:DUP collapse, and `>= 70%` aneuploidy protection). |
| [lib/common_debug.sh](lib/common_debug.sh) | Shared Bash strict mode (`set -Eeuo pipefail`), `ERR` stack traps, `CNV_DEBUG=1` tracing, and retry helpers. |
| [lib/slurm_checkpoint.sh](lib/slurm_checkpoint.sh) | Reusable SLURM checkpointing, `flock` locking, stale Nextflow lock auditing, and graceful `SIGTERM` self-requeue helpers. |
| [lib/r_error_handling.R](lib/r_error_handling.R) | Shared R diagnostic traceback, GC summary, and safe file-checking helpers. |
