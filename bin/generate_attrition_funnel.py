#!/usr/bin/env python3
"""
=================================================================================================
MODULE: generate_attrition_funnel.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Empirical 8-Stage Variant Attrition Funnel & Noise Suppression Telemetry
=================================================================================================

EMPIRICAL REPRODUCIBILITY GUARANTEE (AUD-086 / AUD-114):
-------------------------------------------------------------------------------------------------
Calculates exact record counts directly from staged evaluation summaries (--eval-dir) and/or
empirical run outputs (--results-dir) without stale self-output table reuse, UnboundLocalError
bugs, or hardcoded Pathway A/B assumptions. Automatically detects whether Pathway B
(7_insilico_validated -> 8_af_filtered) or Pathway A (7_af_filtered -> 8_insilico_validated)
was executed unless overridden with --pathway.
=================================================================================================
"""

import argparse
import glob
import gzip
import os
import re
import sys
# Use non-interactive Agg backend so PNG generation works cleanly on headless HPC nodes
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def count_vcf_records(filepath):
    """Count non-header variant records in a VCF or VCF.GZ file."""
    # Bail out cleanly with zero when the target path is unset or missing on disk.
    if not filepath or not os.path.exists(filepath):
        return 0
    count = 0
    # Transparently handle both gzipped and uncompressed VCF inputs.
    opener = gzip.open if filepath.endswith(".gz") else open
    try:
        # Count every non-empty data record below the '#' VCF header lines.
        with opener(filepath, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if not line.startswith("#") and line.strip():
                    count += 1
    except Exception as e:
        sys.stderr.write(f"Warning: Failed reading VCF {filepath}: {e}\n")
        return 0
    return count


def count_tsv_records(filepath, header_prefix="#"):
    """Count non-header rows in a TSV/BED/CSV file."""
    # Return zero cleanly when the candidate file is absent.
    if not filepath or not os.path.exists(filepath):
        return 0
    count = 0
    opener = gzip.open if filepath.endswith(".gz") else open
    try:
        # Tally non-blank lines excluding any commented header prefix.
        with opener(filepath, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.strip() and (not header_prefix or not line.startswith(header_prefix)):
                    count += 1
        # Subtract one column header line when the file uses an unprefixed header row.
        if count > 0 and not header_prefix:
            count -= 1
    except Exception as e:
        sys.stderr.write(f"Warning: Failed reading TSV/CSV {filepath}: {e}\n")
        return 0
    return count


def count_csv_data_rows(filepath):
    """Count non-header data rows in a CSV file cleanly closing the handle."""
    # Return zero when no CSV report exists at filepath.
    if not filepath or not os.path.exists(filepath):
        return 0
    opener = gzip.open if filepath.endswith(".gz") else open
    try:
        with opener(filepath, "rt", encoding="utf-8", errors="replace") as fh:
            total = sum(1 for line in fh if line.strip())
        # Exclude the single CSV header row while clamping at zero.
        return max(0, total - 1)
    except Exception as e:
        sys.stderr.write(f"Warning: Failed reading CSV {filepath}: {e}\n")
        return 0


def parse_staged_quality_summaries(eval_dir):
    """
    Parse staged *_quality_summary.txt files (e.g. Nextflow workdir inputs) to obtain
    per-stage variant counts cleanly inside isolated containers without host paths.
    """
    counts = {}
    if not eval_dir or not os.path.isdir(eval_dir):
        return counts
    # Read the canonical "Total CNV Calls:" line from each staged stage-summary report.
    for path in sorted(glob.glob(os.path.join(eval_dir, "*_quality_summary.txt"))):
        stage_name = os.path.basename(path).replace("_quality_summary.txt", "")
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    s = line.strip()
                    # Match either modern 'Total CNV Calls:' or legacy 'Total CNVs:' lines.
                    if s.startswith("Total CNV Calls:") or s.startswith("Total CNVs:"):
                        val_str = s.split(":", 1)[1].replace(",", "").strip()
                        if val_str.isdigit():
                            counts[stage_name] = int(val_str)
                            break
        except Exception as e:
            sys.stderr.write(f"Warning: Failed parsing quality summary {path}: {e}\n")
    return counts


def _sum_prefix(staged_counts, prefix):
    """Sum all staged stage-summary counts matching prefix, or return None if none match."""
    # Distinguish missing prefixes (None) from genuinely empty zero-call stages (0).
    matches = [v for k, v in staged_counts.items() if k.startswith(prefix)]
    return sum(matches) if matches else None


def _detect_pathway(rdir, staged_counts, requested_pathway="auto"):
    """
    Return 'A' (AF filtering -> CatBoost) or 'B' (CatBoost -> AF filtering).
    Defaults to Pathway B (the current Nextflow workflow default) unless Pathway A
    stage labels (7_af_* or 8_insilico_*) are detected.
    """
    # Respect an explicit CLI override before inspecting staged filenames on disk.
    if requested_pathway in ("A", "B"):
        return requested_pathway
    # Gather stage key names from both staged quality summaries and published directories.
    keys = set(staged_counts.keys())
    if rdir and os.path.isdir(rdir):
        for p in sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/*_callset.bed"))):
            keys.add(os.path.basename(p))
        for p in sorted(glob.glob(os.path.join(rdir, "callset_quality_assessments/*"))):
            keys.add(os.path.basename(p))
    # Stage prefixes 7_af_* / 8_insilico_* uniquely identify legacy Pathway A ordering.
    if any(k.startswith("7_af_") or k.startswith("8_insilico_") for k in keys):
        return "A"
    return "B"


def derive_empirical_stage_counts(rdir, args):
    """
    Derives exact empirical counts for all 8 stages directly from staged reports
    (--eval-dir) and/or the results directory (--results-dir).
    Never reuses stale self-output attrition_funnel_table.md files (AUD-086).
    """
    # Load staged quality summaries first so containerised runs need no host filesystem paths
    staged_counts = parse_staged_quality_summaries(args.eval_dir)
    has_rdir = bool(rdir and os.path.isdir(rdir))
    pathway = _detect_pathway(rdir, staged_counts, args.pathway)

    # Stage 1: Raw Multi-Caller Discovery (CLI override -> staged summary -> comparative BED -> raw VCFs)
    if args.raw_count is not None:
        raw_c = args.raw_count
    else:
        raw_staged = _sum_prefix(staged_counts, "1_raw_")
        if raw_staged is not None:
            raw_c = raw_staged
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/1_raw_*_callset.bed")))
            if comp_beds:
                raw_c = sum(count_tsv_records(b, header_prefix="#") for b in comp_beds)
            else:
                # Fall back to scanning raw per-caller VCF outputs when comparative BEDs are absent.
                raw_vcfs = sorted(set(glob.glob(os.path.join(rdir, "out_*/*.vcf*"))))
                raw_c = sum(
                    count_vcf_records(f) for f in raw_vcfs
                    if "filtered" not in f and "merged" not in f and not f.endswith((".tbi", ".csi"))
                )
        else:
            raw_c = 0

    # Stage 2: Quality Score Filtering & Normalisation Gate.
    if args.filtered_count is not None:
        filt_c = args.filtered_count
    else:
        filt_staged = _sum_prefix(staged_counts, "2_quality_filtered_")
        if filt_staged is not None:
            filt_c = filt_staged
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/2_quality_filtered_*_callset.bed")))
            if comp_beds:
                filt_c = sum(count_tsv_records(b, header_prefix="#") for b in comp_beds)
            else:
                # Aggregate filtered per-caller VCFs or BEDs while excluding tabix/text sidecars.
                filt_files = sorted(set(
                    glob.glob(os.path.join(rdir, "*_full/filtered_vcfs/*.vcf*"))
                    + glob.glob(os.path.join(rdir, "callset_quality_assessments/2_quality_filtered_*/*.bed"))
                ))
                filt_files = [f for f in filt_files if not f.endswith((".tbi", ".csi", ".txt"))]
                filt_c = sum(
                    count_vcf_records(f) if f.endswith((".vcf", ".vcf.gz")) else count_tsv_records(f)
                    for f in filt_files
                )
        else:
            filt_c = 0

    # Stage 3: Intra-Sample Multi-Caller Merging (Truvari or SURVIVOR consensus).
    if args.intramerged_count is not None:
        intra_c = args.intramerged_count
    else:
        intra_staged = _sum_prefix(staged_counts, "4_merged_")
        if intra_staged is not None:
            intra_c = intra_staged
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/4_merged_intrasample*_callset.bed")))
            if comp_beds:
                intra_c = sum(count_tsv_records(b, header_prefix="#") for b in comp_beds)
            else:
                # Search both modern and legacy intra-sample merged VCF naming conventions.
                intra_files = (
                    sorted(glob.glob(os.path.join(rdir, "out_TRUVARI/*/*.intra-sample-merged*.vcf.gz")))
                    or sorted(glob.glob(os.path.join(rdir, "out_SURVIVOR/*/*.intra-sample-merged*.vcf.gz")))
                    or sorted(glob.glob(os.path.join(rdir, "out_TRUVARI/*/*.intra-merge.cnv.vcf.gz")))
                    or sorted(glob.glob(os.path.join(rdir, "out_SURVIVOR/*/*.intra-merge.cnv.vcf.gz")))
                    or sorted(glob.glob(os.path.join(rdir, "out_TRUVARI/*/*.vcf*")))
                    or sorted(glob.glob(os.path.join(rdir, "out_SURVIVOR/*/*.vcf*")))
                )
                # Exclude cohort-level VCFs and index sidecars from per-sample counts.
                intra_files = [f for f in sorted(set(intra_files)) if not f.endswith((".tbi", ".csi")) and "cohort" not in f]
                intra_c = sum(count_vcf_records(f) for f in intra_files)
        else:
            intra_c = 0

    # Stage 4: Breakpoint Refinement (invariant count pass-through when refinement is skipped).
    ref_executed = False
    if args.refined_count is not None:
        ref_c = args.refined_count
        ref_executed = True
    else:
        ref_staged = _sum_prefix(staged_counts, "5_refined_")
        if ref_staged is not None:
            ref_c = ref_staged
            ref_executed = True
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/5_refined_intrasample*_callset.bed")))
            if comp_beds:
                ref_c = sum(count_tsv_records(b, header_prefix="#") for b in comp_beds)
                ref_executed = True
            else:
                # Locate breakpoint-refined VCF outputs; otherwise carry intra_c forward cleanly.
                ref_files = (
                    sorted(glob.glob(os.path.join(rdir, "consensus_refined/*.breakpoint-refined*.vcf.gz")))
                    or sorted(glob.glob(os.path.join(rdir, "consensus_refined/*.refined.vcf.gz")))
                    or sorted(glob.glob(os.path.join(rdir, "consensus_refined/*.vcf*")))
                )
                ref_files = [f for f in sorted(set(ref_files)) if not f.endswith((".tbi", ".csi"))]
                if ref_files:
                    ref_c = sum(count_vcf_records(f) for f in ref_files)
                    ref_executed = True
                else:
                    ref_c = intra_c
        else:
            ref_c = intra_c

    # Stage 5: Inter-Sample Cohort Union across all samples in the batch.
    if args.cohort_count is not None:
        coh_c = args.cohort_count
    else:
        coh_staged = _sum_prefix(staged_counts, "6_cohort_")
        if coh_staged is not None:
            coh_c = coh_staged
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/6_cohort_merged*_callset.bed")))
            if comp_beds:
                coh_c = count_tsv_records(comp_beds[0], header_prefix="#")
            else:
                # Check canonical lineage-named cohort VCF before legacy cohort filenames.
                coh_candidates = [
                    os.path.join(rdir, "consensus_cohort", "cohort.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"),
                    os.path.join(rdir, "consensus_cohort", "cohort.cnv.vcf.gz"),
                    os.path.join(rdir, "consensus_cohort", "cohort_merged.vcf"),
                ]
                coh_f = next((f for f in coh_candidates if os.path.exists(f)), None)
                coh_c = count_vcf_records(coh_f) if coh_f else 0
        else:
            coh_c = 0

    # Stage 6/7 (pathway-dependent): Internal Cohort AF Filtering (<1%)
    if args.af_count is not None:
        af_c = args.af_count
    else:
        # Probe the pathway-appropriate stage prefix first, then fall back to the alternate numbering
        af_staged = _sum_prefix(staged_counts, "7_af_") if pathway == "A" else _sum_prefix(staged_counts, "8_af_")
        if af_staged is None:
            af_staged = _sum_prefix(staged_counts, "8_af_") if pathway == "A" else _sum_prefix(staged_counts, "7_af_")
        if af_staged is not None:
            af_c = af_staged
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/*af_filtered*_callset.bed")))
            if comp_beds:
                af_c = count_tsv_records(comp_beds[0], header_prefix="#")
            else:
                # Prefer rare-CNV CSV reports when present; otherwise count records in rare-filtered VCFs
                af_csv_candidates = [
                    os.path.join(rdir, "consensus_cohort", "Cohort_Rare_CNVs.csv"),
                    os.path.join(rdir, "consensus_cohort", "DDD_Cohort_Rare_CNVs.csv"),
                ] + sorted(glob.glob(os.path.join(rdir, "consensus_cohort", "*_Rare_CNVs.csv")))
                af_csv = next((f for f in af_csv_candidates if os.path.exists(f)), None)
                if af_csv:
                    af_c = count_csv_data_rows(af_csv)
                else:
                    af_candidates = [
                        os.path.join(rdir, "consensus_cohort", "cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"),
                        os.path.join(rdir, "consensus_cohort", "frequency-filtered.cohort.cnv.vcf.gz"),
                        os.path.join(rdir, "consensus_cohort", "cohort_rare.vcf"),
                    ]
                    af_f = next((f for f in af_candidates if os.path.exists(f)), None)
                    af_c = count_vcf_records(af_f) if af_f else 0
        else:
            af_c = 0

    # CatBoost Machine Learning In Silico Validation (always initialized before branching — AUD-086)
    ml_c = 0
    ml_executed = False
    if args.ml_count is not None:
        ml_c = args.ml_count
        ml_executed = True
    else:
        ml_staged = _sum_prefix(staged_counts, "8_insilico_") if pathway == "A" else _sum_prefix(staged_counts, "7_insilico_")
        if ml_staged is None:
            ml_staged = _sum_prefix(staged_counts, "7_insilico_") if pathway == "A" else _sum_prefix(staged_counts, "8_insilico_")
        if ml_staged is not None:
            ml_c = ml_staged
            ml_executed = True
        elif has_rdir:
            comp_beds = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/*insilico_validated*_callset.bed")))
            if comp_beds:
                ml_c = count_tsv_records(comp_beds[0], header_prefix="#")
                ml_executed = True
            else:
                # Try parsing CatBoost prediction summary text before scanning predicted VCF files
                pred_summary_candidates = [
                    os.path.join(rdir, "catboost_prediction", "predicted_vcfs", "catboost_prediction_summary.txt"),
                    os.path.join(rdir, "catboost_prediction", "catboost_prediction_summary.txt"),
                ]
                pred_summary = next((p for p in pred_summary_candidates if os.path.exists(p)), None)
                matched_summary = False
                if pred_summary:
                    with open(pred_summary, "r", encoding="utf-8", errors="ignore") as psf:
                        for line in psf:
                            if "Analytically Validated" in line or "Predicted Positive Calls" in line:
                                digits = re.sub(r"[^\d]", "", line.split(":", 1)[-1].split("(")[0])
                                if digits:
                                    ml_c = int(digits)
                                    matched_summary = True
                                    ml_executed = True
                                    break
                if not matched_summary:
                    ml_files = sorted(set(
                        glob.glob(os.path.join(rdir, "catboost_prediction/predicted_vcfs/*.vcf*"))
                        + glob.glob(os.path.join(rdir, "catboost_prediction/*predicted*.vcf*"))
                        + glob.glob(os.path.join(rdir, "catboost_prediction/*validated*.vcf*"))
                    ))
                    ml_files = [f for f in ml_files if not f.endswith((".tbi", ".csi"))]
                    if ml_files:
                        ml_c = sum(count_vcf_records(f) for f in ml_files)
                        ml_executed = True

    # When CatBoost is bypassed (--skip_ml_training true), carry forward the upstream count rather than printing 0 (-100%)
    if not ml_executed:
        ml_c = af_c if pathway == "A" else coh_c

    # Stage 8: ACMG Class 4/5 Stratification (check staged 10_ACMG_4_5, ACMG_4_5, ACMG_4+ACMG_5, and CSV/VCF reports before fallback; D4-05)
    is_acmg_4_5_stratified = True
    acmg45_csv_disk = None
    acmg45_vcfs_disk = []
    if has_rdir:
        acmg45_csv_candidates = [
            os.path.join(rdir, "consensus_acmg_reports", "Cohort_Rare_CNVs_ACMG4_5.csv"),
            os.path.join(rdir, "consensus_acmg_reports", "DDD_Cohort_Rare_CNVs_ACMG4_5.csv"),
        ] + sorted(glob.glob(os.path.join(rdir, "consensus_acmg_reports", "*_Rare_CNVs_ACMG4_5.csv")))
        acmg45_csv_disk = next((f for f in acmg45_csv_candidates if os.path.exists(f)), None)
        acmg45_vcfs_disk = [
            f for f in sorted(set(glob.glob(os.path.join(rdir, "consensus_acmg_vcfs/*ACMG4_5*.vcf*"))))
            if not f.endswith((".tbi", ".csi"))
        ]

    # Resolve ACMG 4/5 count in strict priority order, falling back to full annotated count if unstratified
    if args.acmg_count is not None:
        acmg_c = args.acmg_count
    else:
        acmg_4_5_staged = _sum_prefix(staged_counts, "10_ACMG_4_5")
        if acmg_4_5_staged is None:
            acmg_4_5_staged = _sum_prefix(staged_counts, "ACMG_4_5")
        if acmg_4_5_staged is None and ("ACMG_4" in staged_counts or "ACMG_5" in staged_counts):
            acmg_4_5_staged = staged_counts.get("ACMG_4", 0) + staged_counts.get("ACMG_5", 0)

        if acmg_4_5_staged is not None:
            acmg_c = acmg_4_5_staged
        elif acmg45_csv_disk is not None:
            acmg_c = count_csv_data_rows(acmg45_csv_disk)
        elif acmg45_vcfs_disk:
            acmg_c = sum(count_vcf_records(f) for f in acmg45_vcfs_disk)
        elif has_rdir and glob.glob(os.path.join(rdir, "evaluate-results/comparative/10_ACMG_4_5*_callset.bed")):
            comp_acmg45 = sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/10_ACMG_4_5*_callset.bed")))
            acmg_c = count_tsv_records(comp_acmg45[0], header_prefix="#")
        elif _sum_prefix(staged_counts, "10_classifycnv_") is not None:
            acmg_c = _sum_prefix(staged_counts, "10_classifycnv_")
            is_acmg_4_5_stratified = False
        elif _sum_prefix(staged_counts, "9_") is not None:
            acmg_c = _sum_prefix(staged_counts, "9_")
            is_acmg_4_5_stratified = False
        elif has_rdir:
            comp_annot = (
                sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/*classifycnv_scored*_callset.bed")))
                or sorted(glob.glob(os.path.join(rdir, "evaluate-results/comparative/*annotsv_annotated*_callset.bed")))
            )
            if comp_annot:
                acmg_c = count_tsv_records(comp_annot[0], header_prefix="#")
                is_acmg_4_5_stratified = False
            else:
                annot_vcfs = [
                    os.path.join(rdir, "consensus_classifycnv", "cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"),
                    os.path.join(rdir, "consensus_acmg_vcfs", "cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"),
                ]
                annot_f = next((f for f in annot_vcfs if os.path.exists(f)), None)
                if annot_f:
                    acmg_c = count_vcf_records(annot_f)
                    is_acmg_4_5_stratified = False
                else:
                    acmg_c = 0
        else:
            acmg_c = 0

    # Prepare honest labels distinguishing executed stages from skipped pass-through stages
    ref_desc = (
        "Base-pair junctions via SvABA (100% calls retained)"
        if ref_executed
        else "Skipped (pass-through; run_svaba/run_refinement=false, 100% retained)"
    )
    ml_label_a = (
        "7. CatBoost Machine Learning Validation"
        if ml_executed
        else "7. CatBoost Machine Learning Validation (Skipped)"
    )
    ml_label_b = (
        "6. CatBoost Machine Learning Validation"
        if ml_executed
        else "6. CatBoost Machine Learning Validation (Skipped)"
    )
    ml_desc = (
        "In silico gradient boosted probability triage"
        if ml_executed
        else "Skipped (pass-through; skip_ml_training=true, 100% retained)"
    )

    # Assemble ordered 8-stage funnel descriptors matching the detected Pathway A or B order
    stage_counts = [
        ("1. Raw Multi-Caller Discovery", int(raw_c), "Multi-caller parallel baseline", "#64748b"),
        ("2. Quality Score Normalization Gate", int(filt_c), "Universal scale [0–1000] & quality filters", "#3b82f6"),
        ("3. Intra-Sample Multi-Caller Union", int(intra_c), "Intra-sample consensus merge across callers", "#0f766e"),
        ("4. Breakpoint Refinement (Precise & Imprecise)", int(ref_c), ref_desc, "#0284c7"),
        ("5. Inter-Sample Cohort Union", int(coh_c), "Inter-sample bilateral overlap consolidation", "#6366f1"),
    ]
    if pathway == "A":
        stage_counts.append(("6. Internal Cohort AF Filtering (<1%)", int(af_c), "Purges benign common cohort polymorphisms", "#8b5cf6"))
        stage_counts.append((ml_label_a, int(ml_c), ml_desc, "#f59e0b"))
    else:
        stage_counts.append((ml_label_b, int(ml_c), ml_desc, "#f59e0b"))
        stage_counts.append(("7. Internal Cohort AF Filtering (<1%)", int(af_c), "Purges benign common cohort polymorphisms", "#8b5cf6"))
    if is_acmg_4_5_stratified:
        stage_counts.append(("8. ACMG Class 4/5 Prioritisation", int(acmg_c), "High-confidence clinical pathogenic candidates (ACMG 4/5)", "#10b981"))
    else:
        stage_counts.append(("8. Clinical Annotation (All Classes)", int(acmg_c), "AnnotSV / ClassifyCNV annotated rare CNVs (ACMG VCF stratification skipped)", "#10b981"))

    # Sanity-check every derived stage count is non-negative
    for name, cnt, _, _ in stage_counts:
        assert cnt >= 0, f"QA Validation Error: Count for stage {name} must be >= 0, got {cnt}"

    return stage_counts


def main():
    """CLI entrypoint that computes 8-stage attrition counts and renders Markdown + PNG outputs."""
    # Parse CLI arguments including optional manual stage-count overrides for testing
    parser = argparse.ArgumentParser(description="Generate Variant Attrition Funnel across CNV-Caller-Combiner stages.")
    parser.add_argument("--results-dir", default=".", help="Nextflow pipeline output directory.")
    parser.add_argument("--eval-dir", default=None, help="Optional directory containing staged *_quality_summary.txt reports.")
    parser.add_argument("--pathway", choices=["auto", "A", "B"], default="auto", help="Execution ordering: A (AF->ML), B (ML->AF), or auto-detect.")
    parser.add_argument("--output-prefix", default="attrition_funnel", help="Prefix for generated funnel assets.")
    parser.add_argument("--raw-count", type=int, default=None, help="Explicit raw count override.")
    parser.add_argument("--filtered-count", type=int, default=None, help="Explicit filtered count override.")
    parser.add_argument("--intramerged-count", type=int, default=None, help="Explicit intra-sample consensus count override.")
    parser.add_argument("--refined-count", type=int, default=None, help="Explicit refined count override.")
    parser.add_argument("--cohort-count", type=int, default=None, help="Explicit cohort merged count override.")
    parser.add_argument("--af-count", type=int, default=None, help="Explicit AF filtered count override.")
    parser.add_argument("--ml-count", type=int, default=None, help="Explicit CatBoost predicted count override.")
    parser.add_argument("--acmg-count", type=int, default=None, help="Explicit ACMG Class 4/5 count override.")
    args = parser.parse_args()

    # Ensure at least one valid empirical input directory exists before querying counts
    rdir = os.path.abspath(args.results_dir) if args.results_dir else None
    has_rdir = bool(rdir and os.path.exists(rdir))
    has_eval = bool(args.eval_dir and os.path.exists(args.eval_dir))
    if not has_rdir and not has_eval:
        sys.stderr.write(f"Error: Neither results directory ({rdir}) nor eval directory ({args.eval_dir}) exists.\n")
        sys.exit(1)

    # Compute empirical counts across all 8 stages and anchor cumulative retention to Stage 1.
    stages = derive_empirical_stage_counts(rdir, args)
    raw_c = stages[0][1]

    # Build Markdown attrition summary table with step-wise attrition and cumulative retention.
    md_lines = [
        "# Variant Attrition Funnel: Discovery to Clinical Diagnostic Yield",
        "",
        "| Pipeline Stage | Candidate Variants | Step Attrition (%) | Retention vs. Raw (%) | Biological Purpose |",
        "| :--- | :---: | :---: | :---: | :--- |",
    ]

    # Walk each stage sequentially to compute step reduction and cumulative percentage vs raw.
    prev_c = raw_c
    for name, cnt, desc, _ in stages:
        step_attr = ((prev_c - cnt) / float(prev_c) * 100.0) if prev_c > 0 and cnt < prev_c else 0.0
        ret_raw = (cnt / float(raw_c) * 100.0) if raw_c > 0 else (100.0 if cnt > 0 else 0.0)
        attr_str = f"−{step_attr:.1f}%" if step_attr > 0 else "0.0%"
        md_lines.append(f"| **{name}** | **{cnt:,}** | `{attr_str}` | `{ret_raw:.2f}%` | {desc} |")
        prev_c = cnt

    # Persist Markdown table to disk and print to stdout for process log visibility.
    md_text = "\n".join(md_lines)
    out_table_path = f"{args.output_prefix}_table.md"
    os.makedirs(os.path.dirname(os.path.abspath(out_table_path)), exist_ok=True)
    with open(out_table_path, "w", encoding="utf-8") as f:
        f.write(md_text + "\n")

    print(md_text)

    # Render log-scaled horizontal bar funnel figure at 300 DPI (reversed so Stage 1 sits at top).
    fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
    names = [s[0] for s in stages][::-1]
    counts = [s[1] for s in stages][::-1]
    colors = [s[3] for s in stages][::-1]
    y_pos = np.arange(len(names))

    # Clamp zero counts to 0.5 for log-axis plotting while preserving exact 0 text labels.
    plot_counts = [max(0.5, c) for c in counts]
    bars = ax.barh(y_pos, plot_counts, color=colors, height=0.62, edgecolor='#1e293b', linewidth=0.8, log=True)
    # Apply readable axis labels and publication title typography.
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names, fontsize=8.8, fontweight='bold', color='#1e293b')
    ax.set_xlabel("Variant Candidate Count (Log Scale)", fontsize=9.5, fontweight='bold', color='#1e293b', labelpad=8)
    ax.set_title("Variant Attrition Funnel: From Discovery to Clinical Translation", fontsize=11.5, fontweight='bold', color='#0f766e', pad=12)

    # Annotate each horizontal bar with its exact variant count and retention percentage vs raw.
    for idx, bar in enumerate(bars):
        w = bar.get_width()
        cnt = counts[idx]
        ret = (cnt / float(raw_c) * 100.0) if raw_c > 0 else 0.0
        lbl = f" {cnt:,}  ({ret:.2f}%)" if cnt > 0 else " 0 (0.00%)"
        ax.text(
            max(w * 1.08, 0.6),
            bar.get_y() + bar.get_height() / 2,
            lbl,
            va='center',
            ha='left',
            fontsize=8.0,
            fontweight='bold',
            color='#334155',
        )

    # Style axes cleanly and save the finished PNG figure, releasing Matplotlib memory afterwards.
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='x', linestyle=':', alpha=0.5)
    plt.tight_layout()
    out_img_path = f"{args.output_prefix}.png"
    plt.savefig(out_img_path)
    plt.close(fig)
    print(f"\nSaved Attrition Funnel plot at: {out_img_path}")
    print(f"Saved Attrition Funnel Markdown at: {out_table_path}")


# Execute CLI entrypoint when run directly.
if __name__ == "__main__":
    main()
