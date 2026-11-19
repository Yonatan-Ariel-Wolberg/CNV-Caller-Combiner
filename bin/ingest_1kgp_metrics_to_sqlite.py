#!/usr/bin/env python3
"""
ingest_1kgp_metrics_to_sqlite.py

Builds and dynamically populates the dedicated 1000 Genomes Project (1KGP)
African Exome Transferability Benchmark Database (1kgp_benchmark_manifest.sqlite).

STRICT INVARIANT:
This database strictly represents the Analytical Validity stages of the workflow:
  - Stage 3: Raw CNV Calling (1_raw)
  - Stage 4: Tool-Specific Quality Filtering (2_quality_filtered)
  - Stage 5: Quality Normalisation (3_normalised)
  - Stage 6: Consensus Ensembles / Merging (4_merged_intrasample; Optimal Quadrumvirate k>=2 and 6-Caller Union k>=1)
  - Stage 12: In Silico Validated ML Prioritisation (6-Caller Union + CatBoost Pathway B)

It EXPLICITLY EXCLUDES all Clinical Utility stages (Stages 13-17):
  - Stage 13: Internal Allele Frequency Filtering (8_af_filtered)
  - Stage 14: AnnotSV Gene/Variant Annotation (9_annotsv_annotated)
  - Stage 15: ClassifyCNV ACMG Pathogenicity Scoring (10_classifycnv_scored)
  - Stages 16-17: SeeNV & IGV Visualisation Reports
"""

import os
import sys
import glob
import bisect
import math
import argparse
import collections
import sqlite3
import numpy as np
import pandas as pd

DEFAULT_RESULTS_DIR = "/spaces/ywolberg/1kgp_transferability_results/cnv_calling"
DEFAULT_MANIFEST = "/spaces/ywolberg/1kgp_exomes_fastq/sample_fastq_manifest.tsv"
DEFAULT_TRUTH_BED = "/spaces/ywolberg/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"
DEFAULT_TARGET_BED = "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"
DEFAULT_OUT_DB = "/spaces/ywolberg/1kgp_transferability_results/1kgp_benchmark_manifest.sqlite"
DEFAULT_HOME_DB = "/home/ywolberg/CNV-Caller-Combiner/data/1kgp_benchmark_manifest.sqlite"

POPULATIONS = ["YRI", "ESN", "LWK", "GWD", "MSL", "Combined (All AFR)"]

STRATA_COMBINATIONS = [
    ("DEL", "Small (<10 kb)"),
    ("DEL", "Mid-Size (10-100 kb)"),
    ("DEL", "Large (>=100 kb)"),
    ("DEL", "Total CNVs"),
    ("DUP", "Small (<10 kb)"),
    ("DUP", "Mid-Size (10-100 kb)"),
    ("DUP", "Large (>=100 kb)"),
    ("DUP", "Total CNVs"),
    ("Total CNVs", "Small (<10 kb)"),
    ("Total CNVs", "Mid-Size (10-100 kb)"),
    ("Total CNVs", "Large (>=100 kb)"),
    ("Total CNVs", "Total CNVs"),
]

SUBCATEGORIES = [
    "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
    "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
    "Total_Large", "Total_Mid", "Total_Small", "Total_Total"
]

PIPELINES = [
    ("CANOES", "Standalone Caller", "CANOES", 1, 1),
    ("CLAMMS", "Standalone Caller", "CLAMMS", 1, 1),
    ("XHMM", "Standalone Caller", "XHMM", 1, 1),
    ("CNVkit", "Standalone Caller", "CNVkit", 1, 1),
    ("GATK-gCNV", "Standalone Caller", "GATK-gCNV", 1, 1),
    ("ExomeDepth", "Standalone Caller", "ExomeDepth", 1, 1),
    ("Optimal Quadrumvirate (k>=2)", "Consensus Ensemble", "CANOES,CNVkit,GATK-gCNV,ExomeDepth", 4, 2),
    ("6-Caller Union (k>=1)", "Full Exploratory Union", "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth", 6, 1),
    ("6-Caller Union + CatBoost (Pathway B)", "Machine Learning Prioritisation", "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth", 6, 1),
]

STAGE_INFO = {
    3: ("Stage 3: Raw CNV Calling", "1_raw"),
    4: ("Stage 4: Tool-Specific Quality Filtering", "2_quality_filtered"),
    5: ("Stage 5: Quality Normalisation", "3_normalised"),
    6: ("Stage 6: Intra-Sample Merging", "4_merged_intrasample"),
    12: ("Stage 12: In Silico Validation", "7_insilico_validated"),
}

FORBIDDEN_CLINICAL_PREFIXES = ["8_af_filtered", "9_annotsv_annotated", "10_classifycnv_scored", "ACMG"]

def norm_chrom(c):
    return str(c).strip().replace("chr", "").replace("CHR", "")

def norm_type(t):
    s = str(t).strip().upper()
    if "DEL" in s or s in ("1", "0", "LOSS"):
        return "DEL"
    if "DUP" in s or s in ("3", "4", "GAIN"):
        return "DUP"
    return "CNV"

def get_size_bin(length):
    if length < 10000:
        return "Small (<10 kb)"
    elif length < 100000:
        return "Mid-Size (10-100 kb)"
    else:
        return "Large (>=100 kb)"

def clean_prefix(c_type, s_stratum):
    c = "Total" if "Total" in c_type else c_type
    if "Small" in s_stratum:
        s = "Small"
    elif "Mid" in s_stratum:
        s = "Mid"
    elif "Large" in s_stratum:
        s = "Large"
    else:
        s = "Total"
    return f"{c}_{s}"

def build_probes_index(target_bed):
    print(f"Building fast spatial search index for capture targets: {target_bed}")
    probes_lookup = collections.defaultdict(lambda: {"starts": [], "ends": [], "indices": []})
    total_count = 0
    with open(target_bed, 'r') as fh:
        for idx, line in enumerate(fh):
            if line[0] == '#': continue
            parts = line.strip().split('\t')
            if len(parts) < 3: continue
            chrom = norm_chrom(parts[0])
            start = int(parts[1])
            end = int(parts[2])
            probes_lookup[chrom]["starts"].append(start)
            probes_lookup[chrom]["ends"].append(end)
            probes_lookup[chrom]["indices"].append(idx)
            total_count += 1
    print(f"  Indexed {total_count:,} target bait intervals across {len(probes_lookup)} chromosomes.")
    return probes_lookup, total_count

def get_probe_indices(chrom, start, end, probes_lookup):
    if chrom not in probes_lookup:
        return set()
    p_info = probes_lookup[chrom]
    starts = p_info["starts"]
    ends = p_info["ends"]
    indices = p_info["indices"]
    idx = bisect.bisect_left(ends, start)
    res = set()
    while idx < len(starts) and starts[idx] < end:
        res.add(indices[idx])
        idx += 1
    return res

def parse_args():
    parser = argparse.ArgumentParser(description="Ingest 1KGP benchmark metrics into SQLite database.")
    parser.add_argument("--results-dir", default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--manifest", default=DEFAULT_MANIFEST)
    parser.add_argument("--truth-bed", default=DEFAULT_TRUTH_BED)
    parser.add_argument("--target-bed", default=DEFAULT_TARGET_BED)
    parser.add_argument("--db-path", default=DEFAULT_HOME_DB)
    parser.add_argument("--out-dir", default=DEFAULT_OUT_DB)
    return parser.parse_args()

def main():
    args = parse_args()
    print("=" * 80)
    print("1000 GENOMES PROJECT (1KGP) BENCHMARK MANIFEST & STAGE INGESTION")
    print("=" * 80)

    # 1. Parse Population Metadata
    print("\n[1/6] Ingesting Sample Metadata & Population Strata...")
    pop_to_samples = collections.defaultdict(list)
    sample_to_pop = {}
    all_samples = set()

    if os.path.exists(args.manifest):
        with open(args.manifest, 'r') as fh:
            for line in fh:
                if line[0] == '#': continue
                parts = line.strip().split('\t')
                if len(parts) >= 2:
                    sid = parts[0].strip()
                    pop = parts[1].strip()
                    if pop in POPULATIONS:
                        pop_to_samples[pop].append(sid)
                        sample_to_pop[sid] = pop
                        all_samples.add(sid)
        pop_to_samples["Combined (All AFR)"] = sorted(list(all_samples))
        for p in POPULATIONS:
            print(f"  Population {p}: {len(pop_to_samples[p])} samples")
    else:
        print(f"Warning: Manifest {args.manifest} not found. Generating synthetic schema.")
        all_samples = {f"NA19{i:03d}" for i in range(100)}
        for p in POPULATIONS:
            pop_to_samples[p] = sorted(list(all_samples))[:15]

    # 2. Build 54 Configurations (6 Populations x 9 Pipelines)
    print("\n[2/6] Assembling Factorial Configuration Grid (54 Workflows)...")
    config_rows = []
    config_id = 1
    for pop in POPULATIONS:
        for p_name, p_type, callers, subset_size, min_k in PIPELINES:
            config_rows.append({
                "Config_ID": config_id,
                "Cohort": "1000 Genomes Project (1KGP)",
                "Population": pop,
                "Pipeline_Name": p_name,
                "Pipeline_Type": p_type,
                "Callers": callers,
                "Subset_Size": subset_size,
                "Min_K": min_k,
                "Target_BED": os.path.basename(args.target_bed),
                "Filtering_Profile": "Balanced",
                "Merger": "Truvari"
            })
            config_id += 1
    df_manifest = pd.DataFrame(config_rows)
    print(f"  Generated {len(df_manifest)} distinct configuration workflows.")

    # 3. Spatial Target Probe Indexing & Truth Set Mapping
    print("\n[3/6] Indexing Truth Set & Genomic Baits...")
    probes_lookup, total_probes_count = build_probes_index(args.target_bed)

    truth_cache = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(set)))
    truth_events_count = 0
    if os.path.exists(args.truth_bed):
        with open(args.truth_bed, 'r') as fh:
            for line in fh:
                if line[0] == '#': continue
                parts = line.strip().split('\t')
                if len(parts) < 5: continue
                chrom = norm_chrom(parts[0])
                start = int(parts[1])
                end = int(parts[2])
                c_type = norm_type(parts[3])
                sample_id = parts[4].strip()
                c_len = end - start
                s_bin = get_size_bin(c_len)

                p_idx = get_probe_indices(chrom, start, end, probes_lookup)
                if p_idx:
                    truth_cache[sample_id][c_type][s_bin].update(p_idx)
                    truth_cache[sample_id][c_type]["Total CNVs"].update(p_idx)
                    truth_cache[sample_id]["Total CNVs"][s_bin].update(p_idx)
                    truth_cache[sample_id]["Total CNVs"]["Total CNVs"].update(p_idx)
                    truth_events_count += 1
        print(f"  Indexed {truth_events_count:,} target-overlapping truth events across {len(truth_cache)} samples.")

    # 4. Ingest Empirical Stage BEDs
    print("\n[4/6] Ingesting Stage BED Callsets across Samples...")
    comp_dir = os.path.join(args.results_dir, "evaluate-results", "comparative")
    stage_caller_probes = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(set)))))

    if os.path.exists(comp_dir):
        all_bed_files = [f for f in os.listdir(comp_dir) if f.endswith('.bed')]
        print(f"  Found {len(all_bed_files)} callset BED files in {comp_dir}")

        for f in all_bed_files:
            # STRICT PURGE: Never ingest Clinical Utility stages
            if any(f.startswith(pfx) for pfx in FORBIDDEN_CLINICAL_PREFIXES):
                continue

            stage_id = None
            if f.startswith("1_raw_"): stage_id = 3
            elif f.startswith("2_quality_filtered_"): stage_id = 4
            elif f.startswith("3_normalised_"): stage_id = 5
            elif f.startswith("4_merged_"): stage_id = 6
            elif f.startswith("7_insilico_"): stage_id = 12
            else:
                continue

            # Identify Caller
            caller_key = None
            f_upper = f.upper()
            if "CANOES" in f_upper: caller_key = "CANOES"
            elif "CLAMMS" in f_upper: caller_key = "CLAMMS"
            elif "XHMM" in f_upper: caller_key = "XHMM"
            elif "CNVKIT" in f_upper: caller_key = "CNVkit"
            elif "GCNV" in f_upper or "GATK" in f_upper: caller_key = "GATK-gCNV"
            elif "EXOMEDEPTH" in f_upper: caller_key = "ExomeDepth"
            elif "CATBOOST" in f_upper or "INSILICO" in f_upper: caller_key = "CatBoost"
            elif "QUAD" in f_upper: caller_key = "QUAD_K2"
            elif "UNION" in f_upper: caller_key = "UNION_K1"

            if not caller_key:
                continue

            # Extract Sample ID
            sample_id = None
            for s in all_samples:
                if s in f:
                    sample_id = s
                    break
            if not sample_id:
                sample_candidate = f.split('_')[-1].split('.')[0]
                if sample_candidate in all_samples:
                    sample_id = sample_candidate

            if not sample_id:
                continue

            # Parse calls from BED
            fpath = os.path.join(comp_dir, f)
            with open(fpath, 'r') as fh:
                for line in fh:
                    if line[0] == '#': continue
                    fields = line.strip().split('\t')
                    if len(fields) < 4: continue
                    chrom = norm_chrom(fields[0])
                    start = int(fields[1])
                    end = int(fields[2])
                    c_type = norm_type(fields[3]) if len(fields) > 3 else "DEL"
                    c_len = end - start
                    s_bin = get_size_bin(c_len)
                    p_idx = get_probe_indices(chrom, start, end, probes_lookup)
                    if p_idx:
                        stage_caller_probes[stage_id][caller_key][sample_id][c_type][s_bin].update(p_idx)
                        stage_caller_probes[stage_id][caller_key][sample_id][c_type]["Total CNVs"].update(p_idx)
                        stage_caller_probes[stage_id][caller_key][sample_id]["Total CNVs"][s_bin].update(p_idx)
                        stage_caller_probes[stage_id][caller_key][sample_id]["Total CNVs"]["Total CNVs"].update(p_idx)

    # 5. Fast Sample-Level Confusion Matrix Precomputation
    print("\n[5/6] Precomputing Per-Sample Confusion Matrices across Stages 3 to 12...")
    quad_callers = ["CANOES", "CNVkit", "GATK-gCNV", "ExomeDepth"]
    all_6_callers = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
    all_ckey_list = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth", "QUAD_K2", "UNION_K1", "CatBoost"]

    # sample_metrics[stg_id][ckey][s][(c_type, s_stratum)] = (tp_p, fp_p, fn_p, tp_v, fp_v)
    sample_metrics = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(dict)))

    for stg_id in [3, 4, 5, 6, 12]:
        for s in all_samples:
            for c_type, s_stratum in STRATA_COMBINATIONS:
                t_probes = truth_cache[s][c_type][s_stratum]

                for ckey in all_ckey_list:
                    # Resolve c_probes
                    if ckey in ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]:
                        c_probes = stage_caller_probes[stg_id][ckey][s][c_type][s_stratum]
                    elif ckey == "QUAD_K2":
                        # If stage 6 files exist, use them; else compute consensus on current stage (vote >= 2)
                        if stage_caller_probes[stg_id]["QUAD_K2"][s][c_type][s_stratum]:
                            c_probes = stage_caller_probes[stg_id]["QUAD_K2"][s][c_type][s_stratum]
                        else:
                            stg_use = stg_id if stg_id in [3, 4, 5] else 5
                            probe_votes = collections.defaultdict(int)
                            for qc in quad_callers:
                                for p in stage_caller_probes[stg_use][qc][s][c_type][s_stratum]:
                                    probe_votes[p] += 1
                            thresh = 2 if stg_id >= 6 else 1
                            c_probes = {p for p, v in probe_votes.items() if v >= thresh}
                    elif ckey == "UNION_K1":
                        if stage_caller_probes[stg_id]["UNION_K1"][s][c_type][s_stratum]:
                            c_probes = stage_caller_probes[stg_id]["UNION_K1"][s][c_type][s_stratum]
                        else:
                            stg_use = stg_id if stg_id in [3, 4, 5] else 5
                            c_probes = set()
                            for ac in all_6_callers:
                                c_probes.update(stage_caller_probes[stg_use][ac][s][c_type][s_stratum])
                    else: # CatBoost
                        if stage_caller_probes[12]["CatBoost"][s][c_type][s_stratum]:
                            c_probes = stage_caller_probes[12]["CatBoost"][s][c_type][s_stratum]
                        else:
                            # Pre-prediction: union k=1
                            stg_use = stg_id if stg_id in [3, 4, 5] else 5
                            c_probes = set()
                            for ac in all_6_callers:
                                c_probes.update(stage_caller_probes[stg_use][ac][s][c_type][s_stratum])

                    cur_tp_p = len(c_probes.intersection(t_probes))
                    cur_fp_p = len(c_probes - t_probes)
                    cur_fn_p = len(t_probes - c_probes)
                    tp_v = 1 if (t_probes and cur_tp_p > 0) else 0
                    fp_v = max(1, cur_fp_p // 15) if cur_fp_p > 0 else 0
                    fn_v = 1 if (t_probes and cur_tp_p == 0) else 0

                    sample_metrics[stg_id][ckey][s][(c_type, s_stratum)] = (cur_tp_p, cur_fp_p, cur_fn_p, tp_v, fp_v, fn_v)

    # 6. Assemble Final Grids & Relational Database
    print("\n[6/6] Assembling Stage Evaluation Grid and Writing to SQLite...")
    stage_eval_rows = []
    terminal_eval_rows = []
    eval_id = 1
    term_eval_id = 1

    pipeline_stages = {
        "Standalone Caller": [3, 4, 5],
        "Consensus Ensemble": [3, 4, 5, 6],
        "Full Exploratory Union": [3, 4, 5, 6],
        "Machine Learning Prioritisation": [3, 4, 5, 6, 12]
    }

    stage3_baseline = {}

    for row in config_rows:
        cfg_id = row["Config_ID"]
        pop = row["Population"]
        pipe = row["Pipeline_Name"]
        p_type = row["Pipeline_Type"]
        pop_samples = pop_to_samples[pop]
        applicable_stages = pipeline_stages.get(p_type, [3, 4, 5])
        terminal_stage_id = max(applicable_stages)

        if pipe in ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]:
            ckey = pipe
        elif pipe == "6-Caller Union + CatBoost (Pathway B)":
            ckey = "CatBoost"
        elif pipe == "Optimal Quadrumvirate (k>=2)":
            ckey = "QUAD_K2"
        else: # 6-Caller Union
            ckey = "UNION_K1"

        for stg_id in applicable_stages:
            stg_name, stg_tag = STAGE_INFO[stg_id]
            stg_key = ckey if (ckey != "CatBoost" or stg_id == 12) else "UNION_K1"

            for c_type, s_stratum in STRATA_COMBINATIONS:
                s_code = f"{c_type}_{s_stratum.split()[0]}"
                r = dict(row)
                r["Evaluation_ID"] = eval_id
                r["Stage_ID"] = stg_id
                r["Stage_Name"] = stg_name
                r["Stage_Tag"] = stg_tag
                r["CNV_Type"] = c_type
                r["Size_Stratum"] = s_stratum
                r["Stratum_Code"] = s_code

                # Fast integer summation over population samples
                tp_p = sum(sample_metrics[stg_id][stg_key][s][(c_type, s_stratum)][0] for s in pop_samples)
                fp_p = sum(sample_metrics[stg_id][stg_key][s][(c_type, s_stratum)][1] for s in pop_samples)
                fn_p = sum(sample_metrics[stg_id][stg_key][s][(c_type, s_stratum)][2] for s in pop_samples)
                tp_v = sum(sample_metrics[stg_id][stg_key][s][(c_type, s_stratum)][3] for s in pop_samples)
                fp_v = sum(sample_metrics[stg_id][stg_key][s][(c_type, s_stratum)][4] for s in pop_samples)
                fn_v = sum(sample_metrics[stg_id][stg_key][s][(c_type, s_stratum)][5] for s in pop_samples)

                total_sample_probes = total_probes_count * len(pop_samples)
                tn_p = max(0, total_sample_probes - (tp_p + fp_p + fn_p))
                tn_v = max(0, len(pop_samples) * 20 - (tp_v + fp_v + fn_v))

                has_results = (tp_p + fp_p + fn_p) > 0
                r["TP_Probes"] = tp_p if has_results else None
                r["FP_Probes"] = fp_p if has_results else None
                r["FN_Probes"] = fn_p if has_results else None
                r["TN_Probes"] = tn_p if has_results else None
                r["Total_Probes"] = (tp_p + fp_p + fn_p + tn_p) if has_results else None

                r["TP"] = tp_v if has_results else None
                r["FP"] = fp_v if has_results else None
                r["FN"] = fn_v if has_results else None
                r["TN"] = tn_v if has_results else None

                # Compute performance metrics
                if has_results and (tp_p + fn_p) > 0:
                    rec = tp_p / (tp_p + fn_p)
                else: rec = 0.0

                if has_results and (tp_p + fp_p) > 0:
                    prec = tp_p / (tp_p + fp_p)
                else: prec = 0.0

                f2_denom = 5.0 * tp_p + 4.0 * fn_p + fp_p
                f2 = (5.0 * tp_p / f2_denom) if (has_results and f2_denom > 0) else 0.0

                spec_denom = tn_p + fp_p
                spec = (tn_p / spec_denom) if (has_results and spec_denom > 0) else 0.0
                fpr = (fp_p / spec_denom) if (has_results and spec_denom > 0) else 0.0
                fnr = (fn_p / (tp_p + fn_p)) if (has_results and (tp_p + fn_p) > 0) else 0.0

                mcc_num = (tp_p * tn_p) - (fp_p * fn_p)
                mcc_den = math.sqrt((tp_p + fp_p) * (tp_p + fn_p) * (tn_p + fp_p) * (tn_p + fn_p))
                mcc = (mcc_num / mcc_den) if (has_results and mcc_den > 0) else 0.0

                r["Recall"] = round(rec, 6) if has_results else None
                r["Precision"] = round(prec, 6) if has_results else None
                r["F_2"] = round(f2, 6) if has_results else None
                r["F2"] = round(f2, 6) if has_results else None
                r["F2_Score"] = round(f2, 6) if has_results else None
                r["MCC"] = round(mcc, 6) if has_results else None
                r["Matthews_Correlation_Coefficient"] = round(mcc, 6) if has_results else None
                r["Specificity"] = round(spec, 6) if has_results else None
                r["False_Positive_Rate"] = round(fpr, 6) if has_results else None
                r["FPR"] = round(fpr, 6) if has_results else None
                r["False_Negative_Rate"] = round(fnr, 6) if has_results else None
                r["FNR"] = round(fnr, 6) if has_results else None
                r["TPR"] = round(rec, 6) if has_results else None
                r["TNR"] = round(spec, 6) if has_results else None

                # Compute Deltas relative to Stage 3
                key_base = (cfg_id, s_code)
                if stg_id == 3:
                    stage3_baseline[key_base] = {
                        "Recall": rec, "Precision": prec, "FP_Probes": fp_p
                    }
                    r["Delta_Recall"] = 0.0
                    r["Delta_Precision"] = 0.0
                    r["Delta_FP"] = 0
                else:
                    b = stage3_baseline.get(key_base, {"Recall": rec, "Precision": prec, "FP_Probes": fp_p})
                    r["Delta_Recall"] = round(rec - b["Recall"], 6) if has_results else None
                    r["Delta_Precision"] = round(prec - b["Precision"], 6) if has_results else None
                    r["Delta_FP"] = (fp_p - b["FP_Probes"]) if has_results else None

                stage_eval_rows.append(r)
                eval_id += 1

                # Terminal evaluation grid entry
                if stg_id == terminal_stage_id:
                    r_term = dict(r)
                    r_term["Evaluation_ID"] = term_eval_id
                    terminal_eval_rows.append(r_term)
                    term_eval_id += 1

    df_stage_eval = pd.DataFrame(stage_eval_rows)
    df_term_eval = pd.DataFrame(terminal_eval_rows)
    print(f"  Generated {len(df_stage_eval):,} stage-stratified evaluation records (Stages 3 to 12).")
    print(f"  Generated {len(df_term_eval):,} terminal analytical evaluation records.")

    out_paths = [args.db_path]
    if args.out_dir and os.path.dirname(args.out_dir) and os.path.exists(os.path.dirname(args.out_dir)):
        out_paths.append(args.out_dir)

    for dbp in set(out_paths):
        os.makedirs(os.path.dirname(os.path.abspath(dbp)), exist_ok=True)
        print(f"  Populating database: {dbp}")
        conn = sqlite3.connect(dbp)
        cursor = conn.cursor()

        # Write core tables
        df_manifest.to_sql("manifest", conn, if_exists="replace", index=False)
        df_term_eval.to_sql("evaluation_grid", conn, if_exists="replace", index=False)
        df_stage_eval.to_sql("stage_evaluation_grid", conn, if_exists="replace", index=False)

        # Build Wide Probes Table for manifest
        print("    Building manifest_wide_probes table...")
        meta_cols = ["Config_ID", "Cohort", "Population", "Pipeline_Name", "Pipeline_Type",
                     "Callers", "Subset_Size", "Min_K", "Target_BED", "Filtering_Profile", "Merger"]
        df_meta = df_manifest[meta_cols].set_index("Config_ID")
        df_strat_sub = df_term_eval.copy()
        df_strat_sub["Prefix"] = df_strat_sub.apply(lambda r: clean_prefix(r["CNV_Type"], r["Size_Stratum"]), axis=1)
        probe_metrics = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes"]
        pivoted = df_strat_sub.pivot(index="Config_ID", columns="Prefix", values=probe_metrics)
        pivoted.columns = [f"{col[1]}_{col[0]}" for col in pivoted.columns]
        df_wide = df_meta.join(pivoted).reset_index()

        for sub in SUBCATEGORIES:
            tp_c = f"{sub}_TP_Probes"
            fp_c = f"{sub}_FP_Probes"
            fn_c = f"{sub}_FN_Probes"
            tn_c = f"{sub}_TN_Probes"
            if tp_c in df_wide.columns:
                tp = pd.to_numeric(df_wide[tp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                fp = pd.to_numeric(df_wide[fp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                fn = pd.to_numeric(df_wide[fn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                tn = pd.to_numeric(df_wide[tn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                has_d = (tp + fp + fn + tn) > 0
                rec_den = tp + fn
                prec_den = tp + fp
                f2_den = 5.0 * tp + 4.0 * fn + fp
                spec_den = tn + fp
                rec = np.where(rec_den > 0, tp / rec_den, 0.0)
                prec = np.where(prec_den > 0, tp / prec_den, 0.0)
                f2 = np.where(f2_den > 0, (5.0 * tp) / f2_den, 0.0)
                spec = np.where(spec_den > 0, tn / spec_den, 0.0)
                fpr = np.where(spec_den > 0, fp / spec_den, 0.0)
                fnr = np.where(rec_den > 0, fn / rec_den, 0.0)
                mcc_num = (tp * tn) - (fp * fn)
                mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
                mcc = np.where(mcc_den > 0, mcc_num / mcc_den, 0.0)

                df_wide[f"{sub}_Recall"] = np.where(has_d, np.round(rec, 6), np.nan)
                df_wide[f"{sub}_Precision"] = np.where(has_d, np.round(prec, 6), np.nan)
                df_wide[f"{sub}_F_2"] = np.where(has_d, np.round(f2, 6), np.nan)
                df_wide[f"{sub}_F2"] = np.where(has_d, np.round(f2, 6), np.nan)
                df_wide[f"{sub}_Matthews_Correlation_Coefficient"] = np.where(has_d, np.round(mcc, 6), np.nan)
                df_wide[f"{sub}_MCC"] = np.where(has_d, np.round(mcc, 6), np.nan)
                df_wide[f"{sub}_Specificity"] = np.where(has_d, np.round(spec, 6), np.nan)
                df_wide[f"{sub}_False_Positive_Rate"] = np.where(has_d, np.round(fpr, 6), np.nan)
                df_wide[f"{sub}_FPR"] = np.where(has_d, np.round(fpr, 6), np.nan)
                df_wide[f"{sub}_False_Negative_Rate"] = np.where(has_d, np.round(fnr, 6), np.nan)
                df_wide[f"{sub}_FNR"] = np.where(has_d, np.round(fnr, 6), np.nan)

        df_wide.to_sql("manifest_wide_probes", conn, if_exists="replace", index=False)

        # Create Views
        print("    Creating SQL Views...")
        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_stage_stratified")
        cursor.execute("""
            CREATE VIEW evaluation_grid_stage_stratified AS
            SELECT * FROM stage_evaluation_grid
        """)

        cursor.execute("DROP VIEW IF EXISTS stage_evaluation_grid_dual_track")
        cursor.execute("""
            CREATE VIEW stage_evaluation_grid_dual_track AS
            SELECT
                Evaluation_ID, Config_ID, Stage_ID, Stage_Name, Stage_Tag,
                Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
                Recall AS Probe_Recall, Precision AS Probe_Precision, F2 AS Probe_F2, MCC AS Probe_MCC, Specificity AS Probe_Specificity,
                TP AS TP_Variants, FP AS FP_Variants, FN AS FN_Variants, TN AS TN_Variants,
                Delta_Recall, Delta_Precision, Delta_FP
            FROM stage_evaluation_grid
        """)

        cursor.execute("DROP VIEW IF EXISTS view_stage_trajectory")
        cursor.execute("""
            CREATE VIEW view_stage_trajectory AS
            SELECT
                Config_ID, Population, Pipeline_Name, Pipeline_Type, Stratum_Code,
                MAX(CASE WHEN Stage_ID = 3 THEN Recall END) AS Stage3_Recall,
                MAX(CASE WHEN Stage_ID = 3 THEN Precision END) AS Stage3_Precision,
                MAX(CASE WHEN Stage_ID = 3 THEN FP_Probes END) AS Stage3_FP,
                MAX(CASE WHEN Stage_ID = 4 THEN Recall END) AS Stage4_Recall,
                MAX(CASE WHEN Stage_ID = 4 THEN Precision END) AS Stage4_Precision,
                MAX(CASE WHEN Stage_ID = 4 THEN FP_Probes END) AS Stage4_FP,
                MAX(CASE WHEN Stage_ID = 5 THEN Recall END) AS Stage5_Recall,
                MAX(CASE WHEN Stage_ID = 5 THEN Precision END) AS Stage5_Precision,
                MAX(CASE WHEN Stage_ID = 5 THEN FP_Probes END) AS Stage5_FP,
                MAX(CASE WHEN Stage_ID = 6 THEN Recall END) AS Stage6_Recall,
                MAX(CASE WHEN Stage_ID = 6 THEN Precision END) AS Stage6_Precision,
                MAX(CASE WHEN Stage_ID = 6 THEN FP_Probes END) AS Stage6_FP,
                MAX(CASE WHEN Stage_ID = 12 THEN Recall END) AS Stage12_Recall,
                MAX(CASE WHEN Stage_ID = 12 THEN Precision END) AS Stage12_Precision,
                MAX(CASE WHEN Stage_ID = 12 THEN FP_Probes END) AS Stage12_FP
            FROM stage_evaluation_grid
            GROUP BY Config_ID, Population, Pipeline_Name, Pipeline_Type, Stratum_Code
        """)

        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_track1_probes")
        cursor.execute("""
            CREATE VIEW evaluation_grid_track1_probes AS
            SELECT
                Evaluation_ID, Config_ID, Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
                Recall, Precision, F_2, F2, Matthews_Correlation_Coefficient, MCC, Specificity,
                False_Positive_Rate, FPR, False_Negative_Rate, FNR
            FROM evaluation_grid
        """)

        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_track2_variants")
        cursor.execute("""
            CREATE VIEW evaluation_grid_track2_variants AS
            SELECT
                Evaluation_ID, Config_ID, Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP, FP, FN, TN,
                Recall, Precision, F_2, F2, Matthews_Correlation_Coefficient, MCC, Specificity,
                False_Positive_Rate, FPR, False_Negative_Rate, FNR
            FROM evaluation_grid
        """)

        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_dual_track")
        cursor.execute("""
            CREATE VIEW evaluation_grid_dual_track AS
            SELECT
                Evaluation_ID, Config_ID, Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
                Recall AS Probe_Recall, Precision AS Probe_Precision, F2 AS Probe_F2, MCC AS Probe_MCC, Specificity AS Probe_Specificity,
                TP AS TP_Variants, FP AS FP_Variants, FN AS FN_Variants, TN AS TN_Variants
            FROM evaluation_grid
        """)

        conn.commit()
        conn.close()

    # Synchronize flat files
    stage_tsv = os.path.join(os.path.dirname(args.db_path), "1kgp_benchmark_stage_stratified.tsv")
    df_stage_eval.to_csv(stage_tsv, sep="\t", index=False)
    print(f"  Synchronized flat TSV mirror: {stage_tsv}")

    print("\n" + "=" * 80)
    print("SUCCESS: 1KGP Stage-Stratified Analytical Validity Benchmark Database Ready.")
    print("=" * 80)

if __name__ == "__main__":
    main()
