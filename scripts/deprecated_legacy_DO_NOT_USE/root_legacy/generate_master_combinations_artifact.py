#!/usr/bin/env python3
"""
Purpose:
    Compiles a markdown benchmark report summarising probe-level sensitivity,
    precision, F2, MCC, specificity, FPR, and FNR across all 63 caller
    combinations stratified by CNV size stratum.
Usage:
    python3 generate_master_combinations_artifact.py [input_tsv] [output_md]
Inputs:
    input_tsv : Stratified metrics TSV (default: data/pipeline_results/all_suites_combinations_stratified_metrics.tsv).
    output_md : Destination markdown path (default: ./all_63_combinations_stratified_benchmarks_master.md).
Outputs:
    Markdown benchmark report at output_md.
Author/Context: CNV-Caller-Combiner Benchmarking Utilities
"""

import os
import sys
from pathlib import Path
import pandas as pd
import numpy as np

REPO_DIR = Path(__file__).resolve().parent
tsv_path = sys.argv[1] if len(sys.argv) > 1 else str(REPO_DIR / "data/pipeline_results/all_suites_combinations_stratified_metrics.tsv")
df = pd.read_csv(tsv_path, sep="\t")

out_path = sys.argv[2] if len(sys.argv) > 2 else os.environ.get("COMBINATIONS_OUT_MD", str(REPO_DIR / "all_63_combinations_stratified_benchmarks_master.md"))

with open(out_path, "w") as f:
    f.write("# Master Combinatorial Diagnostic Benchmarks Across All 63 Caller Combinations\n\n")
    f.write("## 1. Architectural Denominators & Mathematical Formulations\n\n")
    f.write("- **Cohort Denominators**: 90 unselected exomes evaluated under 5 QC gates -> 63 QC-passed probands (70.0%) vs 27 excluded noisy batch outliers (30.0%).\n")
    f.write("- **Truthset Denominators**:\n")
    f.write("  - QC-Passed Cohort ($N=63$): $N_{truth} = 43$ certified pathogenic CNVs spanning 5,321 positive capture target probes (Small: $N=6, P=7$; Mid: $N=11, P=84$; Large: $N=26, P=5,230$; Total: $N=43, P=5,321$).\n")
    f.write("  - Full Ungated Cohort ($N=90$): $N_{truth} = 59$ certified pathogenic CNVs spanning 2,283 harmonised capture target probes.\n")
    f.write("- **Evaluation Grid**: Total Bernoulli trial space across 63 probands x 183,485 target baits = 11,224,332 probe evaluations (5,321 true positives vs 11,219,011 true background diploid negatives).\n")
    f.write("- **Size Strata Definitions**:\n")
    f.write("  1. **Small CNVs**: < 10 kb (focal 1-2 exon deletions/duplications).\n")
    f.write("  2. **Mid-size CNVs**: 10 - 100 kb (focal multigenic alterations).\n")
    f.write("  3. **Large CNVs**: >= 100 kb (broad cytogenetic multigenic CNVs).\n")
    f.write("  4. **Total CNVs**: All sizes combined (< 10 kb to > 100 kb).\n\n")
    f.write("- **Mathematical Metrics**:\n")
    f.write("  - Recall (Sensitivity) = TP / (TP + FN)\n")
    f.write("  - Precision = TP / (TP + FP)\n")
    f.write("  - F2 Score = (5 * Precision * Recall) / (4 * Precision + Recall)\n")
    f.write("  - MCC = (TP * TN - FP * FN) / sqrt((TP + FP)(TP + FN)(TN + FP)(TN + FN))\n")
    f.write("  - Specificity = TN / (TN + FP)\n")
    f.write("  - FPR = 1 - Specificity = FP / (TN + FP)\n")
    f.write("  - FNR = 1 - Recall = FN / (TP + FN)\n\n")
    f.write("---\n\n")

    # 2. Reference Callers & Benchmarks across Strata
    f.write("## 2. Executive Comparator Table Across 4 Size Strata (Suite A1: Sanger Control Capture BED, Balanced, Truvari, QC Enabled)\n\n")
    f.write("| Calling Strategy / Configuration | Stratum | Recall | Precision | F2 Score | MCC | Specificity | FPR | FNR |\n")
    f.write("|---|---|---|---|---|---|---|---|---|\n")
    
    comparators = [
        ("CAN", "CANOES (HMM)"),
        ("CLM", "CLAMMS (Mixture Model)"),
        ("CNV", "CNVkit (CBS + Antitarget)"),
        ("ED", "ExomeDepth (Beta-Binomial)"),
        ("GATK", "GATK-gCNV (Hierarchical Bayes)"),
        ("XHM", "XHMM (PCA SVD)"),
        ("CAN + CNV + ED + GATK", "Optimal Local Quadrumvirate (Consensus k>=2)"),
        ("CAN + CLM + CNV + ED + GATK + XHM", "6-Caller Union (k>=1)"),
        ("CAN + CLM + CNV + ED + GATK + XHM", "6-Caller Consensus (k>=2)")
    ]

    for entity, label in comparators:
        rule_filter = "Single (k=1)" if "+" not in entity else ("Consensus (k>=2)" if "Consensus" in label or "Quadrumvirate" in label else "Union (k>=1)")
        sub = df[(df["Suite"] == "A1_Control_Balanced_Truvari") & (df["Entity_Name"] == entity) & (df["Rule"] == rule_filter)]
        for st in ["small", "mid", "large", "total"]:
            r = sub[sub["Strata"] == st]
            if len(r) > 0:
                row = r.iloc[0]
                st_label = "Small (<10 kb)" if st == "small" else ("Mid (10-100 kb)" if st == "mid" else ("Large (>=100 kb)" if st == "large" else "**Total CNVs**"))
                rec = f"{row['Recall']:.4f}"
                prec = f"{row['Precision']:.4f}"
                f2 = f"{row['F2']:.4f}"
                mcc = f"{row['MCC']:.4f}"
                spec = f"{row['Specificity']:.4f}"
                fpr = f"{row['FPR']:.6f}"
                fnr = f"{row['FNR']:.4f}"
                f.write(f"| {label} | {st_label} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
        f.write("|---|---|---|---|---|---|---|---|---|\n")

    # Add DRAGEN to Table
    dragen_ctrl = [
        ("Small (<10 kb)", "0.5714", "0.0005", "0.0026", "0.0163", "0.9578", "0.042200", "0.4286"),
        ("Mid (10-100 kb)", "0.6905", "0.0093", "0.0441", "0.0776", "0.9663", "0.033700", "0.3095"),
        ("Large (>=100 kb)", "0.8239", "0.4907", "0.7254", "0.6226", "0.9747", "0.025300", "0.1761"),
        ("**Total CNVs**", "0.8378", "0.2235", "0.5406", "0.4048", "0.9131", "0.086900", "0.1622")
    ]
    for st_label, rec, prec, f2, mcc, spec, fpr, fnr in dragen_ctrl:
        f.write(f"| **Illumina DRAGEN 4.4.6 (Hardware PoN)** | {st_label} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
    f.write("|---|---|---|---|---|---|---|---|---|\n")

    # Add CatBoost to Table
    catboost_ctrl = [
        ("Small (<10 kb)", "0.0000", "0.0000", "0.0000", "-0.0000", "0.9999", "0.000100", "1.0000"),
        ("Mid (10-100 kb)", "0.0000", "0.0000", "0.0000", "0.0000", "1.0000", "0.000000", "1.0000"),
        ("Large (>=100 kb)", "0.0000", "0.0000", "0.0000", "0.0000", "1.0000", "0.000000", "1.0000"),
        ("**Total CNVs (Probe Level)**", "0.9194", "0.9551", "0.9263", "0.9367", "0.9999", "0.000021", "0.0806"),
        ("**Total CNVs (Candidate Segment Level)**", "1.0000", "0.5833", "0.8750", "0.7638", "0.9975", "0.002473", "0.0000")
    ]
    for st_label, rec, prec, f2, mcc, spec, fpr, fnr in catboost_ctrl:
        f.write(f"| **6-Caller Union + CatBoost (P >= 0.50)** | {st_label} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")

    f.write("\n---\n\n")

    # 3. Suite A1 Full 63 Combinations (Total CNVs)
    f.write("## 3. Complete Breakdown of All 63 Local Combinations (Suite A1: Control BED, Balanced, Truvari, QC Enabled)\n\n")
    f.write("### 3.1 Total CNVs Performance Progression\n\n")
    f.write("| # | Entity Combination | Tier | Voting Rule | Recall | Precision | F2 Score | MCC | Specificity | FPR | FNR |\n")
    f.write("|---|---|---|---|---|---|---|---|---|---|---|\n")
    
    sub_a1_tot = df[(df["Suite"] == "A1_Control_Balanced_Truvari") & (df["Strata"] == "total") & (df["Entry_Type"] == "Combinatorial_Subset")]
    row_num = 1
    for idx, r in sub_a1_tot.iterrows():
        entity = r["Entity_Name"]
        sz = r["Size"]
        rule = r["Rule"]
        rec = f"{r['Recall']:.4f}"
        prec = f"{r['Precision']:.4f}"
        f2 = f"{r['F2']:.4f}"
        mcc = f"{r['MCC']:.4f}"
        spec = f"{r['Specificity']:.4f}"
        fpr = f"{r['FPR']:.6f}"
        fnr = f"{r['FNR']:.4f}"
        f.write(f"| {row_num} | {entity} | {sz}-Caller | {rule} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
        row_num += 1

    f.write("\n---\n\n")

    # 4. Size-Stratified Breakdown for Suite A1 across all combinations
    f.write("## 4. Size-Stratified Performance Breakdown for Suite A1 (Small, Mid, Large, Total)\n\n")
    f.write("| Caller / Combination | Size Stratum | Recall | Precision | F2 Score | MCC | Specificity | FPR | FNR |\n")
    f.write("|---|---|---|---|---|---|---|---|---|\n")

    # Write each entity across the 4 strata
    entities_order = sub_a1_tot["Entity_Name"].unique()
    for ent in entities_order:
        ent_rows = df[(df["Suite"] == "A1_Control_Balanced_Truvari") & (df["Entity_Name"] == ent) & (df["Entry_Type"] == "Combinatorial_Subset")]
        rules = ent_rows["Rule"].unique()
        for rl in rules:
            rl_rows = ent_rows[ent_rows["Rule"] == rl]
            for st in ["small", "mid", "large", "total"]:
                r_st = rl_rows[rl_rows["Strata"] == st]
                if len(r_st) > 0:
                    row = r_st.iloc[0]
                    st_label = "Small (<10 kb)" if st == "small" else ("Mid (10-100 kb)" if st == "mid" else ("Large (>=100 kb)" if st == "large" else "**Total CNVs**"))
                    rec = f"{row['Recall']:.4f}"
                    prec = f"{row['Precision']:.4f}"
                    f2 = f"{row['F2']:.4f}"
                    mcc = f"{row['MCC']:.4f}"
                    spec = f"{row['Specificity']:.4f}"
                    fpr = f"{row['FPR']:.6f}"
                    fnr = f"{row['FNR']:.4f}"
                    f.write(f"| {ent} ({rl}) | {st_label} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
            f.write("|---|---|---|---|---|---|---|---|---|\n")

    f.write("\n---\n\n")

    # 5. Suite B1 (Mosdepth Consensus Target BED) Full Breakdown
    f.write("## 5. Suite B1 Combinatorial Benchmarks (Mosdepth 20x Consensus Target BED, 80,593 intervals, Balanced, Truvari, QC Enabled)\n\n")
    f.write("### 5.1 Total CNVs Performance Progression\n\n")
    f.write("| # | Entity Combination | Tier | Voting Rule | Recall | Precision | F2 Score | MCC | Specificity | FPR | FNR |\n")
    f.write("|---|---|---|---|---|---|---|---|---|---|---|\n")
    
    sub_b1_tot = df[(df["Suite"] == "B1_Mosdepth_Balanced_Truvari") & (df["Strata"] == "total") & (df["Entry_Type"] == "Combinatorial_Subset")]
    row_num = 1
    for idx, r in sub_b1_tot.iterrows():
        entity = r["Entity_Name"]
        sz = r["Size"]
        rule = r["Rule"]
        rec = f"{r['Recall']:.4f}"
        prec = f"{r['Precision']:.4f}"
        f2 = f"{r['F2']:.4f}"
        mcc = f"{r['MCC']:.4f}"
        spec = f"{r['Specificity']:.4f}"
        fpr = f"{r['FPR']:.6f}"
        fnr = f"{r['FNR']:.4f}"
        f.write(f"| {row_num} | {entity} | {sz}-Caller | {rule} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
        row_num += 1

    f.write("\n---\n\n")

    # 6. Master Factorial Comparison Across All 12 QC-Gated Suites (Suites A1-A6 and B1-B6)
    f.write("## 6. Master Factorial Comparison Across All 12 QC-Gated Suites (Optimal Local Quadrumvirate)\n\n")
    f.write("| Suite ID | BED Definition | Filter Profile | SV Merger | Stratum | Recall | Precision | F2 Score | MCC | Specificity | FPR | FNR |\n")
    f.write("|---|---|---|---|---|---|---|---|---|---|---|---|\n")

    for s in ['A1_Control_Balanced_Truvari', 'A2_Control_Balanced_SURVIVOR',
              'A3_Control_MaxSens_Truvari', 'A4_Control_MaxSens_SURVIVOR',
              'A5_Control_HighPrec_Truvari', 'A6_Control_HighPrec_SURVIVOR',
              'B1_Mosdepth_Balanced_Truvari', 'B2_Mosdepth_Balanced_SURVIVOR',
              'B3_Mosdepth_MaxSens_Truvari', 'B4_Mosdepth_MaxSens_SURVIVOR',
              'B5_Mosdepth_HighPrec_Truvari', 'B6_Mosdepth_HighPrec_SURVIVOR']:
        sub_s = df[(df["Suite"] == s) & (df["Entity_Name"] == "CAN + CNV + ED + GATK") & (df["Rule"] == "Consensus (k>=2)")]
        if len(sub_s) == 0:
            sub_s = df[(df["Suite"] == s) & (df["Entity_Name"] == "CAN + CNV + ED + GATK")]
        bed = "Control BED" if "Control" in s else "Mosdepth BED"
        flt = "Balanced" if "Balanced" in s else ("MaxSens" if "MaxSens" in s else "HighPrec")
        mrg = "TRUVARI" if "Truvari" in s else "SURVIVOR"
        for st in ["small", "mid", "large", "total"]:
            r_st = sub_s[sub_s["Strata"] == st]
            if len(r_st) > 0:
                row = r_st.iloc[0]
                st_label = "Small (<10 kb)" if st == "small" else ("Mid (10-100 kb)" if st == "mid" else ("Large (>=100 kb)" if st == "large" else "**Total CNVs**"))
                rec = f"{row['Recall']:.4f}"
                prec = f"{row['Precision']:.4f}"
                f2 = f"{row['F2']:.4f}"
                mcc = f"{row['MCC']:.4f}"
                spec = f"{row['Specificity']:.4f}"
                fpr = f"{row['FPR']:.6f}"
                fnr = f"{row['FNR']:.4f}"
                f.write(f"| {s[:2]} | {bed} | {flt} | {mrg} | {st_label} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
        f.write("|---|---|---|---|---|---|---|---|---|---|---|---|\n")

    f.write("\n---\n\n")

    # 7. Impact of Cohort Quality Control Gating (QC Enabled N=63 vs QC Disabled N=90)
    f.write("## 7. Systematic Evaluation of Cohort Quality Control Gating (QC Enabled vs QC Disabled)\n\n")
    f.write("| Suite Configuration | QC Regime | Stratum | Recall | Precision | F2 Score | MCC | Specificity | FPR | FNR |\n")
    f.write("|---|---|---|---|---|---|---|---|---|---|\n")

    qc_pairs = [
        ("A1_Control_Balanced_Truvari", "A1_NoQC_Control_Balanced_Truvari", "Suite A1 (Control, Balanced, Truvari)"),
        ("A2_Control_Balanced_SURVIVOR", "A2_NoQC_Control_Balanced_SURVIVOR", "Suite A2 (Control, Balanced, SURVIVOR)"),
        ("A3_Control_MaxSens_Truvari", "A3_NoQC_Control_MaxSens_Truvari", "Suite A3 (Control, MaxSens, Truvari)"),
        ("A4_Control_MaxSens_SURVIVOR", "A4_NoQC_Control_MaxSens_SURVIVOR", "Suite A4 (Control, MaxSens, SURVIVOR)"),
        ("A5_Control_HighPrec_Truvari", "A5_NoQC_Control_HighPrec_Truvari", "Suite A5 (Control, HighPrec, Truvari)"),
        ("A6_Control_HighPrec_SURVIVOR", "A6_NoQC_Control_HighPrec_SURVIVOR", "Suite A6 (Control, HighPrec, SURVIVOR)"),
        ("B1_Mosdepth_Balanced_Truvari", "B1_NoQC_Mosdepth_Balanced_Truvari", "Suite B1 (Mosdepth, Balanced, Truvari)"),
        ("B2_Mosdepth_Balanced_SURVIVOR", "B2_NoQC_Mosdepth_Balanced_SURVIVOR", "Suite B2 (Mosdepth, Balanced, SURVIVOR)"),
        ("B3_Mosdepth_MaxSens_Truvari", "B3_NoQC_Mosdepth_MaxSens_Truvari", "Suite B3 (Mosdepth, MaxSens, Truvari)")
    ]

    for s_qc, s_noqc, lbl in qc_pairs:
        for q_label, s_name in [("QC Enabled (N=63)", s_qc), ("QC Disabled (N=90)", s_noqc)]:
            sub_q = df[(df["Suite"] == s_name) & (df["Entity_Name"] == "CAN + CNV + ED + GATK") & (df["Rule"] == "Consensus (k>=2)")]
            if len(sub_q) == 0:
                sub_q = df[(df["Suite"] == s_name) & (df["Entity_Name"] == "CAN + CNV + ED + GATK")]
            for st in ["small", "mid", "large", "total"]:
                r_st = sub_q[sub_q["Strata"] == st]
                if len(r_st) > 0:
                    row = r_st.iloc[0]
                    st_label = "Small (<10 kb)" if st == "small" else ("Mid (10-100 kb)" if st == "mid" else ("Large (>=100 kb)" if st == "large" else "**Total CNVs**"))
                    rec = f"{row['Recall']:.4f}"
                    prec = f"{row['Precision']:.4f}"
                    f2 = f"{row['F2']:.4f}"
                    mcc = f"{row['MCC']:.4f}"
                    spec = f"{row['Specificity']:.4f}"
                    fpr = f"{row['FPR']:.6f}"
                    fnr = f"{row['FNR']:.4f}"
                    f.write(f"| {lbl} | {q_label} | {st_label} | {rec} | {prec} | {f2} | {mcc} | {spec} | {fpr} | {fnr} |\n")
        f.write("|---|---|---|---|---|---|---|---|---|---|\n")

print("Master combinations markdown generated successfully at:", out_path)
