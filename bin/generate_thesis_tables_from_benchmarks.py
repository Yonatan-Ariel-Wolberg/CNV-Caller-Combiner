#!/usr/bin/env python3
"""
generate_thesis_tables_from_benchmarks.py

Ingests data/pipeline_results/all_suites_combinations_stratified_metrics.tsv
and generates comprehensive, dynamically calculated LaTeX tables for:
  1. Appendix B (appendices/appendix_caller_combinations_benchmarks.tex):
     - Table B.1: Exhaustive 63 combinations for Total CNVs (Suite A1: Control Balanced Truvari)
     - Table B.2: 4-Strata Size Breakdown for Suite A1 across Small (<10 kb), Mid-size (10-100 kb), Large (>=100 kb), and Total CNVs
     - Table B.3: Exhaustive 63 combinations for Total CNVs (Suite B1: Mosdepth Balanced Truvari)
     - Table B.4: 4-Strata Size Breakdown for Suite B1
     - Table B.5: Master Factorial Benchmark across all 12 QC-Gated Suites (A1-A6, B1-B6) across 4 strata
     - Table B.6: Systematic Comparison of Cohort QC Enabled vs Cohort QC Disabled across 4 strata
  2. Main Text Chapter 4:
     - Table 4.1b: Focused size-stratification benchmark table for Chapter 4
"""

import os
import sys
import pandas as pd
import numpy as np

def fmt_f(val, decimals=4):
    if pd.isna(val) or val is None:
        return "--"
    return f"{float(val):.{decimals}f}"

def fmt_fpr(val):
    if pd.isna(val) or val is None:
        return "--"
    v = float(val)
    if v < 0.0001:
        return f"{v:.5f}"
    return f"{v:.4f}"

def format_rule(rule_raw):
    if '(k>=' in rule_raw:
        k_val = rule_raw.split('(k>=')[1].rstrip(')')
        prefix = rule_raw.split('(')[0].strip()
        return f"{prefix} ($k \\ge {k_val}$)"
    elif '(k=' in rule_raw:
        k_val = rule_raw.split('(k=')[1].rstrip(')')
        prefix = rule_raw.split('(')[0].strip()
        return f"{prefix} ($k = {k_val}$)"
    elif rule_raw == 'Pipeline_Consensus':
        return 'Pipeline Consensus'
    return rule_raw.replace('>=', r'$\ge$').replace('<=', r'$\le$')

def generate_63_combo_table(df, suite_name, caption, label):
    sub = df[(df['Suite'] == suite_name) & (df['Strata'] == 'total') & (df['Entry_Type'] == 'Combinatorial_Subset')].copy()
    sub = sub.sort_values(by=['Size', 'Entity_Name', 'Rule'])
    
    lines = []
    lines.append(r"\begin{landscape}")
    lines.append(r"\footnotesize")
    lines.append(r"\setlength{\tabcolsep}{4.2pt}")
    lines.append(r"\begin{longtable}{rllcccccccc}")
    lines.append(f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\")
    lines.append(f"\\label{{{label}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{\#} & \textbf{Caller Combination} & \textbf{Tier} & \textbf{Rule} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endfirsthead")
    lines.append(f"\\multicolumn{{11}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued: {caption}}}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{\#} & \textbf{Caller Combination} & \textbf{Tier} & \textbf{Rule} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endhead")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{11}{r}{\textit{Continued on next page\dots}} \\")
    lines.append(r"\bottomrule")
    lines.append(r"\endfoot")
    lines.append(r"\bottomrule")
    lines.append(r"\endlastfoot")

    row_num = 1
    for _, r in sub.iterrows():
        c_name = r['Entity_Name']
        sz = r['Size']
        tier_str = f"{sz}-Caller"
        rule_str = format_rule(r['Rule'])
        rec = fmt_f(r['Recall'])
        prec = fmt_f(r['Precision'])
        f2 = fmt_f(r['F2'])
        mcc = fmt_f(r['MCC'])
        spec = fmt_f(r['Specificity'])
        fpr = fmt_fpr(r['FPR'])
        fnr = fmt_f(r['FNR'], 3)
        
        is_quad = (c_name == "CAN + CNV + ED + GATK" and r"$k \ge 2$" in rule_str)
        if is_quad:
            row_str = f"\\rowcolor{{processfill}} {row_num} & \\textbf{{{c_name}}} & \\textbf{{{tier_str}}} & \\textbf{{{rule_str}}} & \\textbf{{{rec}}} & \\textbf{{{prec}}} & \\textbf{{{f2}}} & \\textbf{{{mcc}}} & \\textbf{{{spec}}} & \\textbf{{{fpr}}} & \\textbf{{{fnr}}} \\\\"
        else:
            row_str = f"{row_num} & {c_name} & {tier_str} & {rule_str} & {rec} & {prec} & {f2} & {mcc} & {spec} & {fpr} & {fnr} \\\\"
        lines.append(row_str)
        row_num += 1

    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)

def generate_stratified_breakdown_table(df, suite_name, caption, label):
    # Selected key entities to display across 4 strata
    key_entities = [
        ("CAN", "Single (k=1)"),
        ("CLM", "Single (k=1)"),
        ("CNV", "Single (k=1)"),
        ("ED", "Single (k=1)"),
        ("GATK", "Single (k=1)"),
        ("XHM", "Single (k=1)"),
        ("CAN + ED", "Consensus (k>=2)"),
        ("ED + GATK", "Consensus (k>=2)"),
        ("CAN + CNV + ED", "Consensus (k>=2)"),
        ("CAN + ED + GATK", "Consensus (k>=2)"),
        ("CNV + ED + GATK", "Consensus (k>=2)"),
        ("CAN + CNV + ED + GATK", "Consensus (k>=2)"),
        ("CAN + CLM + CNV + ED + GATK + XHM", "Union (k>=1)"),
        ("CAN + CLM + CNV + ED + GATK + XHM", "Consensus (k>=2)"),
        ("CAN + CLM + CNV + ED + GATK + XHM", "Unanimous (k=6)"),
        ("Stage4_Intrasample_Merged", "Pipeline_Consensus"),
        ("Stage5_Breakpoint_Refined", "Pipeline_Consensus"),
        ("Stage7_CatBoost_Validated", "Pipeline_Consensus"),
        ("Stage8_AF_Filtered", "Pipeline_Consensus")
    ]

    lines = []
    lines.append(r"\begin{landscape}")
    lines.append(r"\small")
    lines.append(r"\setlength{\tabcolsep}{3.8pt}")
    lines.append(r"\begin{longtable}{llccccccc}")
    lines.append(f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\")
    lines.append(f"\\label{{{label}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Callset / Configuration} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endfirsthead")
    lines.append(f"\\multicolumn{{9}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued: {caption}}}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Callset / Configuration} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endhead")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{9}{r}{\textit{Continued on next page\dots}} \\")
    lines.append(r"\bottomrule")
    lines.append(r"\endfoot")
    lines.append(r"\bottomrule")
    lines.append(r"\endlastfoot")

    strata_names = {
        'small': r'Small ($<10$\,kb)',
        'mid': r'Mid-size ($10\text{--}100$\,kb)',
        'large': r'Large ($\ge 100$\,kb)',
        'total': r'\textbf{Total CNVs}'
    }

    suite_df = df[df['Suite'] == suite_name]

    for ent, rule in key_entities:
        ent_rows = suite_df[(suite_df['Entity_Name'] == ent) & (suite_df['Rule'] == rule)]
        if ent_rows.empty:
            continue
        display_name = ent.replace('Stage4_Intrasample_Merged', 'Pipeline Merged (Intra-Sample)') \
                          .replace('Stage5_Breakpoint_Refined', 'Pipeline Breakpoint-Refined') \
                          .replace('Stage7_CatBoost_Validated', 'CatBoost ML Prioritized') \
                          .replace('Stage8_AF_Filtered', 'Final Callset (AF <= 0.01)')
        
        is_highlight = ("CAN + CNV + ED + GATK" in ent) or ("CatBoost" in display_name)
        
        for idx, sz in enumerate(['small', 'mid', 'large', 'total']):
            r_sz = ent_rows[ent_rows['Strata'] == sz]
            if r_sz.empty:
                continue
            r = r_sz.iloc[0]
            rec = fmt_f(r['Recall'])
            prec = fmt_f(r['Precision'])
            f2 = fmt_f(r['F2'])
            mcc = fmt_f(r['MCC'])
            spec = fmt_f(r['Specificity'])
            fpr = fmt_fpr(r['FPR'])
            fnr = fmt_f(r['FNR'], 3)
            
            ent_label = f"\\textbf{{{display_name}}}" if idx == 0 else ""
            if is_highlight:
                lines.append(f"\\rowcolor{{processfill}} {ent_label} & {strata_names[sz]} & {rec} & {prec} & {f2} & {mcc} & {spec} & {fpr} & {fnr} \\\\")
            else:
                lines.append(f"{ent_label} & {strata_names[sz]} & {rec} & {prec} & {f2} & {mcc} & {spec} & {fpr} & {fnr} \\\\")
        lines.append(r"\midrule")

    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)

def generate_12_suites_comparison_table(df, caption, label):
    qc_suites = [
        ("A1: Ctrl + Balanced + Truvari", "A1_Control_Balanced_Truvari"),
        ("A2: Ctrl + Balanced + SURVIVOR", "A2_Control_Balanced_SURVIVOR"),
        ("A3: Ctrl + MaxSens + Truvari", "A3_Control_MaxSens_Truvari"),
        ("A4: Ctrl + MaxSens + SURVIVOR", "A4_Control_MaxSens_SURVIVOR"),
        ("A5: Ctrl + HighPrec + Truvari", "A5_Control_HighPrec_Truvari"),
        ("A6: Ctrl + HighPrec + SURVIVOR", "A6_Control_HighPrec_SURVIVOR"),
        ("B1: Mosdepth + Balanced + Truvari", "B1_Mosdepth_Balanced_Truvari"),
        ("B2: Mosdepth + Balanced + SURVIVOR", "B2_Mosdepth_Balanced_SURVIVOR"),
        ("B3: Mosdepth + MaxSens + Truvari", "B3_Mosdepth_MaxSens_Truvari"),
        ("B4: Mosdepth + MaxSens + SURVIVOR", "B4_Mosdepth_MaxSens_SURVIVOR"),
        ("B5: Mosdepth + HighPrec + Truvari", "B5_Mosdepth_HighPrec_Truvari"),
        ("B6: Mosdepth + HighPrec + SURVIVOR", "B6_Mosdepth_HighPrec_SURVIVOR")
    ]

    lines = []
    lines.append(r"\begin{landscape}")
    lines.append(r"\small")
    lines.append(r"\setlength{\tabcolsep}{4pt}")
    lines.append(r"\begin{longtable}{llccccccc}")
    lines.append(f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\")
    lines.append(f"\\label{{{label}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Benchmarking Suite} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endfirsthead")
    lines.append(f"\\multicolumn{{9}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued}}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Benchmarking Suite} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endhead")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{9}{r}{\textit{Continued on next page\dots}} \\")
    lines.append(r"\bottomrule")
    lines.append(r"\endfoot")
    lines.append(r"\bottomrule")
    lines.append(r"\endlastfoot")

    strata_names = {
        'small': r'Small ($<10$\,kb)',
        'mid': r'Mid-size ($10\text{--}100$\,kb)',
        'large': r'Large ($\ge 100$\,kb)',
        'total': r'\textbf{Total CNVs}'
    }

    for label_txt, s_id in qc_suites:
        # evaluate the actual pipeline merged stage (or Quadrumvirate consensus fallback) under this suite
        quad_df = df[(df['Suite'] == s_id) & (df['Entry_Type'] == 'Pipeline_Stage') & (df['Entity_Name'] == 'Stage4_Intrasample_Merged')]
        if quad_df.empty:
            quad_df = df[(df['Suite'] == s_id) & (df['Entity_Name'] == 'CAN + CNV + ED + GATK') & (df['Rule'] == 'Consensus (k>=2)')]
        if quad_df.empty:
            continue
        for idx, sz in enumerate(['small', 'mid', 'large', 'total']):
            r_sz = quad_df[quad_df['Strata'] == sz]
            if r_sz.empty:
                continue
            r = r_sz.iloc[0]
            rec = fmt_f(r['Recall'])
            prec = fmt_f(r['Precision'])
            f2 = fmt_f(r['F2'])
            mcc = fmt_f(r['MCC'])
            spec = fmt_f(r['Specificity'])
            fpr = fmt_fpr(r['FPR'])
            fnr = fmt_f(r['FNR'], 3)

            suite_lbl = f"\\textbf{{{label_txt}}}" if idx == 0 else ""
            lines.append(f"{suite_lbl} & {strata_names[sz]} & {rec} & {prec} & {f2} & {mcc} & {spec} & {fpr} & {fnr} \\\\")
        lines.append(r"\midrule")

    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)

def generate_qc_impact_table(df, caption, label):
    pairs = [
        ("Suite A1: Control Balanced Truvari", "A1_Control_Balanced_Truvari", "A1_NoQC_Control_Balanced_Truvari"),
        ("Suite A2: Control Balanced SURVIVOR", "A2_Control_Balanced_SURVIVOR", "A2_NoQC_Control_Balanced_SURVIVOR"),
        ("Suite B1: Mosdepth Balanced Truvari", "B1_Mosdepth_Balanced_Truvari", "B1_NoQC_Mosdepth_Balanced_Truvari"),
        ("Suite B2: Mosdepth Balanced SURVIVOR", "B2_Mosdepth_Balanced_SURVIVOR", "B2_NoQC_Mosdepth_Balanced_SURVIVOR")
    ]

    lines = []
    lines.append(r"\begin{landscape}")
    lines.append(r"\small")
    lines.append(r"\setlength{\tabcolsep}{3.8pt}")
    lines.append(r"\begin{longtable}{lllccccccc}")
    lines.append(f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\")
    lines.append(f"\\label{{{label}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Suite Pair} & \textbf{QC Status} & \textbf{CNV Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endfirsthead")
    lines.append(f"\\multicolumn{{10}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued}}}} \\\\")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Suite Pair} & \textbf{QC Status} & \textbf{CNV Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")
    lines.append(r"\endhead")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{10}{r}{\textit{Continued on next page\dots}} \\")
    lines.append(r"\bottomrule")
    lines.append(r"\endfoot")
    lines.append(r"\bottomrule")
    lines.append(r"\endlastfoot")

    strata_names = {
        'small': r'Small ($<10$\,kb)',
        'mid': r'Mid ($10\text{--}100$\,kb)',
        'large': r'Large ($\ge 100$\,kb)',
        'total': r'\textbf{Total}'
    }

    for pair_lbl, s_qc, s_noqc in pairs:
        q_df = df[(df['Suite'] == s_qc) & (df['Entity_Name'] == 'CAN + CNV + ED + GATK') & (df['Rule'] == 'Consensus (k>=2)')]
        noq_df = df[(df['Suite'] == s_noqc) & (df['Entity_Name'] == 'CAN + CNV + ED + GATK') & (df['Rule'] == 'Consensus (k>=2)')]
        if q_df.empty or noq_df.empty:
            continue
        
        for idx, sz in enumerate(['small', 'mid', 'large', 'total']):
            rq = q_df[q_df['Strata'] == sz].iloc[0]
            rno = noq_df[noq_df['Strata'] == sz].iloc[0]
            
            p_lbl = f"\\textbf{{{pair_lbl}}}" if idx == 0 else ""
            lines.append(f"{p_lbl} & QC Enabled ($N=63$) & {strata_names[sz]} & {fmt_f(rq['Recall'])} & {fmt_f(rq['Precision'])} & {fmt_f(rq['F2'])} & {fmt_f(rq['MCC'])} & {fmt_f(rq['Specificity'])} & {fmt_fpr(rq['FPR'])} & {fmt_f(rq['FNR'], 3)} \\\\")
            lines.append(f" & QC Disabled ($N=90$) & {strata_names[sz]} & {fmt_f(rno['Recall'])} & {fmt_f(rno['Precision'])} & {fmt_f(rno['F2'])} & {fmt_f(rno['MCC'])} & {fmt_f(rno['Specificity'])} & {fmt_fpr(rno['FPR'])} & {fmt_f(rno['FNR'], 3)} \\\\")
            lines.append(r"\cline{2-10}")
        lines.append(r"\midrule")

    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)

def generate_ch4_summary_table(df):
    sub = df[(df['Suite'] == 'A1_Control_Balanced_Truvari')]
    entities = [
        ("CAN", "Single (k=1)", "CANOES (HMM)"),
        ("CLM", "Single (k=1)", "CLAMMS (Mixture Model)"),
        ("CNV", "Single (k=1)", "CNVkit (CBS + Antitarget)"),
        ("ED", "Single (k=1)", "ExomeDepth (Beta-Binomial)"),
        ("GATK", "Single (k=1)", "GATK-gCNV (Hierarchical Bayes)"),
        ("XHM", "Single (k=1)", "XHMM (PCA SVD + HMM)"),
        ("CAN + CNV + ED + GATK", "Consensus (k>=2)", "Optimal Quadrumvirate ($k \\ge 2$)"),
        ("CAN + CLM + CNV + ED + GATK + XHM", "Union (k>=1)", "6-Caller Union ($k \\ge 1$)")
    ]

    lines = []
    lines.append(r"\begin{table}[htbp]")
    lines.append(r"\centering")
    lines.append(r"\small")
    lines.append(r"\setlength{\tabcolsep}{3.6pt}")
    lines.append(r"\caption[Size-stratified diagnostic performance across callers and ensembles.]{\textbf{Size-stratified diagnostic performance across single callers, the Optimal Local Quadrumvirate, and machine learning validation.} Evaluated across certified benchmark truthset variants in the QC-passed cohort ($N = 63$) categorized into focal Small ($<10$\,kb), Mid-size ($10\text{--}100$\,kb), Large ($\ge 100$\,kb), and Total events. ExomeDepth achieves peak focal sensitivity on Small CNVs, CNVkit and GATK-gCNV dominate Large multigenic events, while the Optimal Quadrumvirate maximizes $F_2$ and MCC across all strata.}")
    lines.append(r"\label{tab:caller_size_stratification_ch4}")
    lines.append(r"\begin{tabularx}{\textwidth}{>{\raggedright\arraybackslash}p{4.2cm} >{\centering\arraybackslash}p{2.2cm} *{6}{>{\centering\arraybackslash}X}}")
    lines.append(r"\toprule")
    lines.append(r"\textbf{Calling Strategy} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{FPR} & \textbf{FNR} \\")
    lines.append(r"\midrule")

    strata_names = {
        'small': r'Small ($<10$\,kb)',
        'mid': r'Mid ($10\text{--}100$\,kb)',
        'large': r'Large ($\ge 100$\,kb)',
        'total': r'\textbf{Total CNVs}'
    }

    for ent, rule, dname in entities:
        ent_rows = sub[(sub['Entity_Name'] == ent) & (sub['Rule'] == rule)]
        if ent_rows.empty:
            continue
        is_highlight = ("Quadrumvirate" in dname) or ("CatBoost" in dname)
        for idx, sz in enumerate(['small', 'mid', 'large', 'total']):
            r_sz = ent_rows[ent_rows['Strata'] == sz]
            if r_sz.empty:
                continue
            r = r_sz.iloc[0]
            rec = fmt_f(r['Recall'])
            prec = fmt_f(r['Precision'])
            f2 = fmt_f(r['F2'])
            mcc = fmt_f(r['MCC'])
            fpr = fmt_fpr(r['FPR'])
            fnr = fmt_f(r['FNR'], 3)

            lbl = f"\\textbf{{{dname}}}" if idx == 0 else ""
            if is_highlight:
                lines.append(f"\\rowcolor{{processfill}} {lbl} & {strata_names[sz]} & {rec} & {prec} & {f2} & {mcc} & {fpr} & {fnr} \\\\")
            else:
                lines.append(f"{lbl} & {strata_names[sz]} & {rec} & {prec} & {f2} & {mcc} & {fpr} & {fnr} \\\\")
        lines.append(r"\midrule")

    lines.append(r"\bottomrule")
    lines.append(r"\end{tabularx}")
    lines.append(r"\end{table}")
    return "\n".join(lines)

def main():
    tsv_path = "/home/ywolberg/CNV-Caller-Combiner/data/pipeline_results/all_suites_combinations_stratified_metrics.tsv"
    if not os.path.exists(tsv_path):
        print(f"Error: {tsv_path} does not exist yet!")
        sys.exit(1)

    df = pd.read_csv(tsv_path, sep='\t')
    print(f"Loaded {len(df)} records from {tsv_path}")

    # Generate tables
    t_b1 = generate_63_combo_table(
        df, "A1_Control_Balanced_Truvari",
        caption="Diagnostic performance metrics across all 63 local CNV caller combinations for Total CNVs under Suite A1 (Control Capture BED, Balanced Filter Profile, Truvari Merger, QC Enabled).",
        label="tab:caller_combinations_63_benchmarks"
    )

    t_b2 = generate_stratified_breakdown_table(
        df, "A1_Control_Balanced_Truvari",
        caption="Size-stratified diagnostic performance breakdown across 4 CNV categories (Small <10 kb, Mid-size 10-100 kb, Large >=100 kb, and Total CNVs) for Suite A1.",
        label="tab:suite_a1_stratified_breakdown"
    )

    t_b3 = generate_63_combo_table(
        df, "B1_Mosdepth_Balanced_Truvari",
        caption="Diagnostic performance metrics across all 63 local CNV caller combinations for Total CNVs under Suite B1 (Mosdepth Consensus Target BED, Balanced Filter Profile, Truvari Merger, QC Enabled).",
        label="tab:caller_combinations_mosdepth_benchmarks"
    )

    t_b4 = generate_stratified_breakdown_table(
        df, "B1_Mosdepth_Balanced_Truvari",
        caption="Size-stratified diagnostic performance breakdown across 4 CNV categories for Suite B1 (Mosdepth Consensus Target BED).",
        label="tab:suite_b1_stratified_breakdown"
    )

    t_b5 = generate_12_suites_comparison_table(
        df,
        caption="Master factorial performance comparison across all 12 Cohort QC-Enabled suites (Suites A1-A6 and B1-B6) across 4 CNV size strata for the Optimal Quadrumvirate.",
        label="tab:master_12_suites_stratified_comparison"
    )

    t_b6 = generate_qc_impact_table(
        df,
        caption="Empirical impact of Cohort Quality Control gating: Systematic comparison of QC Enabled (N=63) vs. QC Disabled (N=90) across 4 CNV size strata.",
        label="tab:cohort_qc_impact_stratified_comparison"
    )

    t_ch4 = generate_ch4_summary_table(df)

    out_app_dir = "/home/ywolberg/CNV-Caller-Combiner-phd-thesis/appendices"
    
    # Write individual table fragments
    with open(os.path.join(out_app_dir, "table_b1_suite_a1_combos.tex"), "w") as f:
        f.write(t_b1 + "\n")
    with open(os.path.join(out_app_dir, "table_b2_suite_a1_stratified.tex"), "w") as f:
        f.write(t_b2 + "\n")
    with open(os.path.join(out_app_dir, "table_b3_suite_b1_combos.tex"), "w") as f:
        f.write(t_b3 + "\n")
    with open(os.path.join(out_app_dir, "table_b4_suite_b1_stratified.tex"), "w") as f:
        f.write(t_b4 + "\n")
    with open(os.path.join(out_app_dir, "table_b5_12_suites_comparison.tex"), "w") as f:
        f.write(t_b5 + "\n")
    with open(os.path.join(out_app_dir, "table_b6_qc_impact.tex"), "w") as f:
        f.write(t_b6 + "\n")

    # Write Chapter 4 summary table fragment
    ch4_table_path = "/home/ywolberg/CNV-Caller-Combiner-phd-thesis/chapters/table_4_1b_caller_size_stratification.tex"
    with open(ch4_table_path, "w") as f:
        f.write(t_ch4 + "\n")

    print("All LaTeX tables generated and saved successfully!")

if __name__ == '__main__':
    main()
