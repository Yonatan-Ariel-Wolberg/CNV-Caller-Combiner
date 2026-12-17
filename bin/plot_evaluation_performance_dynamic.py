#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: plot_evaluation_performance_dynamic.py
# Purpose: This script scans a target directory containing workflow-specific folders
#   (e.g., Control/ and Mosdepth/), dynamically parses text evaluation report files
#   using regular expressions, compiles metrics across ACMG priority groups, and
#   generates a comparative 3-panel bar chart.
# Scope: Dynamic evaluation report parsing and comparative visualization.
# Inputs:
#   --input-dir: Directory containing subdirectories (workflow runs) with text reports.
#   --output-png: Output image file path for the comparative bar plot.
# Outputs:
#   --output-png: A 3-panel PNG plot (Sensitivity, Precision, and MCC).
# Operational notes:
#   Gracefully handles missing directories or reports by producing a warning placeholder image.
# =============================================================================
"""Dynamic ACMG evaluation report parser and 3-panel comparative bar-chart generator."""

import os
import argparse
import re
import pandas as pd
import matplotlib
# Select the non-interactive Agg backend so plotting succeeds on headless HPC compute nodes.
matplotlib.use('Agg') # Headless run
import matplotlib.pyplot as plt

def parse_args():
    """
    Parses command-line arguments.
    
    Returns:
        argparse.Namespace: Object containing the parsed arguments.
    """
    # Define required input directory and output image arguments for CLI invocation.
    parser = argparse.ArgumentParser(description="Parse performance reports dynamically and plot comparison.")
    parser.add_argument('--input-dir', required=True, help="Directory containing subdirectories (e.g. Control/ and Mosdepth/) with report files.")
    parser.add_argument('--output-png', required=True, help="Path to write the comparison plot.")
    return parser.parse_args()

def parse_report(report_path):
    """
    Parses a single performance report text file using regex to extract Sensitivity (Recall),
    Precision, Matthews Correlation Coefficient (MCC), F_beta, FPR, and FNR strictly on decimal scale 0 to 1.
    
    Args:
        report_path (str): Absolute or relative path to the report text file.
        
    Returns:
        dict: Extracted metrics keys paired with float values on scale 0 to 1.
    """
    # Accumulate parsed numeric metrics keyed by display label for downstream plotting.
    metrics = {}
    with open(report_path, 'r') as f:
        content = f.read()
        
        # Regular expressions to locate metric patterns in text report lines
        sens_match = re.search(r'Sensitivity(?:\s*\(Recall\))?\s*:\s*([0-9\.]+)', content)
        prec_match = re.search(r'Precision(?:\s*\(PPV\))?\s*:\s*([0-9\.]+)', content)
        mcc_match = re.search(r'Matthews(?:\s*Corr\s*Coeff|\s*Correlation\s*Coefficient)?\s*:\s*([\-\+0-9\.]+)', content)
        f2_match = re.search(r'F_beta(?:\s*\(beta=2\))?\s*:\s*([0-9\.]+)', content)
        fpr_match = re.search(r'False\s*Positive\s*Rate\s*:\s*([0-9\.]+)', content)
        fnr_match = re.search(r'False\s*Negative\s*Rate\s*:\s*([0-9\.]+)', content)
        
        # Populate only the metrics present in the report so partial files remain plot-safe.
        if sens_match:
            metrics['Sensitivity (Recall)'] = float(sens_match.group(1))
        if prec_match:
            metrics['Precision (PPV)'] = float(prec_match.group(1))
        if mcc_match:
            metrics['MCC'] = float(mcc_match.group(1))
        if f2_match:
            metrics['F2 Score'] = float(f2_match.group(1))
        if fpr_match:
            metrics['False Positive Rate'] = float(fpr_match.group(1))
        if fnr_match:
            metrics['False Negative Rate'] = float(fnr_match.group(1))
            
    return metrics

def main():
    """Scan workflow report folders, collate ACMG metrics, and render the 3-panel comparison plot."""
    # Parse CLI arguments and initialise the tidy record list across workflows and ACMG tiers.
    args = parse_args()
    data = []
    
    # 1. Validation of the base report directory
    if not os.path.exists(args.input_dir):
        print(f"Error: Input directory {args.input_dir} does not exist.")
        return
        
    # Walk workflow subfolders deterministically (e.g. Control, Mosdepth)
    for sub in sorted(os.listdir(args.input_dir)):
        # Skip non-directory entries at the top level of the report root.
        sub_path = os.path.join(args.input_dir, sub)
        if not os.path.isdir(sub_path):
            continue

        workflow = sub
        # Find ACMG performance reports in folder
        for fname in sorted(os.listdir(sub_path)):
            if fname.endswith('_performance_report.txt'):
                # Extract the ACMG stratum token from standard pipeline report filenames.
                match = re.search(r'ACMG_?([a-zA-Z0-9_]+)_performance_report\.txt', fname)
                if not match:
                    continue
                # Normalize clinical classification tags cleanly (e.g. ACMG_4_5 -> 'ACMG 4_5')
                raw_cls = match.group(1).strip('_')
                if raw_cls in ('4_5', '4 5'):
                    acmg_display = 'ACMG 4_5'
                else:
                    acmg_display = f"ACMG {raw_cls.replace('_', ' ').strip()}"

                # Parse all decimal metrics from the report and expand into long-form rows.
                report_path = os.path.join(sub_path, fname)
                metrics = parse_report(report_path)

                for metric_name, val in metrics.items():
                    data.append({
                        "Workflow": workflow,
                        "ACMG": acmg_display,
                        "Metric": metric_name,
                        "Value": val
                    })

    # Handle empty/missing data scenario by creating an elegant placeholder plot
    if not data:
        print("No evaluation report files found or successfully parsed. Generating blank comparison plot.")
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, "No variants called or evaluated\nin the current run context.",
                ha='center', va='center', fontsize=14, weight='bold', color='gray')
        ax.set_axis_off()
        # Ensure the parent directory exists before saving the fallback figure.
        os.makedirs(os.path.dirname(os.path.abspath(args.output_png)), exist_ok=True)
        plt.savefig(args.output_png, dpi=300)
        plt.close(fig)
        return

    # Assemble a tidy DataFrame and harmonise whitespace inside ACMG tier labels.
    df = pd.DataFrame(data)
    df['ACMG'] = df['ACMG'].str.replace(r'\s+', ' ', regex=True).str.replace('4 5', '4_5', regex=False)

    # Enforce priority categorical ordering for all clinical classifications including ACMG 2 (AUD-088)
    acmg_order = ['ACMG 4_5', 'ACMG 5', 'ACMG 4', 'ACMG 3', 'ACMG 2', 'ACMG 1', 'ACMG NA']
    present_unique = list(df['ACMG'].unique())
    present_order = [x for x in acmg_order if x in present_unique] + sorted(
        x for x in present_unique if x not in acmg_order
    )
    
    # Configure plotting parameters
    plt.style.use('ggplot')
    plt.rcParams.update({
        'font.size': 12,
        'axes.labelsize': 14,
        'axes.titlesize': 16,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'figure.titlesize': 18
    })
    
    # Create the three side-by-side subplots covering Recall, Precision, and MCC.
    fig, axes = plt.subplots(1, 3, figsize=(18, 6), sharex=False)
    metrics_list = ["Sensitivity (Recall)", "Precision (PPV)", "MCC"]
    titles = [
        "A. Sensitivity (Recall - Scale 0 to 1)", 
        "B. Precision (PPV - Scale 0 to 1)", 
        "C. Matthews Correlation Coefficient (MCC)"
    ]
    ylabels = ["Recall (Scale 0-1)", "Precision (Scale 0-1)", "MCC"]
    
    # Establish a color scheme matching default workflows or falling back dynamically
    workflows_present = df['Workflow'].unique()
    colors_default = ["#4682B4", "#D56C5B", "#2CA02C", "#9467BD", "#8C564B"]
    colors = {}
    # Assign deterministic brand colours to standard Control/Mosdepth runs and cycle for extras.
    for idx, wf in enumerate(workflows_present):
        if wf == "Control":
            colors[wf] = "#4682B4"
        elif wf == "Mosdepth":
            colors[wf] = "#D56C5B"
        else:
            colors[wf] = colors_default[idx % len(colors_default)]
            
    # Draw bars across panels
    for i, metric in enumerate(metrics_list):
        ax = axes[i]
        sub_df = df[df["Metric"] == metric]
        
        # Render an explicit 'No Data' panel notice if a metric was absent across all runs.
        if sub_df.empty:
            ax.text(0.5, 0.5, 'No Data', ha='center', va='center')
            ax.set_title(titles[i])
            continue
            
        # Pivot into ACMG rows by workflow columns and enforce clinical priority x-axis ordering.
        pivot_df = sub_df.pivot_table(
            index='ACMG', columns='Workflow', values='Value', aggfunc='mean'
        ).reindex(present_order)
        pivot_df.plot(
            kind='bar',
            ax=ax,
            color=[colors[col] for col in pivot_df.columns if col in colors],
            edgecolor="black",
            linewidth=1,
            rot=0
        )
        
        # Apply publication axis labels, bounded [0, 1.05] limits for proportions, and gridlines.
        ax.set_title(titles[i], fontweight="bold", pad=15)
        ax.set_xlabel("ACMG Clinical Prioritization Class", fontweight="bold", labelpad=10)
        ax.set_ylabel(ylabels[i], fontweight="bold", labelpad=10)
        if metric in ["Sensitivity (Recall)", "Precision (PPV)"]:
            ax.set_ylim([0.0, 1.05])
        ax.legend(title="Workflow", frameon=True, shadow=False)
        ax.grid(True, linestyle="--", alpha=0.7)
        
        # Label bars with exact values on scale 0 to 1
        for container in ax.containers:
            ax.bar_label(container, fmt="%.4f", label_type='edge', padding=4, fontsize=9, weight="semibold")
            
    # Finalise layout, create output directories if needed, and save a 300 DPI PNG artefact.
    plt.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(args.output_png)), exist_ok=True)
    plt.savefig(args.output_png, dpi=300)
    plt.close(fig)
    print(f"Successfully generated and saved comparison plot to: {args.output_png}")

# Execute CLI plotting routine when invoked directly.
if __name__ == '__main__':
    main()
