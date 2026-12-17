#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: plot_phelelani_combination_performance.py
# Purpose: This script visualizes caller combinations performance metrics (Sensitivity,
#   Precision, and F2-Score) on a validation dataset, evaluating Union and Intersection
#   combination styles for combinations published by Phelelani.
# Scope: Visualization of published pipeline validation metrics.
# Inputs:
#   results_e2e_comparison/phelelani_caller_combinations_metrics.csv: CSV listing metrics
#     representing Sensitivity, Precision, and F-beta scores per caller combination.
# Outputs:
#   results_e2e_comparison/phelelani_caller_combinations_performance.png:
#     A 3-panel comparison bar chart detailing performance characteristics.
# Operational notes:
#   Supports quick validation comparisons.
# =============================================================================

"""Plot 3-panel Sensitivity, Precision, and F2-Score comparisons for published caller combinations."""

import os
import pandas as pd
# Select the headless Agg backend before importing pyplot so HPC compute nodes render cleanly.
import matplotlib
matplotlib.use('Agg') # Headless run
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# Configure publication-ready Seaborn theme and readable axis typography across all panels.
sns.set_theme(style="whitegrid")
plt.rcParams.update({
    'font.size': 11,
    'axes.labelsize': 13,
    'axes.titlesize': 14,
    'xtick.labelsize': 11,
    'ytick.labelsize': 11,
    'figure.titlesize': 16
})

def main():
    """
    Loads combination metrics from the validation run, formats metric columns,
    and plots bar charts comparing Union and Intersection performance metrics.
    """
    # Verify that the precomputed caller-combination metrics CSV exists before loading.
    csv_path = "results_e2e_comparison/phelelani_caller_combinations_metrics.csv"
    if not os.path.exists(csv_path):
        print(f"Error: CSV file not found at {csv_path}")
        return

    # Load benchmark metrics comparing Union and Intersection caller-combination rules.
    df = pd.read_csv(csv_path)
    
    # Convert sensitivity and precision proportions into 0-100 percentage scales for display.
    df["Sensitivity_Pct"] = df["Sensitivity"] * 100
    df["Precision_Pct"] = df["Precision"] * 100
    
    # Create 3 subplots corresponding to: Sensitivity, Precision, and F2-Score
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
    metrics = ["Sensitivity_Pct", "Precision_Pct", "F_beta"]
    ylabels = ["Sensitivity (%)", "Precision (%)", "F2-Score"]
    titles = ["A. Sensitivity (Recall)", "B. Precision (PPV)", "C. F2-Score"]
    
    # Establish a high-contrast colour scheme distinguishing Union vs Intersection logic.
    colors = {"Union": "#D56C5B", "Intersection": "#4682B4"}
    
    # Render grouped vertical bar charts for each metric panel with legible x-axis labels.
    for idx, metric in enumerate(metrics):
        ax = axes[idx]
        sns.barplot(
            x="Combination",
            y=metric,
            hue="Type",
            data=df,
            ax=ax,
            palette=colors,
            edgecolor="black",
            linewidth=1
        )
        # Apply consistent panel titles, bold axis labels, subtle dashed gridlines, and legend styling.
        ax.set_title(titles[idx], fontweight="bold", pad=12)
        ax.set_ylabel(ylabels[idx], fontweight="bold")
        ax.set_xlabel("Caller Combination", fontweight="bold")
        ax.tick_params(axis='x', rotation=10)
        ax.grid(True, linestyle="--", alpha=0.7)
        ax.legend(title="Combination Logic")
        
        # Annotate every bar edge with its exact formatted percentage or F2-Score value.
        for container in ax.containers:
            fmt = "%.3f" if metric == "F_beta" else "%.1f%%"
            ax.bar_label(container, fmt=fmt, label_type='edge', padding=3, fontsize=9, weight="semibold")
            
    # Finalise subplot spacing and export a 300-DPI PNG artefact for report inclusion.
    plt.tight_layout()
    output_png = "results_e2e_comparison/phelelani_caller_combinations_performance.png"
    plt.savefig(output_png, dpi=300)
    print(f"Generated plot: {output_png}")

if __name__ == "__main__":
    main()
