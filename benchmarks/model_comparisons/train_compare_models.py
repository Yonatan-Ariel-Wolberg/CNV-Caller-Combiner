#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: train_compare_models.py
# Purpose: Trains and compares 5 machine learning classification models
#   (CatBoost, LightGBM, XGBoost, HistGradientBoosting, Random Forest)
#   to distinguish true-positive CNV calls from false-positive noise.
# Author/Context: Part of the CNV-Caller-Combiner pipeline.
# Inputs:
#   - --features-dir: Directory containing per-sample feature TSVs from EXTRACT_FEATURES
#   - --truth-bed: Sanger truthset BED file (CHR, START, STOP, CNV_TYPE, SAMPLE_ID)
#   - --map-file: Sample ID mapping file
# Outputs:
#   - Comparative ROC & PR curves plot: comparative_performance_curves.png
#   - Performance report markdown file: ml_performance_comparison_report.md
#   - SHAP summary beeswarm plot: shap_summary_beeswarm.png
# Dependencies: XGBoost, LightGBM, CatBoost, Scikit-learn, Pandas, Numpy, Matplotlib, SHAP
# =============================================================================

"""
train_compare_models.py

This script processes feature matrices of candidate CNV calls, maps them to a
ground-truth dataset, runs a GroupKFold cross-validation to prevent data leakage,
evaluates performance using bootstrap resampling (for confidence intervals),
and saves model comparison artifacts (plots, reports, and feature importance).
"""

import os
import sys
import glob
import math
import argparse
import logging
import warnings
# Configure headless Agg backend before importing pyplot so HPC nodes without X11 render plots cleanly.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from sklearn.model_selection import GroupKFold
from sklearn.metrics import (
    average_precision_score,
    precision_recall_curve,
    roc_curve,
    auc,
    fbeta_score,
    matthews_corrcoef,
    confusion_matrix,
)
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from xgboost import XGBClassifier
from lightgbm import LGBMClassifier
from catboost import CatBoostClassifier
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier


# Suppress noisy library deprecation warnings and configure timestamped INFO logging.
warnings.filterwarnings('ignore')
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

def parse_args():
    """
    Parses command-line arguments.

    Returns:
        argparse.Namespace: Object containing the parsed arguments:
            - features_dir (str): Directory containing per-sample feature TSVs.
            - truth_bed (str): Path to Sanger truthset BED file.
            - map_file (str): Path to Sample ID map file.
            - output_dir (str): Directory to save plots and reports.
            - n_bootstraps (int): Number of bootstrap iterations.
    """
    # Define required input/output paths and bootstrap resample count for 95% confidence intervals.
    parser = argparse.ArgumentParser(description="Compare 5 ML models for CNV classification.")
    parser.add_argument('--features-dir', required=True,
                        help="Directory containing per-sample feature TSVs (from EXTRACT_FEATURES).")
    parser.add_argument('--truth-bed', required=True,
                        help="Path to Sanger truthset BED file.")
    parser.add_argument('--map-file', required=True,
                        help="Path to Sample ID map file.")
    parser.add_argument('--output-dir', required=True,
                        help="Directory to save plots and reports.")
    parser.add_argument('--n-bootstraps', type=int, default=1000,
                        help="Number of bootstrap resamples for confidence intervals.")
    return parser.parse_args()

def load_map_file(map_file):
    """
    Loads the mapping sample identifiers.

    Args:
        map_file (str): Path to the space-separated mapping file.

    Returns:
        dict: A dictionary mapping raw sample IDs (keys) to canonical sample IDs (values).
    """
    # Read two-column raw-to-canonical sample ID pairs, ignoring malformed or blank lines.
    id_map = {}
    with open(map_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                id_map[parts[0]] = parts[1]
    return id_map

def load_truth_bed(truth_file):
    """
    Loads and normalizes the ground truth CNV BED file.

    Expects a tab-separated file with at least 5 columns representing:
    chromosome, start coordinate, end coordinate, CNV type, and sample ID.

    Args:
        truth_file (str): Path to the truth BED file.

    Returns:
        pd.DataFrame: Cleaned dataframe with columns:
            ['chr', 'start', 'end', 'cnv_type', 'sample'].
    """
    # Preserve literal 'NA' tokens with keep_default_na=False and pad short BEDs to five columns.
    df = pd.read_csv(truth_file, sep='\t', header=None, comment='#', keep_default_na=False)
    if df.shape[1] < 5:
        for col_idx in range(df.shape[1], 5):
            df[col_idx] = ""
    df = df.iloc[:, [0, 1, 2, 3, 4]]
    df.columns = ['chr', 'start', 'end', 'cnv_type', 'sample']
    # Coerce genomic coordinates to integers, dropping any header or non-numeric rows cleanly.
    df['start'] = pd.to_numeric(df['start'], errors='coerce')
    df['end'] = pd.to_numeric(df['end'], errors='coerce')
    df = df.dropna(subset=['start', 'end'])
    df['start'] = df['start'].astype(int)
    df['end'] = df['end'].astype(int)
    # Normalise chromosome labels and trim surrounding whitespace from sample identifiers.
    df['chr'] = df['chr'].astype(str)
    df['sample'] = df['sample'].astype(str).str.strip()
    return df

def _norm_chrom(chrom):
    """Strip any leading 'chr' prefix from a chromosome name for uniform cross-file matching."""
    # Remove case-insensitive UCSC 'chr' prefixes so Ensembl and UCSC contigs align directly.
    c = str(chrom).strip()
    if c.lower().startswith('chr'):
        c = c[3:]
    return c


def _norm_cnv_type(sv_type):
    """Normalise numeric, symbolic, or text CNV polarity labels into canonical DEL, DUP, or CNV."""
    # Strip symbolic angle brackets and uppercase so '<DEL>', 'loss', and '0' map consistently.
    s = str(sv_type or '').strip().upper().replace('<', '').replace('>', '')
    if 'DEL' in s or s in ('LOSS', '0', '0.0', 'DELETION'):
        return 'DEL'
    if 'DUP' in s or s in ('GAIN', '1', '1.0', 'DUPLICATION'):
        return 'DUP'
    return 'CNV'


def map_calls_to_truth(calls_df, truth_df, id_map, is_one_based=True):
    """
    Maps candidate CNV calls to ground-truth intervals with strict polarity
    concordance (DEL<->DEL, DUP<->DUP) and exact 1-based VCF -> 0-based BED
    coordinate alignment (start0 = max(0, start - 1) when is_one_based=True).
    """
    labels = []

    # Pre-group truth by (canonical_sample, norm_chrom, norm_type) for O(1) lookups
    truth_lookup = {}
    for _, t_row in truth_df.iterrows():
        t_sample = id_map.get(str(t_row['sample']).strip(), str(t_row['sample']).strip())
        t_chrom = _norm_chrom(t_row['chr'])
        t_type = _norm_cnv_type(t_row['cnv_type'])
        truth_lookup.setdefault((t_sample, t_chrom, t_type), []).append((int(t_row['start']), int(t_row['end'])))

    # Detect whether the candidate feature table carries explicit CNV polarity labels.
    has_type_col = 'cnv_type' in calls_df.columns
    for _, row in calls_df.iterrows():
        # Translate raw accession to canonical sample ID and align 1-based VCF start to 0-based BED.
        raw_sample_id = str(row['sample_id']).strip()
        canonical_id = id_map.get(raw_sample_id, raw_sample_id)
        chrom = _norm_chrom(row['chrom'])
        start0 = max(0, int(row['start']) - 1) if is_one_based else int(row['start'])
        end0 = int(row['end'])
        call_type = _norm_cnv_type(row['cnv_type']) if has_type_col else 'CNV'

        # Enforce strict DEL-to-DEL and DUP-to-DUP concordance while allowing generic 'CNV' truth records.
        candidate_truths = []
        if call_type in ('DEL', 'DUP'):
            candidate_truths.extend(truth_lookup.get((canonical_id, chrom, call_type), []))
            candidate_truths.extend(truth_lookup.get((canonical_id, chrom, 'CNV'), []))
        else:
            for tk in ('DEL', 'DUP', 'CNV'):
                candidate_truths.extend(truth_lookup.get((canonical_id, chrom, tk), []))

        # Mark the candidate call as a true positive if any polarity-matched truth interval overlaps it.
        is_tp = 0
        for t_start, t_end in candidate_truths:
            if t_start < end0 and t_end > start0:
                is_tp = 1
                break
        labels.append(is_tp)

    return labels


def compute_bootstrap_metrics(y_true, y_pred, y_prob, groups=None, n_bootstraps=1000, seed=42):
    """
    Computes classification performance metrics alongside 95% confidence intervals
    using stratified sample-clustered block bootstrap (when `groups` is provided)
    and exact step-function PR-AUC (`average_precision_score`).
    """
    # Convert input vectors to typed NumPy arrays and initialise a seeded deterministic RNG.
    y_true = np.asarray(y_true, dtype=int)
    y_pred = np.asarray(y_pred, dtype=int)
    y_prob = np.asarray(y_prob, dtype=float)
    rng = np.random.default_rng(seed)

    # Pre-allocate per-bootstrap metric accumulators across discrimination and clinical utility measures.
    metrics = {m: [] for m in ['sens', 'spec', 'prec', 'f2', 'f0.5', 'mcc', 'auc_roc', 'auc_pr']}

    # Partition sample clusters into truth-carrying vs negative-only strata for stratified block resampling.
    if groups is not None:
        g_arr = np.asarray(groups, dtype=str)
        uniq_groups = np.unique(g_arr)
        grp_to_idx = {g: np.where(g_arr == g)[0] for g in uniq_groups}
        pos_groups = np.array([g for g in uniq_groups if np.any(y_true[grp_to_idx[g]] == 1)])
        neg_groups = np.array([g for g in uniq_groups if not np.any(y_true[grp_to_idx[g]] == 1)])
    else:
        uniq_groups = None
        grp_to_idx = None
        pos_groups = None
        neg_groups = None

    # Execute bootstrap resamples at the sample-cluster level to respect intra-patient call correlation.
    for _ in range(n_bootstraps):
        if uniq_groups is not None and len(uniq_groups) >= 2:
            # Draw with replacement separately from positive and negative patient strata to avoid degenerate replicates.
            sampled = []
            if len(pos_groups) > 0:
                sampled.extend(rng.choice(pos_groups, size=len(pos_groups), replace=True))
            if len(neg_groups) > 0:
                sampled.extend(rng.choice(neg_groups, size=len(neg_groups), replace=True))
            idx = np.concatenate([grp_to_idx[g] for g in sampled])
        else:
            # Fall back to call-level resampling only when grouping metadata are unavailable.
            idx = rng.integers(0, len(y_true), size=len(y_true))

        y_t_b, y_pred_b, y_prob_b = y_true[idx], y_pred[idx], y_prob[idx]

        # Extract the 2x2 confusion matrix with fixed [0, 1] label ordering to guard single-class replicates.
        cm = confusion_matrix(y_t_b, y_pred_b, labels=[0, 1])
        tn, fp, fn, tp = cm.ravel()

        # Compute thresholded classification metrics with zero-denominator protection.
        sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        f2 = fbeta_score(y_t_b, y_pred_b, beta=2, zero_division=0)
        f0_5 = fbeta_score(y_t_b, y_pred_b, beta=0.5, zero_division=0)
        mcc = matthews_corrcoef(y_t_b, y_pred_b)

        # ROC AUC & exact step-function PR-AUC (Davis & Goadrich 2006)
        if len(np.unique(y_t_b)) > 1:
            fpr, tpr, _ = roc_curve(y_t_b, y_prob_b)
            auc_roc = float(auc(fpr, tpr))
            auc_pr = float(average_precision_score(y_t_b, y_prob_b))
        else:
            # Assign chance-level defaults when a bootstrap draw contains only one outcome class.
            auc_roc = 0.5
            auc_pr = 0.0

        # Record replicate estimates for subsequent percentile confidence-interval aggregation.
        metrics['sens'].append(sens)
        metrics['spec'].append(spec)
        metrics['prec'].append(prec)
        metrics['f2'].append(f2)
        metrics['f0.5'].append(f0_5)
        metrics['mcc'].append(mcc)
        metrics['auc_roc'].append(auc_roc)
        metrics['auc_pr'].append(auc_pr)

    # Summarise each metric by its bootstrap mean and 2.5th-97.5th percentile 95% confidence interval.
    summary = {}
    for k, v in metrics.items():
        summary[k] = {
            'mean': float(np.mean(v)),
            'ci_lower': float(np.percentile(v, 2.5)),
            'ci_upper': float(np.percentile(v, 97.5)),
        }
    return summary


# Shared leakage/metadata/dead-DRAGEN/duplicate-alias quarantine aligned with audit_and_retrain_ch5_catboost.py
QUARANTINED_EXCLUDE_COLS = {
    'sample_id', 'raw_sample_id', 'family_id', 'population',
    'chrom', 'start', 'end', 'cnv_type', 'cnv_type_norm',
    'label', 'truth_label', 'chrom_encoded',
    'is_precise', 'is_sv_refined',
    'strvctvre_score', 'strvctvre', 'phen2gene_score', 'biological_priority_score',
    'is_dragen', 'qual_norm_dragen',
    # Exact |r|=1.0 duplicate aliases
    'is_gcnv', 'depth_ratio', 'log2_ratio', 'cnvkit_log2',
    'number_of_callers', 'bin_weight', 'mean_qual_norm_supported',
}


def build_fold_classifiers(fold_scale_pos_weight):
    """Instantiate fresh leak-free classifiers strictly inside a training fold."""
    # Wrap Random Forest in a Pipeline so mean imputation is fitted strictly on training folds.
    # Boosted-tree estimators handle missing values natively and receive fold-internal class weights.
    return {
        'Random Forest': Pipeline([
            ('imputer', SimpleImputer(strategy='mean')),
            ('clf', RandomForestClassifier(
                n_estimators=200, max_depth=10, class_weight='balanced', random_state=42
            )),
        ]),
        'HistGradientBoosting': HistGradientBoostingClassifier(
            max_iter=150, max_leaf_nodes=31, class_weight='balanced', random_state=42
        ),
        'XGBoost': XGBClassifier(
            n_estimators=150, max_depth=6, scale_pos_weight=fold_scale_pos_weight, random_state=42
        ),
        'LightGBM': LGBMClassifier(
            n_estimators=150, max_depth=6, scale_pos_weight=fold_scale_pos_weight, random_state=42, verbose=-1
        ),
        'CatBoost': CatBoostClassifier(
            iterations=150, depth=6, scale_pos_weight=fold_scale_pos_weight, random_state=42, verbose=0
        ),
    }

def main():
    """
    Main orchestration function:
      1. Parses inputs and sets up output directories.
      2. Loads features from TSV and ground truth targets from BED.
      3. Performs out-of-fold cross validation.
      4. Resamples prediction vectors to compute 95% Confidence Intervals.
      5. Saves curves, Markdown reports, and evaluates SHAP feature importance.
    """
    # Parse CLI flags and ensure the target output directory exists before reading inputs.
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    
    # 1. Load sample ID mapping and Sanger truthset
    logging.info("Loading sample mapping and truthset...")
    id_map = load_map_file(args.map_file)
    truth_df = load_truth_bed(args.truth_bed)
    
    # 2. Gather and concatenate per-sample feature TSVs
    feature_files = glob.glob(os.path.join(args.features_dir, "**/*_features.tsv"), recursive=True)
    if not feature_files:
        logging.error(f"No feature files found in {args.features_dir}!")
        sys.exit(1)
        
    # Load each non-empty per-sample feature table into memory before vertical concatenation.
    logging.info(f"Found {len(feature_files)} feature files. Concatenating and mapping truth labels...")
    dfs = []
    for f in feature_files:
        temp_df = pd.read_csv(f, sep='\t')
        if not temp_df.empty:
            dfs.append(temp_df)
            
    # Abort early if every discovered feature file contains only headers.
    if not dfs:
        logging.error("All feature files are empty!")
        sys.exit(1)
        
    master_df = pd.concat(dfs, ignore_index=True)
    
    # 3. Extract ground truth binary labels (True Positive = 1, False Positive = 0)
    master_df['label'] = map_calls_to_truth(master_df, truth_df, id_map)
    
    # Report class imbalance to stdout/logs
    class_counts = master_df['label'].value_counts()
    pos_count = class_counts.get(1, 0)
    neg_count = class_counts.get(0, 0)
    logging.info(f"Dataset summary: {len(master_df)} calls. Class 1 (TP)={pos_count}, Class 0 (FP)={neg_count}")
    
    # Guard against unlabelled or mismatched cohorts where zero true positives align to truth.
    if pos_count == 0:
        logging.error("No True Positive calls found in the dataset! Model training cannot proceed.")
        sys.exit(1)
        
    # Select strictly non-quarantined numeric features (zero leakage / zero dead DRAGEN / zero duplicate aliases)
    features_list = [
        c for c in master_df.columns
        if c not in QUARANTINED_EXCLUDE_COLS and pd.api.types.is_numeric_dtype(master_df[c])
    ]
    logging.info(f"Training on {len(features_list)} leak-free numeric features: {features_list}")

    # Cast feature matrix to float32 and extract integer labels plus patient-level grouping keys.
    X = master_df[features_list].astype(np.float32)
    y = master_df['label'].values.astype(int)
    groups = master_df['sample_id'].astype(str).values

    # Fix canonical model evaluation order across CV, plotting, and Markdown reporting.
    model_names = ['Random Forest', 'HistGradientBoosting', 'XGBoost', 'LightGBM', 'CatBoost']

    # Initialize arrays to hold out-of-fold validation predictions
    oof_probs = {model_name: np.zeros(len(y), dtype=float) for model_name in model_names}
    oof_preds = {model_name: np.zeros(len(y), dtype=int) for model_name in model_names}

    # 5. Execute 5-fold GroupKFold Cross-Validation with strictly fold-internal
    #    imputation (Pipeline) and fold-internal scale_pos_weight (zero validation leakage)
    logging.info("Running 5-fold GroupKFold Cross Validation (fold-internal imputer & class weighting)...")
    n_splits = min(5, len(np.unique(groups)))
    gkf = GroupKFold(n_splits=n_splits)

    for fold, (train_idx, val_idx) in enumerate(gkf.split(X, y, groups=groups)):
        # Slice strictly disjoint patient training and validation splits for the current fold.
        logging.info(f"Fold {fold + 1}/{n_splits}...")
        X_train, X_val = X.iloc[train_idx], X.iloc[val_idx]
        y_train, y_val = y[train_idx], y[val_idx]

        # Derive class imbalance ratio strictly from training-fold labels to avoid validation leakage.
        fold_pos = int((y_train == 1).sum())
        fold_neg = int((y_train == 0).sum())
        fold_spw = float(fold_neg) / float(fold_pos) if fold_pos > 0 else 1.0
        fold_classifiers = build_fold_classifiers(fold_spw)

        # Fit every candidate model on the training fold and store held-out validation predictions.
        for name, clf in fold_classifiers.items():
            clf.fit(X_train, y_train)
            oof_probs[name][val_idx] = clf.predict_proba(X_val)[:, 1]
            oof_preds[name][val_idx] = clf.predict(X_val)

    # 6. Compute stratified sample-clustered block bootstrap validation metrics
    logging.info("Computing sample-clustered bootstrap validation metrics with 95% CIs...")
    model_metrics = {}
    for name in model_names:
        model_metrics[name] = compute_bootstrap_metrics(
            y, oof_preds[name], oof_probs[name], groups=groups, n_bootstraps=args.n_bootstraps
        )

    # Evaluate baseline heuristic: Concordance >= 2
    if 'concordance' in features_list:
        logging.info("Evaluating baseline model (concordance >= 2)...")
        # Scale caller concordance counts onto [0, 1] to plot comparable ROC/PR curves.
        baseline_pred = (X['concordance'] >= 2.0).astype(int).values
        baseline_prob = X['concordance'].values / float(max(1.0, X['concordance'].max()))
        model_metrics['Baseline (Concordance >= 2)'] = compute_bootstrap_metrics(
            y, baseline_pred, baseline_prob, groups=groups, n_bootstraps=args.n_bootstraps
        )
        
    # 7. Generate comparative ROC & Precision-Recall curves
    logging.info("Generating comparative ROC and Precision-Recall plots...")
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    
    # Assign distinct, colour-coded lines to each model and the concordance baseline.
    colors = {
        'Random Forest': '#4a86e8',
        'HistGradientBoosting': '#8e7cc3',
        'XGBoost': '#e06666',
        'LightGBM': '#ffd966',
        'CatBoost': '#93c47d',
        'Baseline (Concordance >= 2)': '#999999'
    }
    
    # Render ROC curves
    ax_roc = axes[0]
    for name in model_metrics:
        if name in colors:
            prob = oof_probs[name] if name != 'Baseline (Concordance >= 2)' else baseline_prob
            fpr, tpr, _ = roc_curve(y, prob)
            roc_auc = auc(fpr, tpr)
            ax_roc.plot(fpr, tpr, label=f"{name} (AUC = {roc_auc:.3f})", color=colors[name], lw=2)
    # Add diagonal chance reference line and format ROC panel axes.
    ax_roc.plot([0, 1], [0, 1], 'k--', lw=1.5)
    ax_roc.set_xlim([0.0, 1.0])
    ax_roc.set_ylim([0.0, 1.05])
    ax_roc.set_xlabel('False Positive Rate')
    ax_roc.set_ylabel('True Positive Rate')
    ax_roc.set_title('ROC Curves')
    ax_roc.legend(loc="lower right")
    
    # Render Precision-Recall curves using exact step-function Average Precision (Davis & Goadrich 2006)
    ax_pr = axes[1]
    for name in model_metrics:
        if name in colors:
            prob = oof_probs[name] if name != 'Baseline (Concordance >= 2)' else baseline_prob
            p, r, _ = precision_recall_curve(y, prob)
            pr_auc = average_precision_score(y, prob)
            ax_pr.step(r, p, where='post', label=f"{name} (AP = {pr_auc:.3f})", color=colors[name], lw=2)
    # Apply matching axis bounds and titles to the Precision-Recall panel.
    ax_pr.set_xlim([0.0, 1.0])
    ax_pr.set_ylim([0.0, 1.05])
    ax_pr.set_xlabel('Recall')
    ax_pr.set_ylabel('Precision')
    ax_pr.set_title('Precision-Recall Curves')
    ax_pr.legend(loc="lower left")
    
    # Export the side-by-side validation curves figure and release matplotlib memory.
    plt.tight_layout()
    plt.savefig(os.path.join(args.output_dir, 'comparative_performance_curves.png'), dpi=150)
    plt.close()
    
    # 8. Compile and save Markdown performance report
    report_path = os.path.join(args.output_dir, 'ml_performance_comparison_report.md')
    logging.info(f"Writing performance comparison report to {report_path}...")
    with open(report_path, 'w') as fh:
        # Write report overview and Markdown summary table header.
        fh.write("# Comparative Machine Learning CNV Classifier Report\n\n")
        fh.write("This report presents the cross-validation performance metrics of five machine learning classifiers compared to standard concordance-based filtering, evaluated using 95% Confidence Intervals derived from stratified sample-clustered block bootstrap resampling.\n\n")
        
        fh.write("## 1. Metrics Comparison Table\n\n")
        fh.write("| Model | Sensitivity (%) | Precision (%) | Specificity (%) | F2-Score | MCC | PR-AUC (AP) |\n")
        fh.write("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |\n")
        
        # Format each classifier's bootstrap mean and 95% CI bounds into a table row.
        for name, metrics in model_metrics.items():
            fh.write(f"| **{name}** | "
                     f"{metrics['sens']['mean']*100:.2f} ({metrics['sens']['ci_lower']*100:.1f} - {metrics['sens']['ci_upper']*100:.1f}) | "
                     f"{metrics['prec']['mean']*100:.2f} ({metrics['prec']['ci_lower']*100:.1f} - {metrics['prec']['ci_upper']*100:.1f}) | "
                     f"{metrics['spec']['mean']*100:.2f} ({metrics['spec']['ci_lower']*100:.1f} - {metrics['spec']['ci_upper']*100:.1f}) | "
                     f"{metrics['f2']['mean']:.4f} ({metrics['f2']['ci_lower']:.3f} - {metrics['f2']['ci_upper']:.3f}) | "
                     f"{metrics['mcc']['mean']:.4f} ({metrics['mcc']['ci_lower']:.3f} - {metrics['mcc']['ci_upper']:.3f}) | "
                     f"{metrics['auc_pr']['mean']:.4f} ({metrics['auc_pr']['ci_lower']:.3f} - {metrics['auc_pr']['ci_upper']:.3f}) |\n")
                     
        # Embed the saved comparative ROC/PR PNG figure at the bottom of the Markdown report.
        fh.write("\n\n## 2. ROC & PR Curves Plot\n")
        fh.write("The comparative validation curves are plotted below:\n\n")
        fh.write("![Comparative Curves](comparative_performance_curves.png)\n")
        
    # 9. Retrain the overall best model (maximizing MCC) on the full dataset & run SHAP explanation
    best_model_name = max(
        model_names,
        key=lambda name: model_metrics[name]['mcc']['mean']
    )
    logging.info(f"Best model identified based on MCC: {best_model_name}")

    # Fit the winning architecture on the complete dataset using the global negative-to-positive ratio.
    full_spw = float(neg_count) / float(pos_count) if pos_count > 0 else 1.0
    best_clf = build_fold_classifiers(full_spw)[best_model_name]
    best_clf.fit(X, y)
    # Unpack the Random Forest pipeline so TreeExplainer inspects the underlying forest on imputed features.
    if best_model_name == 'Random Forest':
        X_shap = pd.DataFrame(best_clf.named_steps['imputer'].transform(X), columns=features_list)
        explainer = shap.TreeExplainer(best_clf.named_steps['clf'])
        shap_values = explainer(X_shap)
    else:
        X_shap = X
        explainer = shap.TreeExplainer(best_clf)
        shap_values = explainer(X_shap)
        
    # Plot SHAP summary beeswarm plot for features importance
    logging.info("Generating SHAP feature importance beeswarm plot...")
    plt.figure(figsize=(10, 8))
    shap.summary_plot(shap_values, X_shap, show=False)
    plt.title(f"Global Feature Importance (SHAP) - {best_model_name}")
    plt.tight_layout()
    plt.savefig(os.path.join(args.output_dir, 'shap_summary_beeswarm.png'), dpi=150)
    plt.close()
    
    logging.info("ML comparison execution completed successfully!")

if __name__ == '__main__':
    main()

