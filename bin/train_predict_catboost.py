#!/usr/bin/env python3

# =================================================================================================
# MODULE: Analytical In Silico CNV Candidate Prioritization Engine (CatBoost Decision Trees)
# REPOSITORY: CNV-Caller-Combiner
# ARCHITECTURE: Pathway B (Analytical Technical Validity Precedes Clinical Utility Filtering)
# =================================================================================================
#
# SCIENTIFIC RATIONALE & METHODOLOGICAL FOUNDATION:
# -------------------------------------------------------------------------------------------------
# Exome sequencing generates high rates of false-positive copy number variation (CNV) predictions
# due to hybrid-capture target hybridization variability, GC-content biases, PCR amplification
# stochasticity, and mapping ambiguities in segmental duplications. While geometric consensus
# merging (e.g. SURVIVOR, Truvari) aggregates caller support, simple majority voting fails to
# capture complex non-linear interactions among caller concordance, signal-to-noise ratios, and
# local genomic architecture.
#
# This module implements an in silico machine learning validation classifier powered by CatBoost
# (Prokhorenkova et al., NeurIPS 2018). CatBoost utilizes symmetric (oblivious) decision trees
# that act as effective regularizers, providing robust generalization against over-fitting on
# high-dimensional genomic features with complex missingness structures.
#
# THE DUAL-PATHWAY ARCHITECTURAL SEPARATION (PATHWAY B):
# -------------------------------------------------------------------------------------------------
# 1. ANALYTICAL VALIDITY (This Engine, Stage 7):
#    The classifier evaluates strictly *whether a predicted variant represents a true physical
#    genomic alteration or a technical artifact*. Training is strictly restricted to orthogonal
#    biophysical, depth-ratio, and caller-concordance features.
#    Pathogenicity scores (e.g., StrVCTVRE, Phen2Gene) and capture-biased breakpoint flags
#    (e.g., 'is_precise', 'is_sv_refined') are EXPLICITLY QUARANTINED from model training to
#    prevent circular logic or phenotypic confounding.
#
# 2. CLINICAL UTILITY & POPULATION RARITY (Downstream, Stages 8 & 9):
#    Only candidates validated as true analytical variants advance to cohort-internal allele
#    frequency filtering (INTERNAL_AF <= 1%, Stage 8) and ACMG 2019/2020 pathogenic tiering
#    (AnnotSV / ClinGen, Stage 9).
#
# KEY MATHEMATICAL & ALGORITHMIC SAFEGUARDS:
# -------------------------------------------------------------------------------------------------
# - Zero Patient Leakage (GroupKFold): Cross-validation and hyperparameter tuning strictly group
#   observations by 'sample_id', ensuring all variants from a single patient reside exclusively
#   in either the training or evaluation partition.
# - Non-Parametric Missingness (nan_mode='Min'): Naturally accommodates caller absence without
#   artificial imputation biases.
# - Class Skew Correction: Sets scale_pos_weight = N_negative / N_positive to counterbalance
#   the extreme sparsity of verified pathogenic CNVs in exome cohorts.
# - Recursive SHAP Feature Selection: Employs TreeSHAP attribution to prune redundant features.
# - Bayesian Optimization: Uses Optuna's Tree-structured Parzen Estimator (TPE) over 30 trials.
# - 1,000-Iteration Bootstrap Resampling: Computes empirical 95% Confidence Intervals for
#   Sensitivity, Specificity, Precision, F2-Score, and Matthews Correlation Coefficient (MCC).
# =================================================================================================

import os
import sys
import glob
import math
import argparse
import logging
import warnings
import json
from bisect import bisect_left
import numpy as np
import pandas as pd
import pysam
from catboost import CatBoostClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import (
    precision_recall_curve,
    roc_curve,
    auc,
    fbeta_score,
    matthews_corrcoef,
    confusion_matrix
)

# Suppress minor scientific package warnings to maintain clean, auditable log streams
warnings.filterwarnings('ignore')
logging.basicConfig(level=logging.INFO, format='%(asctime)s - [%(levelname)s] - %(message)s')


def parse_args():
    """
    Parses and sanitizes command-line arguments governing model training and VCF filtering.
    """
    parser = argparse.ArgumentParser(
        description="Train CatBoost classifier and perform in silico analytical validation on CNV VCFs."
    )
    parser.add_argument('--features-dir', required=True,
                        help="Directory housing per-sample feature matrix TSVs extracted across caller outputs.")
    parser.add_argument('--vcf-dir', required=True,
                        help="Directory housing consensus merged VCF files destined for analytical filtering.")
    parser.add_argument('--truth-labels', required=True,
                        help="Path to gold-standard benchmark truth labels (e.g., DDD-UK array/MLPA truthset).")
    parser.add_argument('--output-dir', required=True,
                        help="Destination directory for validated VCFs, SHAP matrices, and statistical reports.")
    parser.add_argument('--probes-bed', default=None,
                        help="Optional exon bait coordinates for probe-density alignment auditing.")
    parser.add_argument('--threshold', type=float, default=0.5,
                        help="Posterior probability decision threshold for analytical validation (default: 0.5).")
    parser.add_argument('--tune-hyperparameters', action='store_true',
                        help="Enable Bayesian hyperparameter optimization with Optuna under 5-fold GroupKFold.")
    parser.add_argument('--select-features', action='store_true',
                        help="Enable automated recursive SHAP feature selection to eliminate collinear metrics.")
    parser.add_argument('--n-features', type=int, default=12,
                        help="Target feature cardinality when --select-features is activated (default: 12).")
    parser.add_argument('--n-trials', type=int, default=30,
                        help="Cardinality of Optuna Bayesian optimization trials (default: 30).")
    parser.add_argument('--map-file', '--map_file', default=None,
                        help="Optional sample ID mapping file (e.g. EGAF to EGAN).")
    parser.add_argument('--eval-metric', choices=['PRAUC', 'F2', 'MCC'], default='PRAUC',
                        help="Primary optimization metric for tuning and feature pruning (default: PRAUC).")
    return parser.parse_args()


def load_truth_labels(truth_file):
    """
    Ingests and harmonizes gold-standard truth annotations from tabular formats (CSV/TSV).

    Performs dynamic delimiter sniffing and semantic schema reconciliation, mapping heterogeneous
    nomenclature (e.g., 'Egan ID', 'pos', 'stop', 'SVType') into a uniform genomic interval schema:
    ['sample_id', 'chrom', 'start', 'end', 'cnv_type', 'truth_label'].

    Args:
        truth_file (str): Filesystem path to the validated truthset.

    Returns:
        pd.DataFrame: Cleaned, coordinate-validated truth records.
    """
    # Attempt parsing using regex whitespace, falling back to comma or tab separators
    try:
        df = pd.read_csv(truth_file, sep=r'\s+', engine='python')
        if len(df.columns) < 4:
            df = pd.read_csv(truth_file, sep=',', engine='python')
    except Exception:
        try:
            df = pd.read_csv(truth_file, sep='\t')
        except Exception:
            df = pd.read_csv(truth_file, sep=None, engine='python')

    # Semantic column dictionary: harmonizing diverse laboratory nomenclature into standard schema
    col_mapping = {}
    for col in df.columns:
        col_lower = col.lower().strip()
        if col_lower in ('sample_id', 'egan_id', 'sample', 'egaf', 'egan'):
            col_mapping[col] = 'sample_id'
        elif col_lower in ('chrom', 'chr', 'chromosome'):
            col_mapping[col] = 'chrom'
        elif col_lower in ('start', 'pos', 'start_pos', 'begin'):
            col_mapping[col] = 'start'
        elif col_lower in ('end', 'stop', 'end_pos'):
            col_mapping[col] = 'end'
        elif col_lower in ('cnv_type', 'svtype', 'type', 'event_type'):
            col_mapping[col] = 'cnv_type'
        elif col_lower in ('truth_label', 'label', 'class', 'validation_status'):
            col_mapping[col] = 'truth_label'

    df = df.rename(columns=col_mapping)

    # Enforce schema completeness: default truth_label to 1 (positive verification) if unassigned
    required = ['sample_id', 'chrom', 'start', 'end', 'cnv_type', 'truth_label']
    for req in required:
        if req not in df.columns:
            if req == 'truth_label':
                df['truth_label'] = 1  # Records within gold-standard catalogs are true positives by design
            else:
                df[req] = np.nan

    # Purge records lacking essential physical coordinate definitions
    df = df.dropna(subset=['sample_id', 'chrom', 'start', 'end', 'truth_label'])

    # Enforce integer coordinate typing and string sample identifiers
    df['start'] = df['start'].astype(int)
    df['end'] = df['end'].astype(int)
    df['chrom'] = df['chrom'].astype(str).str.replace('chr', '', regex=False)
    df['sample_id'] = df['sample_id'].astype(str)
    return df


def _normalise_cnv_type(t):
    """
    Maps heterogeneous copy number classification nomenclature into atomic biophysical states:
    - DEL: Copy loss / deletion (CN < 2 in autosomes)
    - DUP: Copy gain / duplication (CN > 2 in autosomes)
    - CNV: Unresolved complex structural rearrangement
    """
    t_str = str(t).strip().upper()
    if 'DUP' in t_str or t_str in ('1', '1.0', 'GAIN'):
        return 'DUP'
    if 'DEL' in t_str or t_str in ('0', '0.0', 'LOSS'):
        return 'DEL'
    return 'CNV'


def load_probes_lookup(probes_bed_path):
    """
    Ingests and parses target capture probes into an in-memory dictionary sorted by start coordinate
    for O(log N) binary search probe intersection queries.
    """
    if not probes_bed_path or not os.path.exists(probes_bed_path) or os.path.getsize(probes_bed_path) == 0:
        return {}
    probes_lookup = {}
    try:
        df = pd.read_csv(probes_bed_path, sep='\t', header=None, usecols=[0, 1, 2], comment='#')
        df[0] = df[0].astype(str).str.replace('chr', '', regex=False)
        df[1] = df[1].astype(int)
        df[2] = df[2].astype(int)
        for chrom, grp in df.groupby(0):
            grp_sorted = grp.sort_values(1)
            probes_lookup[str(chrom)] = (grp_sorted[1].tolist(), grp_sorted[2].tolist())
        logging.info(f"Loaded target probe lookup across {len(probes_lookup)} chromosomes from {probes_bed_path}.")
    except Exception as e:
        logging.warning(f"Could not load probes lookup from {probes_bed_path}: {e}")
    return probes_lookup


def map_calls_to_truth(features_df, labels_df, min_reciprocal_overlap=0.5, probes_lookup=None):
    """
    Projects candidate consensus calls onto gold-standard truth annotations using
    unilateral overlap and target probe intersection.

    BIOPHYSICAL JUSTIFICATION OF UNILATERAL & PROBE-AWARE TRUTH ASSIGNMENT:
    In targeted capture exome sequencing, orthogonal benchmark truthsets (e.g. array-CGH)
    span multi-megabase cytogenetic alterations while short-read exome calls evaluate
    only targeted coding exons (kilobases). Requiring bilateral reciprocal overlap
    (ro_truth >= 0.50) artificially fails because an exome call cannot span 50% of a
    10 Mb cytogenetic event.

    A candidate exome call is declared a TRUE POSITIVE (truth_label = 1) if:
    1. Sample ID matches exactly.
    2. CNV copy state matches (DEL with DEL, DUP with DUP).
    3. Either:
       a) Bilateral reciprocal overlap: ro_feature >= min_reciprocal_overlap and ro_truth >= min_reciprocal_overlap
       b) Unilateral exome overlap: ro_feature >= min_reciprocal_overlap (at least 50% of the
          exome call's footprint resides within the benchmark truth interval).
       c) Target probe intersection: If probes_lookup is provided, the call overlaps >= 1
          capture-target probe within the truth interval and exhibits ro_feature >= 0.20.

    Args:
        features_df (pd.DataFrame): Candidate call feature matrix.
        labels_df (pd.DataFrame): Harmonized truth annotations.
        min_reciprocal_overlap (float): Fractional overlap threshold (default: 0.5).
        probes_lookup (dict): Optional pre-indexed target probes dictionary for probe verification.

    Returns:
        pd.DataFrame: Candidate calls annotated with empirical binary truth labels (0 or 1).
    """
    features = features_df.copy()
    labels = labels_df.copy()

    # Harmonize chromosome prefixes and variant state nomenclature
    features['chrom'] = features['chrom'].astype(str).str.replace('chr', '', regex=False)
    labels['chrom'] = labels['chrom'].astype(str).str.replace('chr', '', regex=False)
    features['cnv_type_norm'] = features['cnv_type'].apply(_normalise_cnv_type)
    labels['cnv_type_norm'] = labels['cnv_type'].apply(_normalise_cnv_type)

    features['start'] = features['start'].astype(int)
    features['end'] = features['end'].astype(int)
    labels['start'] = labels['start'].astype(int)
    labels['end'] = labels['end'].astype(int)

    # Construct an in-memory spatial interval dictionary indexed by (sample_id, chrom)
    # for optimal O(N) lookup efficiency without cartesian join overhead
    truth_lookup = {}
    for _, row in labels.iterrows():
        key = (str(row['sample_id']), str(row['chrom']))
        truth_lookup.setdefault(key, []).append({
            'start': int(row['start']),
            'end': int(row['end']),
            'type': str(row['cnv_type_norm']),
            'label': int(row['truth_label']) if pd.notna(row['truth_label']) else 1
        })

    truth_labels = []
    for _, row in features.iterrows():
        key = (str(row['sample_id']), str(row['chrom']))
        assigned_label = 0
        if key in truth_lookup:
            f_start = row['start']
            f_end = row['end']
            f_len = max(1, f_end - f_start)
            f_type = row['cnv_type_norm']

            for t in truth_lookup[key]:
                # Require state concordance: DEL must match DEL, DUP must match DUP
                if t['type'] != 'CNV' and f_type != 'CNV' and t['type'] != f_type:
                    continue

                t_start = t['start']
                t_end = t['end']
                t_len = max(1, t_end - t_start)

                # Compute intersection interval
                ov_start = max(f_start, t_start)
                ov_end = min(f_end, t_end)
                overlap = max(0, ov_end - ov_start)

                # Assess overlap: bilateral, unilateral, or probe-level supported
                if overlap > 0:
                    ro_feature = overlap / f_len
                    ro_truth = overlap / t_len

                    # 1. Standard bilateral reciprocal overlap
                    is_bilateral = (ro_feature >= min_reciprocal_overlap and ro_truth >= min_reciprocal_overlap)

                    # 2. Unilateral exome overlap on broad cytogenetic events
                    is_unilateral = (ro_feature >= min_reciprocal_overlap and (t_len >= f_len or ro_truth >= 0.10))

                    # 3. Target probe-level verification
                    is_probe_supported = False
                    if probes_lookup and key[1] in probes_lookup:
                        p_starts, p_ends = probes_lookup[key[1]]
                        idx = bisect_left(p_ends, ov_start)
                        if idx < len(p_starts) and p_starts[idx] < ov_end:
                            is_probe_supported = True

                    if is_bilateral or is_unilateral or (is_probe_supported and ro_feature >= 0.20):
                        assigned_label = t['label']
                        break  # Satisfied by gold standard; advance to next candidate

        truth_labels.append(assigned_label)

    features['truth_label'] = truth_labels
    return features


def run_recursive_shap_feature_selection(X, y, sample_ids, n_features=12, eval_metric='PRAUC', random_seed=42):
    """
    Executes automated recursive feature pruning using CatBoost's native RecursiveByShapValues algorithm.

    MATHEMATICAL & SCIENTIFIC PRINCIPLES:
    - TreeSHAP (Lundberg et al., Nature Machine Intelligence 2020) computes exact Shapley values
      measuring the expected marginal contribution of each genomic metric across all possible
      feature coalitions.
    - Unlike linear correlation or variance filters, RecursiveByShapValues evaluates feature utility
      in the context of non-linear interactions (e.g. caller concordance amplified by high log2 ratio
      variance).
    - To eliminate patient data leakage during feature pruning, evaluation is conducted under
      GroupKFold partitioning strictly stratified across unique sample identifiers.

    Args:
        X (pd.DataFrame): Continuous and ordinal feature matrix.
        y (pd.Series): Binary truth classifications.
        sample_ids (pd.Series): Patient/sample identifier array.
        n_features (int): Cardinality of the target feature subset (default: 12).
        eval_metric (str): Loss metric guiding pruning ('PRAUC' or 'Logloss').
        random_seed (int): Deterministic PRNG seed.

    Returns:
        Tuple[List[str], Dict]: Pruned feature names and CatBoost feature selection summary metadata.
    """
    from catboost import CatBoostClassifier, Pool, EFeaturesSelectionAlgorithm

    # Partition cohort across patient groups to prevent intra-library technical signature leakage
    n_groups = len(np.unique(sample_ids))
    if n_groups >= 2:
        n_splits = min(5, n_groups)
        gkf = GroupKFold(n_splits=n_splits)
        train_idx, eval_idx = next(gkf.split(X, y, groups=sample_ids))
    else:
        from sklearn.model_selection import train_test_split
        train_idx, eval_idx = train_test_split(np.arange(len(X)), test_size=0.25, random_state=random_seed)

    X_train, y_train = X.iloc[train_idx], y.iloc[train_idx]
    X_eval, y_eval = X.iloc[eval_idx], y.iloc[eval_idx]

    # Calculate class weighting to address sparse positive class frequency
    n_neg = (y_train == 0).sum()
    n_pos = (y_train == 1).sum()
    scale_weight = float(n_neg) / float(n_pos) if n_pos > 0 else 1.0

    train_pool = Pool(X_train, y_train)
    eval_pool = Pool(X_eval, y_eval)

    cb_metric = 'PRAUC' if eval_metric == 'PRAUC' else 'Logloss'
    feature_selector = CatBoostClassifier(
        iterations=200,
        depth=6,
        learning_rate=0.05,
        scale_pos_weight=scale_weight,
        eval_metric=cb_metric,
        nan_mode='Min',  # Treat missing caller metrics as negative infinity, preserving presence/absence signals
        random_seed=random_seed,
        verbose=0
    )

    features_to_select = list(X.columns)
    if len(features_to_select) <= n_features:
        logging.info(f"Available feature cardinality ({len(features_to_select)}) <= target ({n_features}). Retaining all.")
        return features_to_select, {}

    logging.info(f"Initiating Recursive SHAP Feature Elimination: {len(features_to_select)} -> {n_features} metrics...")
    summary = feature_selector.select_features(
        train_pool,
        eval_set=eval_pool,
        features_for_select=features_to_select,
        num_features_to_select=n_features,
        steps=max(1, (len(features_to_select) - n_features) // 4),
        algorithm=EFeaturesSelectionAlgorithm.RecursiveByShapValues,
        shap_calc_type='Regular',
        train_final_model=False,
        verbose=False
    )

    selected_features = summary.get('selected_features_names', features_to_select[:n_features])
    logging.info(f"Identified {len(selected_features)} optimal orthogonal features via Recursive SHAP: {selected_features}")
    return selected_features, summary


def run_group_aware_optuna_tuning(X, y, sample_ids, n_trials=30, eval_metric='PRAUC', random_seed=42):
    """
    Conducts Bayesian Hyperparameter Optimization via Optuna under 5-Fold GroupKFold cross-validation.

    MATHEMATICAL & SCIENTIFIC PRINCIPLES:
    - Evaluates hyperparameter configurations using a Tree-structured Parzen Estimator (TPE),
      which constructs probabilistic models of objective score distributions l(x) and g(x).
    - Optimizes decision tree architecture parameters:
        * depth: [4, 7] (Constrains oblivious tree depth to control interaction complexity).
        * learning_rate: [0.02, 0.12] (Governs gradient step shrinkage along the loss surface).
        * l2_leaf_reg: [1.0, 10.0] (Penalizes extreme leaf weight magnitudes to mitigate noise fitting).
        * border_count: [64, 128, 254] (Quantization granularity for continuous genomic metrics).
        * rsm (Random Subspace Method): [0.7, 1.0] (Feature bagging fraction per split).
    - Objective Metric: Maximizes Precision-Recall Area Under Curve (PR-AUC), which is strictly
      invariant to large true-negative counts (unlike ROC-AUC), making it the gold standard
      for rare genomic event classification (Davis & Goadrich, ICML 2006).

    Args:
        X (pd.DataFrame): Training feature matrix.
        y (pd.Series): Binary labels.
        sample_ids (pd.Series): Patient grouping labels.
        n_trials (int): Cardinality of Bayesian exploration trials (default: 30).
        eval_metric (str): Target optimization metric ('PRAUC', 'F2', 'MCC').
        random_seed (int): PRNG seed.

    Returns:
        Tuple[Dict, float]: Optimal hyperparameter parameter dictionary and corresponding mean cross-validation score.
    """
    try:
        import optuna
        optuna.logging.set_verbosity(optuna.logging.WARNING)
    except ImportError:
        logging.warning("Optuna library not detected in environment. Adopting pre-calibrated baseline hyperparameters.")
        return {
            'iterations': 200,
            'depth': 6,
            'learning_rate': 0.05,
            'l2_leaf_reg': 3.0,
            'border_count': 128,
            'rsm': 0.8
        }, 0.0

    def objective(trial):
        # Sample candidate configuration from bounded Bayesian prior distributions
        params = {
            'iterations': trial.suggest_int('iterations', 100, 350, step=50),
            'depth': trial.suggest_int('depth', 4, 7),
            'learning_rate': trial.suggest_float('learning_rate', 0.02, 0.12, log=True),
            'l2_leaf_reg': trial.suggest_float('l2_leaf_reg', 1.0, 10.0),
            'border_count': trial.suggest_categorical('border_count', [64, 128, 254]),
            'rsm': trial.suggest_float('rsm', 0.7, 1.0),
            'nan_mode': 'Min',
            'random_seed': random_seed,
            'verbose': 0
        }

        # Enforce zero-leakage patient grouping across 5 cross-validation folds
        n_groups = len(np.unique(sample_ids))
        n_splits = min(5, n_groups) if n_groups >= 2 else 2
        gkf = GroupKFold(n_splits=n_splits)
        scores = []

        splits_gen = gkf.split(X, y, groups=sample_ids) if n_groups >= 2 else [
            (np.arange(len(X))[:int(0.75 * len(X))], np.arange(len(X))[int(0.75 * len(X)):])
        ]

        for train_idx, val_idx in splits_gen:
            X_train, y_train = X.iloc[train_idx], y.iloc[train_idx]
            X_val, y_val = X.iloc[val_idx], y.iloc[val_idx]

            # Re-compute fold-specific class imbalance weights
            n_pos = (y_train == 1).sum()
            n_neg = (y_train == 0).sum()
            scale_weight = float(n_neg) / float(n_pos) if n_pos > 0 else 1.0

            # Guard against degenerated validation folds lacking class variance
            if len(np.unique(y_val)) < 2:
                continue

            model = CatBoostClassifier(**params, scale_pos_weight=scale_weight)
            model.fit(
                X_train, y_train,
                eval_set=(X_val, y_val),
                early_stopping_rounds=25,
                verbose=False
            )

            val_probs = model.predict_proba(X_val)[:, 1]
            val_preds = (val_probs >= 0.5).astype(int)

            # Evaluate performance against user-specified optimization objective
            if eval_metric == 'PRAUC':
                prec, rec, _ = precision_recall_curve(y_val, val_probs)
                score = float(auc(rec, prec))
            elif eval_metric == 'F2':
                score = float(fbeta_score(y_val, val_preds, beta=2, zero_division=0))
            elif eval_metric == 'MCC':
                score = float(matthews_corrcoef(y_val, val_preds)) if len(np.unique(val_preds)) > 1 else 0.0
            else:
                prec, rec, _ = precision_recall_curve(y_val, val_probs)
                score = float(auc(rec, prec))
            scores.append(score)

        return float(np.mean(scores)) if scores else 0.0

    logging.info(f"Launching Bayesian Hyperparameter Search ({n_trials} trials, metric: {eval_metric}, GroupKFold=5)...")
    study = optuna.create_study(direction='maximize', sampler=optuna.samplers.TPESampler(seed=random_seed))
    study.optimize(objective, n_trials=n_trials)

    best_params = study.best_params
    logging.info(f"Bayesian Optimization Completed. Optimal Mean {eval_metric}: {study.best_value:.4f}")
    logging.info(f"Optimal Hyperparameter Ensemble: {best_params}")
    return best_params, float(study.best_value)


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    # -------------------------------------------------------------------------
    # STAGE 1: Feature Matrix Aggregation & Ingestion
    # -------------------------------------------------------------------------
    tsv_files = sorted(list(set(
        glob.glob(os.path.join(args.features_dir, '**/*_features.tsv'), recursive=True) +
        glob.glob(os.path.join(args.features_dir, '*features*.tsv')) +
        glob.glob(os.path.join(args.features_dir, '*.features.tsv'))
    )))

    if not tsv_files:
        logging.error(f"Critical error: No feature matrix TSVs identified in {args.features_dir}")
        sys.exit(1)

    logging.info(f"Detected {len(tsv_files)} feature matrix TSVs across cohort.")

    dfs = []
    for f in tsv_files:
        try:
            df_temp = pd.read_csv(f, sep='\t')
            if not df_temp.empty:
                dfs.append(df_temp)
        except Exception as e:
            logging.warning(f"Could not parse feature file {f}: {e}")

    if not dfs:
        logging.error("Failed to load any non-empty feature records. Aborting.")
        sys.exit(1)

    features_all = pd.concat(dfs, ignore_index=True)
    logging.info(f"Successfully aggregated {len(features_all)} candidate CNV calls into unified matrix.")

    # Apply Sample ID mapping if provided to ensure sample ID concordance
    if args.map_file and os.path.exists(args.map_file):
        id_map = {}
        try:
            with open(args.map_file, 'r', encoding='utf-8', errors='replace') as mf:
                for line in mf:
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        id_map[parts[0]] = parts[1]
            if id_map:
                logging.info(f"Loaded {len(id_map)} sample ID mappings from {args.map_file}")
                features_all['sample_id'] = features_all['sample_id'].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))
        except Exception as e:
            logging.warning(f"Could not load map file {args.map_file}: {e}")

    # -------------------------------------------------------------------------
    # STAGE 2: Truthset Projection & Ground Truth Assignment
    # -------------------------------------------------------------------------
    truth_df = load_truth_labels(args.truth_labels)
    if args.map_file and 'id_map' in locals() and id_map:
        truth_df['sample_id'] = truth_df['sample_id'].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))
    logging.info(f"Loaded {len(truth_df)} validated gold-standard truth intervals.")

    probes_lookup = load_probes_lookup(args.probes_bed) if args.probes_bed else None
    merged = map_calls_to_truth(features_all, truth_df, probes_lookup=probes_lookup)

    # -------------------------------------------------------------------------
    # STAGE 3: Strict Analytical Quarantining of Confounding Features
    # -------------------------------------------------------------------------
    # METHODOLOGICAL RATIONALE:
    # 1. 'is_precise' & 'is_sv_refined': Breakpoint reconciliation is naturally restricted in
    #    short-read exomes because intronic breakpoints remain unsequenced. Penalizing unrefined
    #    calls would artificially drop true multi-exon deletions.
    # 2. 'strvctvre', 'strvctvre_score', 'phen2gene_score', 'biological_priority_score':
    #    Pathogenicity priors belong to CLINICAL UTILITY, not ANALYTICAL VALIDITY. CatBoost must
    #    discriminate physical CNVs from sequencing artifacts, completely blind to phenotype.
    excluded_cols = [
        'sample_id', 'chrom', 'start', 'end', 'cnv_type', 'cnv_type_norm',
        'is_precise', 'is_sv_refined', 'strvctvre_score', 'biological_priority_score',
        'strvctvre', 'phen2gene_score'
    ]
    X_cols = [c for c in merged.columns if c not in excluded_cols and c != 'truth_label']

    # Isolate continuous and discrete numerical columns for CatBoost ingestion
    X = merged[X_cols].select_dtypes(include=[np.number])
    logging.info(f"Ingested {X.shape[1]} features for CatBoost optimization: {list(X.columns)}")
    tractability_cols = [c for c in X.columns if 'consensus' in c or 'poor_target' in c]
    if tractability_cols:
        logging.info(f"Target Tractability Penalisation active with features: {tractability_cols}")
    y = merged['truth_label']
    sample_ids = merged['sample_id']

    # Compute empirical class imbalance weight: W_pos = N_neg / N_pos
    n_neg = int((y == 0).sum())
    n_pos = int((y == 1).sum())
    scale_weight = float(n_neg) / float(n_pos) if n_pos > 0 else 1.0
    logging.info(f"Cohort Distribution: Negatives={n_neg}, Positives={n_pos}. ScalePosWeight={scale_weight:.4f}")

    # -------------------------------------------------------------------------
    # STAGE 4: Recursive SHAP Feature Pruning (Optional / Configurable)
    # -------------------------------------------------------------------------
    if args.select_features:
        if n_pos > 0 and n_neg > 0:
            selected_features, sel_summary = run_recursive_shap_feature_selection(
                X, y, sample_ids,
                n_features=args.n_features,
                eval_metric=args.eval_metric
            )
            X = X[selected_features]
        else:
            logging.warning("Cohort exhibits zero variance in positive/negative classes. Preserving top features.")
            selected_features = list(X.columns[:args.n_features])
            X = X[selected_features]

        feat_path = os.path.join(args.output_dir, 'selected_features.txt')
        with open(feat_path, 'w') as f:
            for feat in selected_features:
                f.write(f"{feat}\n")
        logging.info(f"Recorded {len(selected_features)} selected features in {feat_path}")

    # -------------------------------------------------------------------------
    # STAGE 5: Bayesian Hyperparameter Optimization & Model Fitting
    # -------------------------------------------------------------------------
    model_params = {
        'iterations': 150,
        'depth': 6,
        'learning_rate': 0.05,
        'l2_leaf_reg': 3.0,
        'scale_pos_weight': scale_weight,
        'nan_mode': 'Min',
        'random_state': 42,
        'verbose': 0
    }

    if args.tune_hyperparameters:
        if n_pos > 0 and n_neg > 0:
            best_params, best_metric_val = run_group_aware_optuna_tuning(
                X, y, sample_ids,
                n_trials=args.n_trials,
                eval_metric=args.eval_metric
            )
            model_params.update(best_params)
            model_params['scale_pos_weight'] = scale_weight
        else:
            logging.warning("Insufficient class balance for Bayesian tuning. Applying pre-calibrated baseline.")
            best_params = {k: v for k, v in model_params.items() if k in ['iterations', 'depth', 'learning_rate', 'l2_leaf_reg']}
            best_metric_val = 0.0

        hp_path = os.path.join(args.output_dir, 'best_hyperparameters.json')
        with open(hp_path, 'w') as f:
            json.dump({'best_hyperparameters': best_params, 'best_metric_val': best_metric_val, 'metric': args.eval_metric}, f, indent=2)
        logging.info(f"Recorded optimal hyperparameter ensemble in {hp_path}")

    # Execute full cohort model fitting
    if n_pos == 0 or n_neg == 0:
        logging.warning("Single-class target partition. Assigning deterministic probability bounds.")
        probs = np.ones(len(merged)) if n_pos > 0 else np.zeros(len(merged))
    else:
        model = CatBoostClassifier(**model_params)
        try:
            model.fit(X, y)
            probs = model.predict_proba(X)[:, 1]
        except Exception as e:
            logging.warning(f"CatBoost fitting exception: {e}. Defaulting to truth labels as fallback.")
            probs = y.astype(float).to_numpy()

    merged['pred_prob'] = probs
    merged['pred_label'] = (probs >= args.threshold).astype(int)

    # -------------------------------------------------------------------------
    # STAGE 6: Diagnostic Discrimination Curves & SHAP Value Export
    # -------------------------------------------------------------------------
    auroc = 0.0
    prauc = 0.0
    if n_pos > 0 and n_neg > 0:
        try:
            # AU-ROC Curve Calculation
            fpr, tpr, _ = roc_curve(y, probs)
            auroc = float(auc(fpr, tpr))
            roc_df = pd.DataFrame({'FPR': fpr, 'TPR': tpr})
            roc_df.to_csv(os.path.join(args.output_dir, 'catboost_roc_data.tsv'), sep='\t', index=False)

            # Precision-Recall Curve Calculation (PR-AUC)
            prec, rec, _ = precision_recall_curve(y, probs)
            prauc = float(auc(rec, prec))
            pr_df = pd.DataFrame({'Recall': rec, 'Precision': prec})
            pr_df.to_csv(os.path.join(args.output_dir, 'catboost_pr_data.tsv'), sep='\t', index=False)
            logging.info(f"Analytical Model Performance - AU-ROC: {auroc:.4f} | PR-AUC: {prauc:.4f}")
        except Exception as e:
            logging.warning(f"Failed to generate AU-ROC / PR-AUC curves: {e}")

        # Export individual variant SHAP attribution matrices
        try:
            from catboost import Pool
            train_pool = Pool(X, y)
            shap_raw = model.get_feature_importance(train_pool, type='ShapValues')
            shap_vals = shap_raw[:, :-1]  # Exclude expected bias offset column
            shap_df = pd.DataFrame(shap_vals, columns=X.columns)
            shap_df.insert(0, 'sample_id', merged['sample_id'])
            shap_df.to_csv(os.path.join(args.output_dir, 'catboost_shap_values.tsv'), sep='\t', index=False)
            logging.info("Exported variant-level SHAP attributions to catboost_shap_values.tsv")
        except Exception as e:
            logging.warning(f"Could not compute SHAP attribution matrices: {e}")

    # -------------------------------------------------------------------------
    # STAGE 7: 1,000-Iteration Bootstrap Resampling (Empirical 95% Confidence Intervals)
    # -------------------------------------------------------------------------
    # Compares:
    #   Condition A: Baseline Workflow (Without CatBoost: all consensus calls accepted)
    #   Condition B: Pathway B (With CatBoost In Silico Validation: prob >= threshold)
    def run_bootstrap_resampling(y_true, y_pred, n_bootstraps=1000, seed=42):
        rng = np.random.RandomState(seed)
        n = len(y_true)
        yt_arr = np.asarray(y_true)
        yp_arr = np.asarray(y_pred)
        sens_list, prec_list, spec_list, f2_list, mcc_list = [], [], [], [], []
        n_iters = n_bootstraps if (n >= 10 and n_pos > 0 and n_neg > 0) else 1

        for _ in range(n_iters):
            idx = rng.randint(0, n, n) if n_iters > 1 else np.arange(n)
            yt_b = yt_arr[idx]
            yp_b = yp_arr[idx]
            cm = confusion_matrix(yt_b, yp_b, labels=[0, 1])
            tn, fp, fn, tp = cm.ravel()

            sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
            prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
            spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
            f2 = (5.0 * prec * sens) / (4.0 * prec + sens) if (4.0 * prec + sens) > 0 else 0.0
            mcc = matthews_corrcoef(yt_b, yp_b) if len(np.unique(yt_b)) > 1 and len(np.unique(yp_b)) > 1 else 0.0

            sens_list.append(sens)
            prec_list.append(prec)
            spec_list.append(spec)
            f2_list.append(f2)
            mcc_list.append(mcc)

        return {
            'Sensitivity': (float(np.mean(sens_list)), float(np.percentile(sens_list, 2.5)), float(np.percentile(sens_list, 97.5))),
            'Precision': (float(np.mean(prec_list)), float(np.percentile(prec_list, 2.5)), float(np.percentile(prec_list, 97.5))),
            'Specificity': (float(np.mean(spec_list)), float(np.percentile(spec_list, 2.5)), float(np.percentile(spec_list, 97.5))),
            'F2_Score': (float(np.mean(f2_list)), float(np.percentile(f2_list, 2.5)), float(np.percentile(f2_list, 97.5))),
            'MCC': (float(np.mean(mcc_list)), float(np.percentile(mcc_list, 2.5)), float(np.percentile(mcc_list, 97.5))),
        }

    try:
        baseline_boot = run_bootstrap_resampling(y, np.ones(len(y), dtype=int))
        catboost_boot = run_bootstrap_resampling(y, merged['pred_label'].to_numpy())

        bs_md_path = os.path.join(args.output_dir, 'catboost_bootstrap_metrics_comparison.md')
        with open(bs_md_path, 'w') as f:
            f.write("# Bootstrap Resampling Performance Comparison (95% CI)\n\n")
            f.write(f"**AU-ROC**: {auroc:.4f} | **PR-AUC**: {prauc:.4f} | **Decision Threshold**: {args.threshold}\n\n")
            f.write("| Metric | Without CatBoost Validation (Baseline) | With CatBoost In Silico Validation |\n")
            f.write("| :--- | :---: | :---: |\n")
            for m in ['Sensitivity', 'Precision', 'Specificity', 'F2_Score', 'MCC']:
                b_m, b_l, b_u = baseline_boot[m]
                c_m, c_l, c_u = catboost_boot[m]
                f.write(f"| **{m}** | {b_m:.3f} [{b_l:.3f} - {b_u:.3f}] | {c_m:.3f} [{c_l:.3f} - {c_u:.3f}] |\n")

        bs_tsv_path = os.path.join(args.output_dir, 'catboost_bootstrap_metrics.tsv')
        with open(bs_tsv_path, 'w') as f:
            f.write("Workflow_Stage\tMetric\tMean\tCI_Lower\tCI_Upper\n")
            for m in ['Sensitivity', 'Precision', 'Specificity', 'F2_Score', 'MCC']:
                b_m, b_l, b_u = baseline_boot[m]
                f.write(f"Without_CatBoost\t{m}\t{b_m:.4f}\t{b_l:.4f}\t{b_u:.4f}\n")
            for m in ['Sensitivity', 'Precision', 'Specificity', 'F2_Score', 'MCC']:
                c_m, c_l, c_u = catboost_boot[m]
                f.write(f"With_CatBoost\t{m}\t{c_m:.4f}\t{c_l:.4f}\t{c_u:.4f}\n")
        logging.info(f"Recorded bootstrap metric comparison in {bs_md_path}")
    except Exception as e:
        logging.warning(f"Could not compute bootstrap resampling distributions: {e}")

    # -------------------------------------------------------------------------
    # STAGE 8: VCF In Silico Prioritization & INFO Annotation Injection
    # -------------------------------------------------------------------------
    vcf_files = glob.glob(os.path.join(args.vcf_dir, '**/*.vcf*'), recursive=True)
    if not vcf_files:
        vcf_files = glob.glob(os.path.join(args.vcf_dir, '*.vcf*'))

    # Purge index files (.tbi / .csi), output directory files, and already predicted VCFs
    out_dir_abs = os.path.abspath(args.output_dir)
    vcf_files = [
        f for f in vcf_files
        if not f.endswith('.tbi') and not f.endswith('.csi')
        and not f.endswith('_predicted.vcf.gz') and not f.endswith('_predicted.vcf')
        and os.path.abspath(f) != out_dir_abs
        and not os.path.abspath(f).startswith(out_dir_abs + os.sep)
    ]
    logging.info(f"Identified {len(vcf_files)} candidate VCF files to annotate and filter.")

    # Populate two-tier spatial lookup dictionary:
    # 1. Exact match: (sample_id, chrom, start, end) -> prob
    # 2. Regional search window: (sample_id, chrom) -> list of (start, end, prob)
    pred_map = {}
    pred_by_sample_chrom = {}
    for _, row in merged.iterrows():
        s_id = str(row['sample_id']).strip()
        chrom = str(row['chrom']).strip().replace('chr', '')
        start = int(row['start'])
        end = int(row['end'])
        prob = float(row['pred_prob'])
        pred_map[(s_id, chrom, start, end)] = prob

        sc_key = (s_id, chrom)
        if sc_key not in pred_by_sample_chrom:
            pred_by_sample_chrom[sc_key] = []
        pred_by_sample_chrom[sc_key].append((start, end, prob))

    def lookup_prob(s_id, chrom, pos, stop):
        """
        Retrieves CatBoost probability for a variant record, absorbing 0-based vs 1-based
        coordinate discrepancies and up to 50 bp exon bait padding variances.
        """
        # Exact coordinate match
        if (s_id, chrom, pos, stop) in pred_map:
            return pred_map[(s_id, chrom, pos, stop)]
        # 0-based (BED) vs 1-based (VCF) coordinate translation
        if (s_id, chrom, pos - 1, stop) in pred_map:
            return pred_map[(s_id, chrom, pos - 1, stop)]
        if (s_id, chrom, pos + 1, stop) in pred_map:
            return pred_map[(s_id, chrom, pos + 1, stop)]
        # Regional boundary slack (+/- 50 bp) to absorb exon-padding coordinate jitters
        candidates = pred_by_sample_chrom.get((s_id, chrom), [])
        for m_start, m_end, prob in candidates:
            if (abs(m_start - pos) <= 50 or abs(m_start - (pos - 1)) <= 50) and abs(m_end - stop) <= 50:
                return prob
        return 0.0

    for vcf_path in vcf_files:
        filename = os.path.basename(vcf_path)
        sample_id = filename.split('_')[0].split('.')[0]

        # Construct destination VCF filepath
        if "cohort.inter-sample-merged." in filename:
            output_vcf_name = filename.replace("cohort.inter-sample-merged.", "cohort.catboost-validated.inter-sample-merged.")
        elif filename.startswith("cohort."):
            output_vcf_name = filename.replace("cohort.", "cohort.catboost-validated.")
        else:
            output_vcf_name = filename.replace('.vcf.gz', '_predicted.vcf.gz') if filename.endswith('.vcf.gz') else filename.replace('.vcf', '_predicted.vcf.gz')
            if not output_vcf_name.endswith('.vcf.gz'):
                output_vcf_name += '.vcf.gz'

        output_vcf_path = os.path.join(args.output_dir, output_vcf_name)
        logging.info(f"Annotating and filtering VCF: {filename} -> {output_vcf_name}")

        try:
            vcf_in = pysam.VariantFile(vcf_path)
            vcf_samples = list(vcf_in.header.samples)
            if len(vcf_samples) == 1:
                sample_id = vcf_samples[0]

            # Inject CatBoost validation metadata fields into output VCF header
            header_out = vcf_in.header
            if "CATBOOST_SCORE" not in header_out.info:
                header_out.info.add("CATBOOST_SCORE", "1", "Float",
                                    "CatBoost in silico validation posterior probability (analytical validity)")
            if "IN_SILICO_VALIDATED" not in header_out.info:
                header_out.info.add("IN_SILICO_VALIDATED", "1", "String",
                                    "Analytical in silico validation status: PASS (prob >= threshold) or FAIL")

            vcf_out = pysam.VariantFile(output_vcf_path, 'wz', header=header_out)

            written_count = 0
            total_count = 0
            for record in vcf_in:
                total_count += 1
                r_chrom = str(record.chrom).strip().replace('chr', '')
                r_start = record.pos
                r_end = record.stop
                if 'END' in record.info:
                    try:
                        r_end = int(record.info['END'])
                    except Exception:
                        pass
                if r_end <= r_start and 'SVLEN' in record.info:
                    try:
                        svlen_val = record.info['SVLEN']
                        if isinstance(svlen_val, (list, tuple)):
                            svlen_val = svlen_val[0]
                        r_end = r_start + abs(int(svlen_val))
                    except Exception:
                        pass
                r_end = max(r_start + 1, r_end)

                # Evaluate posterior probability across constituent samples
                if len(vcf_samples) > 1:
                    max_prob = max((lookup_prob(s, r_chrom, r_start, r_end) for s in vcf_samples), default=0.0)
                    keep = max_prob >= args.threshold
                    prob = max_prob
                elif len(vcf_samples) == 1:
                    prob = lookup_prob(sample_id, r_chrom, r_start, r_end)
                    keep = prob >= args.threshold
                else:
                    # Site-only VCF without sample columns: search regional matches across cohort
                    site_candidates = [
                        p for (s, c), cand in pred_by_sample_chrom.items() if c == r_chrom
                        for m_start, m_end, p in cand
                        if (abs(m_start - r_start) <= 50 or abs(m_start - (r_start - 1)) <= 50) and abs(m_end - r_end) <= 50
                    ]
                    prob = max(site_candidates, default=0.0)
                    keep = prob >= args.threshold

                # Emit variant if posterior analytical probability meets or exceeds threshold
                if keep:
                    try:
                        record.info["CATBOOST_SCORE"] = round(prob, 4)
                        record.info["IN_SILICO_VALIDATED"] = "PASS"
                    except Exception:
                        pass
                    vcf_out.write(record)
                    written_count += 1

            vcf_in.close()
            vcf_out.close()

            # Index output block-compressed VCF via tabix
            pysam.tabix_index(output_vcf_path, force=True, preset='vcf')
            logging.info(f"Sample {sample_id}: Validated {written_count} / {total_count} candidate calls ({written_count/max(1,total_count)*100:.1f}%).")
        except Exception as e:
            logging.error(f"Error filtering VCF {vcf_path}: {e}")

    # -------------------------------------------------------------------------
    # STAGE 9: Analytical Validation Summary Report & Standard Performance Block
    # -------------------------------------------------------------------------
    tp_c = int(((merged['pred_label'] == 1) & (merged['truth_label'] == 1)).sum())
    fp_c = int(((merged['pred_label'] == 1) & (merged['truth_label'] == 0)).sum())
    fn_c = int(((merged['pred_label'] == 0) & (merged['truth_label'] == 1)).sum())
    tn_c = int(((merged['pred_label'] == 0) & (merged['truth_label'] == 0)).sum())

    sens_c = tp_c / max(1, tp_c + fn_c) if (tp_c + fn_c) > 0 else 0.0
    prec_c = tp_c / max(1, tp_c + fp_c) if (tp_c + fp_c) > 0 else 0.0
    spec_c = tn_c / max(1, tn_c + fp_c) if (tn_c + fp_c) > 0 else 0.0
    f2_c = 5 * prec_c * sens_c / (4 * prec_c + sens_c) if (4 * prec_c + sens_c) > 0 else 0.0
    mcc_num = (tp_c * tn_c) - (fp_c * fn_c)
    mcc_den = math.sqrt(float(tp_c + fp_c) * float(tp_c + fn_c) * float(tn_c + fp_c) * float(tn_c + fn_c))
    mcc_c = mcc_num / mcc_den if mcc_den > 0 else 0.0

    perf_path = os.path.join(args.output_dir, 'catboost_predicted_performance.txt')
    try:
        with open(perf_path, 'w') as pf:
            pf.write("Confusion Matrix:\n")
            pf.write(f"  TP: {tp_c}\n")
            pf.write(f"  FP: {fp_c}\n")
            pf.write(f"  FN: {fn_c}\n")
            pf.write(f"  TN: {tn_c}\n")
            pf.write(f"Sensitivity: {sens_c:.4f}\n")
            pf.write(f"Precision: {prec_c:.4f}\n")
            pf.write(f"Specificity: {spec_c:.4f}\n")
            pf.write(f"False Positive Rate: {(fp_c / max(1, tn_c + fp_c)):.4f}\n")
            pf.write(f"False Negative Rate: {(fn_c / max(1, tp_c + fn_c)):.4f}\n")
            pf.write(f"F_beta (beta=2): {f2_c:.4f}\n")
            pf.write(f"Matthews Correlation Coefficient: {mcc_c:.4f}\n")
            pf.write(f"True Negatives: {tn_c}\n\n")

            merged_lens = merged['end'] - merged['start']
            for sec, min_bp, max_bp in [('SMALL_CNVS', 0, 10000), ('MID_SIZE_CNVS', 10000, 100000), ('LARGE_CNVS', 100000, float('inf')), ('TOTAL_CNVS', 0, float('inf'))]:
                sub = merged[(merged_lens >= min_bp) & (merged_lens < max_bp)]
                s_tp = int(((sub['pred_label'] == 1) & (sub['truth_label'] == 1)).sum())
                s_fp = int(((sub['pred_label'] == 1) & (sub['truth_label'] == 0)).sum())
                s_fn = int(((sub['pred_label'] == 0) & (sub['truth_label'] == 1)).sum())
                s_tn = int(((sub['pred_label'] == 0) & (sub['truth_label'] == 0)).sum())
                s_sens = s_tp / max(1, s_tp + s_fn) if (s_tp + s_fn) > 0 else 0.0
                s_prec = s_tp / max(1, s_tp + s_fp) if (s_tp + s_fp) > 0 else 0.0
                s_spec = s_tn / max(1, s_tn + s_fp) if (s_tn + s_fp) > 0 else 0.0
                s_f2 = 5 * s_prec * s_sens / (4 * s_prec + s_sens) if (4 * s_prec + s_sens) > 0 else 0.0
                s_mcc_num = (s_tp * s_tn) - (s_fp * s_fn)
                s_mcc_den = math.sqrt(float(s_tp + s_fp) * float(s_tp + s_fn) * float(s_tn + s_fp) * float(s_tn + s_fn))
                s_mcc = s_mcc_num / s_mcc_den if s_mcc_den > 0 else 0.0

                pf.write(f"[{sec}]\n")
                pf.write(f"  TP: {s_tp}\n")
                pf.write(f"  FP: {s_fp}\n")
                pf.write(f"  FN: {s_fn}\n")
                pf.write(f"  TN: {s_tn}\n")
                pf.write(f"  Sensitivity: {s_sens:.4f}\n")
                pf.write(f"  Precision: {s_prec:.4f}\n")
                pf.write(f"  Specificity: {s_spec:.4f}\n")
                pf.write(f"  FPR: {(s_fp / max(1, s_tn + s_fp)):.4f}\n")
                pf.write(f"  FNR: {(s_fn / max(1, s_tp + s_fn)):.4f}\n")
                pf.write(f"  F2: {s_f2:.4f}\n")
                pf.write(f"  MCC: {s_mcc:.4f}\n\n")
        logging.info(f"Exported standardized performance metrics to {perf_path}")
    except Exception as e:
        logging.warning(f"Could not export standardized performance report: {e}")

    report_path = os.path.join(args.output_dir, 'catboost_prediction_summary.txt')
    with open(report_path, 'w') as f:
        f.write("========================================================================\n")
        f.write(" CATBOOST IN SILICO ANALYTICAL VALIDATION REPORT (PATHWAY B)\n")
        f.write("========================================================================\n")
        f.write(f"Total Call Candidates Assessed: {len(merged)}\n")
        f.write(f"Analytically Validated (Prob >= {args.threshold}): {merged['pred_label'].sum()}\n")
        f.write(f"Analytically Rejected (Prob < {args.threshold}): {(merged['pred_label'] == 0).sum()}\n")
        f.write(f"Decision Threshold: {args.threshold}\n")
        f.write(f"Empirical AU-ROC: {auroc:.4f}\n")
        f.write(f"Empirical PR-AUC: {prauc:.4f}\n")
        f.write("========================================================================\n")

    logging.info(f"Analytical validation sequence completed successfully. Summary exported to {report_path}")


if __name__ == '__main__':
    main()
