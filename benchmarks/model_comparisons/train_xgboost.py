# =============================================================================
# Detailed documentation: train_xgboost.py
# Purpose: Trains an XGBoost classifier to distinguish true-positive CNV calls
#   from false-positive noise in combined exome pipeline runs.
# Author/Context: Part of the CNV-Caller-Combiner pipeline.
# Inputs:
#   - --features_dir: Directory containing per-sample feature TSVs
#   - --truth_labels: TSV containing ground truth targets mapping to candidates
#   - --probes_bed: Optional capture-target BED file for probe-overlap matching
# Outputs:
#   - Trained XGBoost model: cnv_model.json
#   - Training metrics report: training_report.txt
#   - ROC and PR curves: roc_curve.svg, pr_curve.svg
#   - SHAP summary plots and values: shap_summary_bar.svg, shap_summary_beeswarm.svg
# Dependencies: XGBoost, Scikit-learn, Imbalanced-learn, Pandas, Numpy, Matplotlib, SHAP
# =============================================================================

import argparse
import glob
import os
import sys


import pandas as pd
import xgboost as xgb
from sklearn.model_selection import GroupKFold, StratifiedKFold
try:
    from sklearn.model_selection import StratifiedGroupKFold
except ImportError:
    StratifiedGroupKFold = None
from sklearn.metrics import roc_curve, precision_recall_curve, auc, average_precision_score, f1_score
import numpy as np

try:
    from catboost import CatBoostClassifier, Pool
    CATBOOST_AVAILABLE = True
except ImportError:
    CATBOOST_AVAILABLE = False

# All CNV callers supported by the pipeline.  Running all seven callers
# produces fully-populated is_{caller} and qual_norm_{caller} columns in the
# feature matrix.  Callers not provided will have NaN / 0 for their columns.
SUPPORTED_CALLERS = ('canoes', 'clamms', 'xhmm', 'gatk_gcnv', 'cnvkit', 'dragen', 'exomedepth')
EXPLICIT_CALLER_COLS = tuple(f'is_{c}' for c in SUPPORTED_CALLERS)

# Minimum number of distinct callers required for training the ML classifier.
MIN_CALLERS_FOR_TRAINING = 2

try:
    _repo_bin = str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'bin')
    if _repo_bin not in sys.path:
        sys.path.insert(0, _repo_bin)
    from lib.interval_utils import IntervalIndex, norm_chrom as _norm_chrom_chr
except Exception:
    IntervalIndex = None
    def _norm_chrom_chr(c):
        s = str(c).strip()
        if s.lower().startswith('chr'):
            s = s[3:]
        return f'chr{s}' if s else ''


def _clean_chrom(chrom):
    """Canonical bare chromosome string (strips leading chr/CHR; MT -> M)."""
    c = _norm_chrom_chr(chrom)
    return c[3:] if c.startswith('chr') else c


def _normalise_cnv_type(value):
    """
    Normalizes CNV type labels.
    """
    if pd.isna(value):
        return None
    text = str(value).strip().upper()
    if text in {'1', '1.0', 'DUP', '<DUP>', 'DUPLICATION', 'GAIN'} or 'DUP' in text:
        return 'DUP'
    if text in {'0', '0.0', 'DEL', '<DEL>', 'DELETION', 'LOSS'} or 'DEL' in text:
        return 'DEL'
    return text


def _overlap_len(a_start, a_end, b_start, b_end):
    """Calculates overlap length between two half-open intervals."""
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def _load_probes(probes_bed):
    """Loads capture-target probes from a BED file with chr-normalised IntervalIndex."""
    probes = pd.read_csv(
        probes_bed,
        sep='\t',
        header=None,
        names=['chrom', 'start', 'end'],
        usecols=[0, 1, 2],
        comment='#',
    )
    probes['chrom'] = probes['chrom'].apply(_clean_chrom)
    probes['start'] = probes['start'].astype(int)
    probes['end'] = probes['end'].astype(int)
    probes = probes.reset_index().rename(columns={'index': 'probe_id'})
    return probes


def _build_probe_indices(probes_df):
    """Build per-chrom IntervalIndex storing probe_id payloads (AUD-082)."""
    if IntervalIndex is None:
        return None
    by_chrom = {}
    for chrom, grp in probes_df.groupby('chrom'):
        ivs = list(zip(grp['start'].tolist(), grp['end'].tolist()))
        pids = grp['probe_id'].tolist()
        by_chrom[str(chrom)] = IntervalIndex(ivs, payloads=pids)
    return by_chrom


def _probe_ids_for_interval(chrom, start, end, probes_df, probe_indices=None):
    """Finds target probe IDs overlapping half-open [start, end)."""
    c = _clean_chrom(chrom)
    if probe_indices is not None:
        idx = probe_indices.get(c)
        return set(idx.query_payloads(int(start), int(end))) if idx is not None else set()
    hit = probes_df[
        (probes_df['chrom'] == c)
        & (probes_df['start'] < int(end))
        & (probes_df['end'] > int(start))
    ]
    return set(hit['probe_id'].tolist())


def load_truth_labels_table(truth_file):
    """Load truth labels TSV/CSV with semantic column normalisation (AUD-030)."""
    try:
        df = pd.read_csv(truth_file, sep='\t')
        if len(df.columns) < 4:
            df = pd.read_csv(truth_file, sep=r'\s+', engine='python')
        if len(df.columns) < 4:
            df = pd.read_csv(truth_file, sep=',')
    except Exception:
        df = pd.read_csv(truth_file, sep=None, engine='python')

    col_map = {}
    for col in df.columns:
        cl = col.lower().strip()
        if cl in ('sample_id', 'egan_id', 'sample', 'egaf', 'egan'):
            col_map[col] = 'sample_id'
        elif cl in ('chrom', 'chr', 'chromosome'):
            col_map[col] = 'chrom'
        elif cl in ('start', 'pos', 'start_pos', 'begin'):
            col_map[col] = 'start'
        elif cl in ('end', 'stop', 'end_pos'):
            col_map[col] = 'end'
        elif cl in ('cnv_type', 'svtype', 'type', 'event_type'):
            col_map[col] = 'cnv_type'
        elif cl in ('truth_label', 'label', 'class', 'validation_status'):
            col_map[col] = 'truth_label'
    df = df.rename(columns=col_map)
    if 'truth_label' not in df.columns:
        df['truth_label'] = 1
    return df


def merge_features_with_truth_labels(
    features_df,
    labels_df,
    probes_bed=None,
    min_shared_probes=1,
    label_unmatched_as_negative=None,
):
    """Merge feature rows with truth labels (AUD-030).

    - Normalises chromosome prefixes (chr1 == 1) and DEL/DUP encodings.
    - Aligns 1-based VCF feature start with 0-based BED truth coordinates.
    - On positive-only truthsets (all labels == 1), assigns truth_label = 0 to
      unmatched candidate calls instead of dropping them (preventing single-class crash).
    """
    features = features_df.copy()
    labels = labels_df.copy()
    min_shared_probes = int(min_shared_probes)
    if min_shared_probes < 1:
        raise ValueError('min_shared_probes must be >= 1')

    features['sample_id'] = features['sample_id'].astype(str).str.strip()
    labels['sample_id'] = labels['sample_id'].astype(str).str.strip()
    features['chrom_norm'] = features['chrom'].apply(_clean_chrom)
    labels['chrom_norm'] = labels['chrom'].apply(_clean_chrom)
    features['start'] = features['start'].astype(int)
    features['end'] = features['end'].astype(int)
    labels['start'] = labels['start'].astype(int)
    labels['end'] = labels['end'].astype(int)
    features['cnv_type_norm'] = features['cnv_type'].apply(_normalise_cnv_type)
    labels['cnv_type_norm'] = labels['cnv_type'].apply(_normalise_cnv_type)
    labels['truth_label'] = labels['truth_label'].astype(int)

    has_explicit_negatives = bool((labels['truth_label'] == 0).any())
    if label_unmatched_as_negative is None:
        label_unmatched_as_negative = not has_explicit_negatives

    labels = labels.reset_index(drop=True)
    labels['_label_row_id'] = labels.index.astype(int)
    labels_subset = labels[
        ['sample_id', 'chrom_norm', 'start', 'end', 'cnv_type_norm', 'truth_label', '_label_row_id']
    ].drop_duplicates(subset=['sample_id', 'chrom_norm', 'start', 'end', 'cnv_type_norm'], keep='first')

    merged = features.merge(
        labels_subset,
        on=['sample_id', 'chrom_norm', 'start', 'end', 'cnv_type_norm'],
        how='left',
    )

    # Also match 1-based VCF start vs 0-based BED start (start - 1)
    unmatched_mask = merged['truth_label'].isna()
    if unmatched_mask.any():
        lbl_by_key = {
            (r['sample_id'], r['chrom_norm'], int(r['start']), int(r['end']), r['cnv_type_norm']): (int(r['truth_label']), int(r['_label_row_id']))
            for _, r in labels_subset.iterrows()
        }
        for f_idx in merged.index[unmatched_mask]:
            row = merged.loc[f_idx]
            for s_shift in (-1, 1):
                hit = lbl_by_key.get((row['sample_id'], row['chrom_norm'], int(row['start']) + s_shift, int(row['end']), row['cnv_type_norm']))
                if hit is not None:
                    merged.at[f_idx, 'truth_label'] = hit[0]
                    merged.at[f_idx, '_label_row_id'] = hit[1]
                    break

    exact_match_count = int(merged['truth_label'].notna().sum())
    probe_match_count = 0

    unmatched_idx = merged.index[merged['truth_label'].isna()].tolist()
    if unmatched_idx:
        probes = _load_probes(probes_bed) if (probes_bed and os.path.exists(probes_bed)) else None
        probe_indices = _build_probe_indices(probes) if probes is not None else None
        used_exact_label_ids = set(
            merged.loc[merged['truth_label'].notna(), '_label_row_id']
            .dropna()
            .astype(int)
            .tolist()
        )
        probe_cache = {}
        lbl_by_sample_chrom = {}
        for _, lbl in labels.iterrows():
            lid = int(lbl['_label_row_id'])
            if lid in used_exact_label_ids:
                continue
            lbl_by_sample_chrom.setdefault((lbl['sample_id'], lbl['chrom_norm'], lbl['cnv_type_norm']), []).append(lbl)

        candidates = []
        for f_idx in unmatched_idx:
            feat = merged.loc[f_idx]
            f_s0 = max(0, int(feat['start']) - 1)
            f_e0 = max(f_s0 + 1, int(feat['end']))
            f_len = max(1, f_e0 - f_s0)
            lbl_candidates = lbl_by_sample_chrom.get((feat['sample_id'], feat['chrom_norm'], feat['cnv_type_norm']), [])
            if not lbl_candidates:
                continue

            f_probe_ids = None
            if probes is not None:
                f_key = (feat['chrom_norm'], f_s0, f_e0)
                if f_key not in probe_cache:
                    probe_cache[f_key] = _probe_ids_for_interval(feat['chrom_norm'], f_s0, f_e0, probes, probe_indices)
                f_probe_ids = probe_cache[f_key]

            for lbl in lbl_candidates:
                l_s0 = max(0, int(lbl['start']))
                l_e0 = max(l_s0 + 1, int(lbl['end']))
                l_len = max(1, l_e0 - l_s0)
                bp_overlap = _overlap_len(f_s0, f_e0, l_s0, l_e0)
                if bp_overlap <= 0:
                    continue

                shared_probes = 0
                if probes is not None and f_probe_ids:
                    l_key = (lbl['chrom_norm'], l_s0, l_e0)
                    if l_key not in probe_cache:
                        probe_cache[l_key] = _probe_ids_for_interval(lbl['chrom_norm'], l_s0, l_e0, probes, probe_indices)
                    shared_probes = len(f_probe_ids & probe_cache[l_key])

                ro_feat = bp_overlap / float(f_len)
                ro_lbl = bp_overlap / float(l_len)
                matched = False
                if probes is not None:
                    matched = (shared_probes >= min_shared_probes)
                else:
                    matched = (ro_feat >= 0.5 and (l_len >= f_len or ro_lbl >= 0.5))

                if matched:
                    candidates.append((
                        shared_probes,
                        bp_overlap,
                        f_idx,
                        int(lbl['_label_row_id']),
                        int(lbl['truth_label']),
                    ))

        candidates.sort(reverse=True)
        used_features = set()
        used_labels = set(used_exact_label_ids)
        for _, _, f_idx, label_row_id, truth_label in candidates:
            if f_idx in used_features:
                continue
            if not label_unmatched_as_negative and label_row_id in used_labels:
                continue
            merged.at[f_idx, 'truth_label'] = truth_label
            merged.at[f_idx, '_label_row_id'] = label_row_id
            used_features.add(f_idx)
            used_labels.add(label_row_id)
            probe_match_count += 1

    if label_unmatched_as_negative:
        merged['truth_label'] = merged['truth_label'].fillna(0)
    else:
        merged = merged[merged['truth_label'].notna()].copy()

    merged['truth_label'] = merged['truth_label'].astype(int)
    merged = merged.drop(columns=['chrom_norm', 'cnv_type_norm', '_label_row_id'], errors='ignore')
    return merged, exact_match_count, probe_match_count


def validate_min_callers(caller_columns):
    """Raise ValueError when fewer than MIN_CALLERS_FOR_TRAINING callers are present."""
    if len(caller_columns) < MIN_CALLERS_FOR_TRAINING:
        raise ValueError(
            f"At least {MIN_CALLERS_FOR_TRAINING} CNV callers are required for "
            f"training the classifier (concordance features are not meaningful "
            f"with fewer callers). "
            f"Found {len(caller_columns)} caller column(s): {list(caller_columns)}. "
            f"Supported callers: {list(SUPPORTED_CALLERS)}."
        )


def prepare_training_data(raw_df, num_callers=7):
    """
    Prepares the features dataframe for ML training.
    Restricts caller detection strictly to the 7 explicit SUPPORTED_CALLERS flags (AUD-113).
    """
    named_caller_cols = [c for c in EXPLICIT_CALLER_COLS if c in raw_df.columns]

    if named_caller_cols:
        validate_min_callers(named_caller_cols)
        return raw_df

    # Legacy path: raw SURVIVOR/Truvari output with a supp_vec column.
    if 'supp_vec' not in raw_df.columns:
        validate_min_callers([])
    validate_min_callers([f'caller_{i}_flag' for i in range(num_callers)])
    caller_flags = raw_df['supp_vec'].apply(lambda x: pd.Series(list(str(x))))
    caller_flags.columns = [f'caller_{i}_flag' for i in range(num_callers)]
    caller_flags = caller_flags.astype(int)

    feature_df = pd.concat([raw_df.drop(columns=['supp_vec']), caller_flags], axis=1)
    return feature_df


def build_validation_model(y_train, classifier='catboost', random_state=42):
    """
    Initializes a class-imbalance-weighted classifier (CatBoost or XGBoost) without
    pre-CV SMOTE leakage or SMOTE + scale_pos_weight double-weighting.
    """
    n_pos = int((y_train == 1).sum())
    n_neg = int((y_train == 0).sum())
    scale_weight = float(n_neg) / float(n_pos) if n_pos > 0 else 1.0

    if classifier.lower() == 'catboost':
        if not CATBOOST_AVAILABLE:
            raise ImportError("catboost is not installed. Please install catboost or specify --classifier xgboost.")
        return CatBoostClassifier(
            iterations=500,
            depth=6,
            learning_rate=0.05,
            scale_pos_weight=scale_weight,
            nan_mode='Min',
            random_seed=random_state,
            verbose=0,
        )
    return xgb.XGBClassifier(
        n_estimators=500,
        max_depth=4,
        learning_rate=0.05,
        scale_pos_weight=scale_weight,
        random_state=random_state,
        missing=np.nan,
        eval_metric='logloss',
    )


def cross_validate_patient_grouped_oof(X, y, groups, classifier='catboost', n_splits=5):
    """
    Performs zero-leakage patient-grouped cross-validation (StratifiedGroupKFold / GroupKFold),
    returning out-of-fold decision scores, out-of-fold SHAP matrix, and per-fold F1/AP scores.
    """
    groups_arr = np.asarray(groups, dtype=str)
    y_arr = np.asarray(y, dtype=int)
    n_groups = len(np.unique(groups_arr))
    pos_groups = len(np.unique(groups_arr[y_arr == 1]))

    if n_groups >= 2:
        k = min(n_splits, n_groups)
        if StratifiedGroupKFold is not None and pos_groups >= 2:
            k = min(k, pos_groups) if pos_groups < n_splits else k
            splitter = StratifiedGroupKFold(n_splits=max(2, k), shuffle=True, random_state=42)
            splits = list(splitter.split(X, y_arr, groups=groups_arr))
        else:
            splitter = GroupKFold(n_splits=k)
            splits = list(splitter.split(X, y_arr, groups=groups_arr))
    else:
        k = max(2, min(n_splits, int((y_arr == 1).sum()), int((y_arr == 0).sum())))
        splitter = StratifiedKFold(n_splits=k, shuffle=True, random_state=42)
        splits = list(splitter.split(X, y_arr))

    oof_scores = np.zeros(len(y_arr), dtype=float)
    oof_shap = np.zeros((len(y_arr), X.shape[1]), dtype=float)
    f1_scores = []
    ap_scores = []

    for fold_idx, (tr_idx, va_idx) in enumerate(splits):
        if n_groups >= 2:
            leak = set(groups_arr[tr_idx]).intersection(set(groups_arr[va_idx]))
            if leak:
                raise RuntimeError(f"Patient leakage detected in CV fold {fold_idx}: {leak}")

        X_tr, y_tr = X.iloc[tr_idx], y_arr[tr_idx]
        X_va, y_va = X.iloc[va_idx], y_arr[va_idx]

        if len(np.unique(y_tr)) < 2:
            oof_scores[va_idx] = 1.0 if int((y_tr == 1).sum()) > 0 else 0.0
            continue

        fold_model = build_validation_model(y_tr, classifier=classifier, random_state=42 + fold_idx)
        fold_model.fit(X_tr, y_tr)
        va_score = fold_model.predict_proba(X_va)[:, 1]
        oof_scores[va_idx] = va_score

        if CATBOOST_AVAILABLE and isinstance(fold_model, CatBoostClassifier):
            va_pool = Pool(X_va)
            oof_shap[va_idx, :] = fold_model.get_feature_importance(va_pool, type='ShapValues')[:, :-1]
        else:
            dmat = xgb.DMatrix(X_va, feature_names=list(X.columns))
            oof_shap[va_idx, :] = fold_model.get_booster().predict(dmat, pred_contribs=True)[:, :-1]

        if len(np.unique(y_va)) > 1:
            f1_scores.append(float(f1_score(y_va, (va_score >= 0.5).astype(int), zero_division=0)))
            ap_scores.append(float(average_precision_score(y_va, va_score)))

    print(f"Patient-grouped OOF F1 scores ({len(splits)} folds): {f1_scores}")
    print(f"Mean OOF F1 score: {np.mean(f1_scores) if f1_scores else 0.0:.4f}")
    print(f"Mean OOF PR-AUC (AP): {np.mean(ap_scores) if ap_scores else 0.0:.4f}")
    return oof_scores, oof_shap



def _write_line_plot_svg(path, x_values, y_values, title, x_label, y_label, add_diagonal=False):
    width = 800
    height = 600
    margin_left = 80
    margin_right = 40
    margin_top = 60
    margin_bottom = 70
    plot_w = width - margin_left - margin_right
    plot_h = height - margin_top - margin_bottom

    x_arr = np.asarray(x_values, dtype=float)
    y_arr = np.asarray(y_values, dtype=float)
    x_min = float(np.nanmin(x_arr))
    x_max = float(np.nanmax(x_arr))
    y_min = 0.0
    y_max = 1.0

    if x_max == x_min:
        x_max = x_min + 1.0

    def sx(v):
        return margin_left + ((float(v) - x_min) / (x_max - x_min)) * plot_w

    def sy(v):
        return margin_top + (1.0 - ((float(v) - y_min) / (y_max - y_min))) * plot_h

    points = " ".join(f"{sx(x):.2f},{sy(y):.2f}" for x, y in zip(x_arr, y_arr))
    diag = (
        f'<line x1="{sx(x_min):.2f}" y1="{sy(y_min):.2f}" x2="{sx(x_max):.2f}" '
        f'y2="{sy(y_max):.2f}" stroke="#999" stroke-width="1.5" stroke-dasharray="6 6" />'
        if add_diagonal else ""
    )

    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect x="0" y="0" width="{width}" height="{height}" fill="white" />
  <text x="{width / 2:.1f}" y="30" text-anchor="middle" font-size="22" font-family="Arial">{title}</text>
  <line x1="{margin_left}" y1="{height - margin_bottom}" x2="{width - margin_right}" y2="{height - margin_bottom}" stroke="#000" stroke-width="2" />
  <line x1="{margin_left}" y1="{margin_top}" x2="{margin_left}" y2="{height - margin_bottom}" stroke="#000" stroke-width="2" />
  {diag}
  <polyline points="{points}" fill="none" stroke="#1f77b4" stroke-width="3" />
  <text x="{width / 2:.1f}" y="{height - 20}" text-anchor="middle" font-size="16" font-family="Arial">{x_label}</text>
  <text x="20" y="{height / 2:.1f}" text-anchor="middle" font-size="16" font-family="Arial" transform="rotate(-90 20,{height / 2:.1f})">{y_label}</text>
</svg>
"""
    with open(path, 'w') as fh:
        fh.write(svg)


def _write_shap_bar_svg(path, feature_names, mean_abs_shap, top_n=20):
    order = np.argsort(mean_abs_shap)[::-1][:top_n]
    names = [feature_names[i] for i in order]
    vals = [float(mean_abs_shap[i]) for i in order]

    width = 1000
    row_h = 26
    margin_top = 60
    margin_bottom = 30
    margin_left = 320
    margin_right = 60
    plot_w = width - margin_left - margin_right
    height = margin_top + margin_bottom + row_h * max(1, len(names))
    max_v = max(vals) if vals else 1.0

    bars = []
    labels = []
    for idx, (name, value) in enumerate(zip(names, vals)):
        y = margin_top + idx * row_h
        bar_w = (value / max_v) * plot_w if max_v > 0 else 0
        bars.append(
            f'<rect x="{margin_left}" y="{y + 4}" width="{bar_w:.2f}" height="16" fill="#d62728" />'
        )
        labels.append(
            f'<text x="{margin_left - 8}" y="{y + 17}" text-anchor="end" font-size="12" font-family="Arial">{name}</text>'
        )
        labels.append(
            f'<text x="{margin_left + bar_w + 6:.2f}" y="{y + 17}" text-anchor="start" font-size="11" font-family="Arial">{value:.4f}</text>'
        )

    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect x="0" y="0" width="{width}" height="{height}" fill="white" />
  <text x="{width / 2:.1f}" y="30" text-anchor="middle" font-size="22" font-family="Arial">SHAP summary (mean |value|)</text>
  <line x1="{margin_left}" y1="{margin_top - 10}" x2="{margin_left}" y2="{height - margin_bottom}" stroke="#000" stroke-width="1" />
  {''.join(bars)}
  {''.join(labels)}
</svg>
"""
    with open(path, 'w') as fh:
        fh.write(svg)


def _write_shap_beeswarm_svg(path, feature_names, shap_values, top_n=10, max_points_per_feature=300):
    mean_abs = np.mean(np.abs(shap_values), axis=0)
    order = np.argsort(mean_abs)[::-1][:top_n]
    selected_names = [feature_names[i] for i in order]
    selected_shap = shap_values[:, order]

    width = 1000
    row_h = 40
    margin_top = 70
    margin_bottom = 40
    margin_left = 260
    margin_right = 60
    plot_w = width - margin_left - margin_right
    height = margin_top + margin_bottom + row_h * max(1, len(selected_names))

    x_abs_max = float(np.max(np.abs(selected_shap))) if selected_shap.size else 1.0
    if x_abs_max == 0:
        x_abs_max = 1.0

    def sx(v):
        return margin_left + ((float(v) + x_abs_max) / (2.0 * x_abs_max)) * plot_w

    circles = []
    labels = []
    rng = np.random.default_rng(42)
    for i, name in enumerate(selected_names):
        y_center = margin_top + i * row_h + row_h / 2
        row_vals = selected_shap[:, i]
        if len(row_vals) > max_points_per_feature:
            idx = np.linspace(0, len(row_vals) - 1, max_points_per_feature, dtype=int)
            row_vals = row_vals[idx]
        jitters = rng.uniform(-10, 10, size=len(row_vals))
        for val, jitter in zip(row_vals, jitters):
            circles.append(
                f'<circle cx="{sx(val):.2f}" cy="{(y_center + jitter):.2f}" r="2.5" fill="#1f77b4" fill-opacity="0.55" />'
            )
        labels.append(
            f'<text x="{margin_left - 8}" y="{y_center + 4:.2f}" text-anchor="end" font-size="12" font-family="Arial">{name}</text>'
        )

    x_zero = sx(0.0)
    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect x="0" y="0" width="{width}" height="{height}" fill="white" />
  <text x="{width / 2:.1f}" y="30" text-anchor="middle" font-size="22" font-family="Arial">SHAP beeswarm (top features)</text>
  <line x1="{x_zero:.2f}" y1="{margin_top - 12}" x2="{x_zero:.2f}" y2="{height - margin_bottom}" stroke="#666" stroke-width="1.5" stroke-dasharray="4 4" />
  {''.join(circles)}
  {''.join(labels)}
  <text x="{width / 2:.1f}" y="{height - 10}" text-anchor="middle" font-size="16" font-family="Arial">SHAP value</text>
</svg>
"""
    with open(path, 'w') as fh:
        fh.write(svg)

def main():
    """Entry point for command-line invocation from Nextflow or the shell.

    Usage
    -----
    python train_xgboost.py \\
        --features_dir  ./out_FEATURES \\
        --truth_labels  truth_labels.tsv \\
        [--output_model  cnv_model.json] \\
        [--output_report training_report.txt]

    The ``features_dir`` is searched recursively for files matching
    ``*_features.tsv`` (the output pattern of ``feature_extraction.py``).

    The ``truth_labels`` TSV must contain at minimum the columns:
        sample_id, chrom, start, end, cnv_type, truth_label
    where ``truth_label`` is 1 for a true CNV and 0 for a false positive.
    """
    parser = argparse.ArgumentParser(
        description='Train an XGBoost classifier on CNV feature matrices.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        '--features_dir', required=True,
        help='Directory (searched recursively) containing *_features.tsv files '
             'produced by feature_extraction.py.',
    )
    parser.add_argument(
        '--truth_labels', required=True,
        help='TSV file with columns: sample_id, chrom, start, end, cnv_type, truth_label.',
    )
    parser.add_argument(
        '--probes_bed', default=None,
        help='Optional capture-target BED (CHR, START, END). When provided, '
             'unmatched feature/truth rows are additionally matched by shared probes.',
    )
    parser.add_argument(
        '--min_shared_probes', type=int, default=1,
        help='Minimum number of shared probes required for fallback probe-overlap matching.',
    )
    parser.add_argument(
        '--output_model', default='cnv_model.json',
        help='Output path for the trained XGBoost model (XGBoost JSON format).',
    )
    parser.add_argument(
        '--output_report', default='training_report.txt',
        help='Output path for the training metrics report.',
    )
    parser.add_argument(
        '--output_roc_plot', default='roc_curve.svg',
        help='Output path for ROC curve plot (SVG).',
    )
    parser.add_argument(
        '--output_pr_plot', default='pr_curve.svg',
        help='Output path for precision-recall curve plot (SVG).',
    )
    parser.add_argument(
        '--output_roc_data', default='roc_curve.tsv',
        help='Output path for ROC curve points TSV.',
    )
    parser.add_argument(
        '--output_pr_data', default='pr_curve.tsv',
        help='Output path for precision-recall curve points TSV.',
    )
    parser.add_argument(
        '--output_shap_values', default='shap_values.tsv',
        help='Output path for per-sample SHAP values TSV.',
    )
    parser.add_argument(
        '--output_shap_summary_plot', default='shap_summary_bar.svg',
        help='Output path for SHAP summary bar plot (SVG).',
    )
    parser.add_argument(
        '--output_shap_beeswarm_plot', default='shap_summary_beeswarm.svg',
        help='Output path for SHAP beeswarm plot (SVG).',
    )
    parser.add_argument(
        '--classifier', default='catboost', choices=['catboost', 'xgboost'],
        help='Machine learning classifier architecture to train (catboost or xgboost; default: catboost).',
    )
    parser.add_argument(
        '--map_file', '--map-file', default=None,
        help='Optional sample ID mapping file (raw_id mapped_id) for harmonising sample IDs.',
    )
    parser.add_argument(
        '--shap_top_features', type=int, default=20,
        help='Number of top features to include in SHAP summary plots.',
    )
    args = parser.parse_args()
    if args.min_shared_probes < 1:
        sys.exit('ERROR: --min_shared_probes must be >= 1')

    # ── 1. Load all feature TSV files ─────────────────────────────────────────
    tsv_files = sorted(
        glob.glob(os.path.join(args.features_dir, '**', '*_features.tsv'), recursive=True)
    )
    if not tsv_files:
        tsv_files = sorted(glob.glob(os.path.join(args.features_dir, '*_features.tsv')))

    if not tsv_files:
        sys.exit(
            f"ERROR: No '*_features.tsv' files found in '{args.features_dir}'. "
            "Ensure the feature_extraction workflow completed successfully."
        )

    dfs = [pd.read_csv(f, sep='\t') for f in tsv_files]
    features_df = pd.concat(dfs, ignore_index=True)

    # Apply optional sample ID map (AUD-030)
    id_map = {}
    if args.map_file and os.path.exists(args.map_file):
        with open(args.map_file, 'r', encoding='utf-8', errors='replace') as mf:
            for line in mf:
                parts = line.strip().split()
                if len(parts) >= 2:
                    id_map[parts[0]] = parts[1]
        if id_map:
            features_df['sample_id'] = features_df['sample_id'].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))

    # ── 2. Load and validate truth labels ────────────────────────────────────
    labels_df = load_truth_labels_table(args.truth_labels)
    required_cols = {'sample_id', 'chrom', 'start', 'end', 'cnv_type', 'truth_label'}
    missing_cols = required_cols - set(labels_df.columns)
    if missing_cols:
        sys.exit(
            f"ERROR: truth_labels file is missing required columns: {missing_cols}"
        )
    if id_map:
        labels_df['sample_id'] = labels_df['sample_id'].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))

    # ── 3. Merge features with truth labels ──────────────────────────────────
    merged, exact_match_count, probe_match_count = merge_features_with_truth_labels(
        features_df,
        labels_df[['sample_id', 'chrom', 'start', 'end', 'cnv_type', 'truth_label']],
        probes_bed=args.probes_bed,
        min_shared_probes=args.min_shared_probes,
    )

    if merged.empty:
        sys.exit(
            "ERROR: No matching records found after joining features with truth labels. "
            "Check that sample_id / chrom / start / end / cnv_type values align. "
            "If CNV coordinates differ, provide --probes_bed to enable probe-overlap matching."
        )

    y = merged['truth_label']
    X_raw = merged.drop(columns=['truth_label'])

    # prepare_training_data validates caller columns and handles legacy supp_vec
    X_raw = prepare_training_data(X_raw)

    # Drop identifiers, raw genomic coordinates, chromosomal encodings, capture-biased flags,
    # pathogenicity priors, and exact collinear duplicate aliases (AUD-030, AUD-113).
    excluded_cols = [
        c for c in (
            'sample_id', 'chrom', 'chrom_encoded', 'start', 'end', 'cnv_type', 'cnv_type_norm',
            'is_precise', 'is_sv_refined', 'strvctvre', 'strvctvre_score',
            'phen2gene_score', 'biological_priority_score',
            'is_gcnv', 'number_of_callers', 'bin_weight', 'depth_ratio',
        ) if c in X_raw.columns
    ]
    sample_groups = merged['sample_id'].astype(str)
    X = X_raw.drop(columns=excluded_cols).select_dtypes(include=[np.number])
    # Drop constant / all-NaN dead columns (e.g., unused caller columns)
    non_const = [c for c in X.columns if X[c].dropna().nunique() > 1]
    if non_const:
        X = X[non_const]

    # ── 4. Patient-grouped Out-of-Fold CV (zero leakage) & deployment model fit ─
    y_score, shap_values = cross_validate_patient_grouped_oof(
        X, y, groups=sample_groups, classifier=args.classifier, n_splits=5
    )

    model = build_validation_model(y, classifier=args.classifier, random_state=42)
    model.fit(X, y)

    # ── 5. Persist the trained deployment model ───────────────────────────────
    if hasattr(model, 'save_model'):
        try:
            model.save_model(args.output_model, format="json" if args.output_model.endswith(".json") else "cbm")
        except TypeError:
            model.save_model(args.output_model)

    # ── 6. Out-of-Fold Evaluation curves (ROC / PR) ──────────────────────────
    fpr, tpr, roc_thresholds = roc_curve(y, y_score)
    precision, recall, pr_thresholds = precision_recall_curve(y, y_score)
    roc_auc = auc(fpr, tpr)
    pr_auc = average_precision_score(y, y_score)

    pd.DataFrame({
        'fpr': fpr,
        'tpr': tpr,
        'threshold': roc_thresholds,
    }).to_csv(args.output_roc_data, sep='\t', index=False)

    pr_thresholds_padded = np.append(pr_thresholds, np.nan)
    pd.DataFrame({
        'recall': recall,
        'precision': precision,
        'threshold': pr_thresholds_padded,
    }).to_csv(args.output_pr_data, sep='\t', index=False)

    _write_line_plot_svg(
        args.output_roc_plot,
        fpr,
        tpr,
        title=f'Out-of-Fold ROC curve (AUC={roc_auc:.4f})',
        x_label='False positive rate',
        y_label='True positive rate',
        add_diagonal=True,
    )
    _write_line_plot_svg(
        args.output_pr_plot,
        recall,
        precision,
        title=f'Out-of-Fold Precision-Recall curve (AUPRC={pr_auc:.4f})',
        x_label='Recall',
        y_label='Precision',
    )

    # ── 7. Out-of-Fold SHAP values export and plotting ───────────────────────
    shap_df = pd.DataFrame(shap_values, columns=X.columns)
    shap_df.insert(0, 'sample_id', sample_groups.values)
    shap_df.to_csv(args.output_shap_values, sep='\t', index=False)

    mean_abs_shap = np.mean(np.abs(shap_values), axis=0)
    _write_shap_bar_svg(
        args.output_shap_summary_plot,
        list(X.columns),
        mean_abs_shap,
        top_n=max(1, args.shap_top_features),
    )
    _write_shap_beeswarm_svg(
        args.output_shap_beeswarm_plot,
        list(X.columns),
        shap_values,
        top_n=max(1, args.shap_top_features),
    )

    # ── 8. Write training report ──────────────────────────────────────────────
    n_pos = int(y.sum())
    n_neg = int((y == 0).sum())
    with open(args.output_report, 'w') as fh:
        fh.write(f"Classifier:                {args.classifier}\n")
        fh.write(f"Feature TSV files:         {len(tsv_files)}\n")
        fh.write(f"Training samples (calls):  {len(X)}\n")
        fh.write(f"Exact key matches:         {exact_match_count}\n")
        fh.write(f"Probe-overlap matches:     {probe_match_count}\n")
        fh.write(f"True CNVs  (label=1):      {n_pos}\n")
        fh.write(f"False CNVs (label=0):      {n_neg}\n")
        fh.write(f"ROC AUC:                   {roc_auc:.6f}\n")
        fh.write(f"PR AUC:                    {pr_auc:.6f}\n")
        fh.write(f"Feature columns:           {list(X.columns)}\n")
        fh.write(f"Model saved to:            {args.output_model}\n")
        fh.write(f"ROC plot:                  {args.output_roc_plot}\n")
        fh.write(f"PR plot:                   {args.output_pr_plot}\n")
        fh.write(f"ROC data:                  {args.output_roc_data}\n")
        fh.write(f"PR data:                   {args.output_pr_data}\n")
        fh.write(f"SHAP values:               {args.output_shap_values}\n")
        fh.write(f"SHAP summary plot:         {args.output_shap_summary_plot}\n")
        fh.write(f"SHAP beeswarm plot:        {args.output_shap_beeswarm_plot}\n")

    print(f"Model saved to {args.output_model}")
    print(f"Report written to {args.output_report}")


if __name__ == '__main__':
    main()

