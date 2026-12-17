#!/usr/bin/env python3
"""
=================================================================================================
MODULE: run_pangenome_catboost_ablation.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Native Nextflow (--workflow ablation) 8-Arm Linear vs. Pangenome CatBoost Ablation
=================================================================================================
Executes strictly leak-free, group-partitioned (family_id when supplied, else sample_id)
cross-validated CatBoost feature-arm ablations across paired Linear GRCh38 and HPRC Pangenome
Stage 10 feature TSV directories:

  Arm 0 : Linear All Non-PG         (all non-pg_* analytical features on linear BAMs)
  Arm 1 : PG Top-12 Recursive SHAP  (fold-nested RecursiveByShapValues top 12, non-PG)
  Arm 2 : PG Top-12 + 12 pg_*       (fold-nested top 12 non-PG + explicit graph features)
  Arm 3 : PG Concordance + Depth    (caller votes/scores + coverage log2 ratios)
  Arm 4 : PG Biophysical + QC       (GC/mappability/length/consensus-bed + sample QC omega)
  Arm 5 : PG All Non-PG             (identical feature contract to Arm 0 -> pure alignment lift)
  Arm 6 : PG All Non-PG + 12 pg_*   (full feature matrix -> additive explicit graph lift)
  Arm 7 : PG Standalone 12 pg_*     (graph alignment metadata alone)

Optionally evaluates a frozen cross-cohort CatBoost model (--zero-shot-model <.cbm>) strictly
out-of-sample on both Linear and Pangenome matrices.

All outputs are POPIA-clean (no raw participant accession lists emitted) and cryptographically
anchored with SHA-256 ordered feature-schema digests (AUD-028).
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import logging
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    matthews_corrcoef,
    roc_auc_score,
)

# Reuse canonical truth-labeling, overlap, polarity, and group-splitting helpers directly
BIN_DIR = str(Path(__file__).resolve().parent)
if BIN_DIR not in sys.path:
    sys.path.insert(0, BIN_DIR)

from train_predict_catboost import (  # noqa: E402
    _drop_constant_columns,
    _ensure_polarity_consistent_l2r,
    _make_group_splitter,
    _normalise_cnv_type,
    load_probes_lookup,
    load_truth_labels,
    map_calls_to_truth,
    run_recursive_shap_feature_selection,
)

# Non-feature identifiers, confounders, pathogenicity priors, and legacy collinear aliases
EXCLUDED_COLS = {
    "sample_id", "chrom", "chrom_encoded", "start", "end", "cnv_type_norm",
    "truth_label", "group_id",
    # Confounding / capture-biased / pathogenicity-prior columns quarantined under Pathway B
    "is_precise", "is_sv_refined", "strvctvre_score", "biological_priority_score",
    "strvctvre", "phen2gene_score", "acmg_score", "acmg_class",
    # Collinear legacy aliases (AUD-034)
    "is_gcnv", "number_of_callers", "bin_weight", "depth_ratio",
    # Local-only parity: remove cloud DRAGEN columns if all-constant/zero
}

# Prefixes defining the Arm 3 Concordance + Depth feature subset
CONCORDANCE_DEPTH_PREFIXES = (
    "is_", "qual_norm_", "caller_count", "n_callers", "support", "best_tool",
    "mean_qual", "max_qual", "std_qual", "l2r", "log2_ratio", "rd_ratio",
    "polarity_consistent_l2r", "cnvkit_", "exomedepth_", "gcnv_", "canoes_",
    "clamms_", "xhmm_", "cnv_type",
)

# Substrings defining the Arm 4 Biophysical + Sample QC feature subset
BIOPHYS_QC_KEYWORDS = (
    "gc", "mappab", "segdup", "length", "svlen", "span", "probe", "exon",
    "target", "consensus", "poor_target", "sample_penalty", "sample_qc", "omega",
    "flank",
)


def sha256_schema(cols: List[str]) -> str:
    """Compute a deterministic SHA-256 fingerprint over an ordered list of feature column names."""
    # Join column names with newlines so column reordering always changes the resulting digest.
    return hashlib.sha256("\n".join(cols).encode("utf-8")).hexdigest()


def load_feature_dir(feat_dir: str) -> pd.DataFrame:
    """Recursively load and concatenate all non-empty *_features.tsv files from feat_dir."""
    # Support both nested per-sample subdirectories and flat feature directories
    pattern = os.path.join(feat_dir, "**", "*_features.tsv")
    files = sorted(glob.glob(pattern, recursive=True))
    if not files:
        files = sorted(glob.glob(os.path.join(feat_dir, "*_features.tsv")))
    # Abort early if the supplied feature directory yields no Stage 10 TSV artefacts.
    if not files:
        raise FileNotFoundError(f"No *_features.tsv files found under '{feat_dir}'.")
    # Skip zero-byte files cleanly while raising if every discovered file is empty
    frames = []
    for f in files:
        if os.path.getsize(f) == 0:
            continue
        df = pd.read_csv(f, sep="\t", low_memory=False)
        if not df.empty:
            frames.append(df)
    if not frames:
        raise ValueError(f"All {len(files)} feature TSVs under '{feat_dir}' were empty.")
    # Concatenate all per-sample tables and strip whitespace around sample identifiers.
    out = pd.concat(frames, ignore_index=True)
    out["sample_id"] = out["sample_id"].astype(str).str.strip()
    return out


def load_id_map(map_path: Optional[str]) -> Dict[str, str]:
    """Load a whitespace-delimited two-column sample ID translation dictionary."""
    # Return an empty mapping cleanly when no optional ID translation file was supplied.
    mapping: Dict[str, str] = {}
    if not map_path or not os.path.exists(map_path):
        return mapping
    # Parse non-comment two-column lines into a source -> target sample ID dictionary.
    with open(map_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                mapping[parts[0].strip()] = parts[1].strip()
    return mapping


def apply_id_map_safely(
    truth_df: pd.DataFrame,
    target_ids: set,
    map_path: Optional[str],
    label: str = "cohort",
) -> pd.DataFrame:
    """Remap truth sample_id only when forward or reverse map strictly improves ID overlap."""
    # Copy truth_df and normalise sample_id strings before testing any mapping direction.
    out = truth_df.copy()
    raw_ids = out["sample_id"].astype(str).str.strip()
    out["sample_id"] = raw_ids
    fwd = load_id_map(map_path)
    if not fwd or out.empty or not target_ids:
        return out
    # Compare direct, forward-mapped, and reverse-mapped ID intersection counts
    rev = {v: k for k, v in fwd.items()}
    direct_n = len(set(raw_ids) & target_ids)
    fwd_series = raw_ids.map(lambda s: fwd.get(s, s))
    rev_series = raw_ids.map(lambda s: rev.get(s, s))
    fwd_n = len(set(fwd_series) & target_ids)
    rev_n = len(set(rev_series) & target_ids)
    # Apply remapping only when it strictly increases overlap with observed feature sample IDs
    if fwd_n > direct_n and fwd_n >= rev_n:
        logging.info(
            f"[ID-MAP:{label}] Applied forward mapping (overlap {direct_n} -> {fwd_n} sample IDs)."
        )
        out["sample_id"] = fwd_series
    elif rev_n > direct_n:
        # Handle maps supplied in reverse column order automatically when overlap improves.
        logging.info(
            f"[ID-MAP:{label}] Applied reverse mapping (overlap {direct_n} -> {rev_n} sample IDs)."
        )
        out["sample_id"] = rev_series
    else:
        # Preserve original truth sample IDs if neither mapping direction improves matching.
        logging.info(
            f"[ID-MAP:{label}] Kept direct truth sample IDs (overlap={direct_n}; "
            f"fwd={fwd_n}, rev={rev_n} did not improve overlap)."
        )
    return out


def load_family_map(fam_path: Optional[str]) -> Dict[str, str]:
    """Read optional sample_id -> family_id map (2-col TSV/whitespace or 6-col PLINK .ped)."""
    # Default to an empty dictionary so unmapped samples fall back to sample-level grouping.
    fmap: Dict[str, str] = {}
    if not fam_path or not os.path.exists(fam_path):
        return fmap
    # PLINK .ped puts FamilyID in column 0 and IndividualID in column 1 (reverse of sample->family TSV)
    is_ped = fam_path.lower().endswith(".ped")
    with open(fam_path, "r", encoding="utf-8", errors="replace") as fh:
        for idx, line in enumerate(fh):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 2:
                continue
            # Skip optional header rows matching common pedigree or sample-map column titles.
            if idx == 0 and parts[0].lower() in ("sample", "sample_id", "fid", "family_id", "iid"):
                continue
            if is_ped:
                fid, iid = parts[0].strip(), parts[1].strip()
                fmap[iid] = fid
            else:
                sid, fid = parts[0].strip(), parts[1].strip()
                fmap[sid] = fid
    return fmap


def prepare_labelled_matrix(
    feat_dir: str,
    truth_df: pd.DataFrame,
    probes_lookup: Optional[dict],
    family_map: Dict[str, str],
    map_path: Optional[str] = None,
    label: str = "cohort",
) -> Tuple[pd.DataFrame, pd.Series, pd.Series, pd.Series]:
    """Load feature TSVs, align truth labels, enforce polarity-consistent L2R, and build (X, y, samples, groups)."""
    # Load all candidate feature rows and reconcile truth sample IDs before interval matching.
    raw_df = load_feature_dir(feat_dir)
    mapped_truth = apply_id_map_safely(
        truth_df, set(raw_df["sample_id"].astype(str).str.strip()), map_path, label=label
    )
    # Match candidate calls against gold-standard truth using canonical pipeline overlap logic
    merged = map_calls_to_truth(raw_df, mapped_truth, probes_lookup=probes_lookup)
    # Encode categorical DEL/DUP into binary numeric representation and ensure sign-consistent L2R
    if "cnv_type" in merged.columns and not pd.api.types.is_numeric_dtype(merged["cnv_type"]):
        merged["cnv_type"] = merged["cnv_type_norm"].map({"DEL": 0.0, "DUP": 1.0})
    _ensure_polarity_consistent_l2r(merged)

    # Drop excluded identifiers/confounders and retain numeric features only for CatBoost
    cand_cols = [c for c in merged.columns if c not in EXCLUDED_COLS]
    X = merged[cand_cols].select_dtypes(include=[np.number]).copy()
    # Coerce missing truth indicators to negative (0) and extract string sample identifiers.
    y = merged["truth_label"].fillna(0).astype(int)
    sids = merged["sample_id"].astype(str)
    # Map samples to family groups when a pedigree/family map exists to block familial leakage
    groups = sids.map(lambda s: family_map.get(s, s))
    return X, y, sids, groups


def compute_binary_metrics(y_true: np.ndarray, probs: np.ndarray, threshold: float = 0.5) -> Dict[str, Optional[float]]:
    """Compute discrimination (AU-ROC, PR-AUC), thresholded (F2, MCC), and calibration (Brier, ECE) metrics."""
    # Convert labels and probabilities to contiguous NumPy arrays for vectorised evaluation.
    y_t = np.asarray(y_true, dtype=int)
    p = np.asarray(probs, dtype=float)
    # Exclude NaN/Inf predictions (e.g. folds skipped due to single-class training splits)
    valid = np.isfinite(p)
    y_t, p = y_t[valid], p[valid]
    # Return explicit nulls rather than raising if fewer than two outcome classes remain.
    if len(y_t) == 0 or len(np.unique(y_t)) < 2:
        return {
            "n_candidates": int(len(y_t)),
            "n_pos": int((y_t == 1).sum()),
            "n_neg": int((y_t == 0).sum()),
            "auroc": None, "prauc": None, "f2": None, "mcc": None,
            "precision": None, "recall": None, "brier": None, "ece": None,
            "tp": 0, "fp": 0, "fn": 0, "tn": 0,
        }
    # Derive confusion counts and F2/MCC at the operating probability threshold
    pred = (p >= threshold).astype(int)
    tp = int(((pred == 1) & (y_t == 1)).sum())
    fp = int(((pred == 1) & (y_t == 0)).sum())
    fn = int(((pred == 0) & (y_t == 1)).sum())
    tn = int(((pred == 0) & (y_t == 0)).sum())
    # Guard zero denominators so degenerate operating points emit 0.0 instead of ZeroDivisionError.
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    # Compute F2 (beta=2) weighting recall fourfold over precision for clinical sensitivity.
    f2 = (5.0 * prec * rec) / (4.0 * prec + rec) if (4.0 * prec + rec) > 0 else 0.0
    mcc = float(matthews_corrcoef(y_t, pred)) if len(np.unique(pred)) > 1 else 0.0
    # 10-bin Expected Calibration Error (ECE) over uniform [0, 1] probability bins
    bins = np.linspace(0.0, 1.0, 11)
    ece = 0.0
    for b0, b1 in zip(bins[:-1], bins[1:]):
        # Include the closed right boundary (p == 1.0) in the final calibration bin.
        mask = (p >= b0) & (p <= b1 if b1 == 1.0 else p < b1)
        if mask.any():
            ece += (mask.sum() / len(p)) * abs(float(y_t[mask].mean()) - float(p[mask].mean()))
    # Package rounded discrimination, calibration, and raw confusion metrics for JSON/TSV export.
    return {
        "n_candidates": int(len(y_t)),
        "n_pos": int((y_t == 1).sum()),
        "n_neg": int((y_t == 0).sum()),
        "auroc": round(float(roc_auc_score(y_t, p)), 6),
        "prauc": round(float(average_precision_score(y_t, p)), 6),
        "f2": round(float(f2), 6),
        "mcc": round(float(mcc), 6),
        "precision": round(float(prec), 6),
        "recall": round(float(rec), 6),
        "brier": round(float(brier_score_loss(y_t, np.clip(p, 0.0, 1.0))), 6),
        "ece": round(float(ece), 6),
        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
    }


def run_cv_arm(
    X: pd.DataFrame,
    y: pd.Series,
    groups: pd.Series,
    feature_cols: List[str],
    n_folds: int,
    seed: int,
    threads: int,
    nested_shap_k: Optional[int] = None,
    append_cols: Optional[List[str]] = None,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """Run leak-free StratifiedGroupKFold CatBoost CV for one ablation arm and return OOF probabilities + importances."""
    # Import CatBoost lazily so pure data/helper unit tests do not require compiled binaries.
    from catboost import CatBoostClassifier

    # Initialise out-of-fold probability vector with NaN to mark any skipped degenerate folds.
    oof_probs = np.full(len(y), np.nan, dtype=float)
    imp_accum: Dict[str, List[float]] = {}
    # Partition by family/sample group so related samples never span train and validation folds
    splits = _make_group_splitter(y, groups, max_splits=n_folds, random_seed=seed)
    if not splits:
        return oof_probs, {}

    # Fit one model per outer CV fold and store strictly out-of-fold validation predictions.
    for fold_idx, (tr_idx, va_idx) in enumerate(splits):
        y_tr = y.iloc[tr_idx]
        # Skip folds whose training partition contains only one outcome class.
        if len(np.unique(y_tr)) < 2:
            continue
        base_cols = [c for c in feature_cols if c in X.columns]
        # Perform recursive SHAP feature selection strictly inside each training fold to prevent selection leakage
        if nested_shap_k is not None and len(base_cols) > nested_shap_k:
            chosen, _ = run_recursive_shap_feature_selection(
                X.iloc[tr_idx][base_cols],
                y_tr,
                groups.iloc[tr_idx],
                n_features=nested_shap_k,
                eval_metric="PRAUC",
                random_seed=seed + fold_idx,
            )
            fold_cols = list(chosen)
        else:
            fold_cols = list(base_cols)
        # Optionally append explicit graph features (Arm 2: Top-12 non-PG + 12 pg_*)
        if append_cols:
            for c in append_cols:
                if c in X.columns and c not in fold_cols:
                    fold_cols.append(c)

        # Drop zero-variance features on the training fold before computing class imbalance weighting
        fold_cols = _drop_constant_columns(X.iloc[tr_idx][fold_cols])
        if not fold_cols:
            continue
        # Balance positive minority variants via inverse prevalence weighting inside each fold.
        n_pos = int((y_tr == 1).sum())
        n_neg = int((y_tr == 0).sum())
        scale_w = float(n_neg) / float(n_pos) if n_pos > 0 else 1.0

        # Train balanced CatBoost GBDT with fixed hyperparameters across all ablation arms
        model = CatBoostClassifier(
            iterations=400,
            depth=6,
            learning_rate=0.05,
            l2_leaf_reg=3.0,
            scale_pos_weight=scale_w,
            eval_metric="PRAUC",
            nan_mode="Min",
            random_seed=seed + fold_idx,
            thread_count=max(1, threads),
            verbose=0,
        )
        # Fit on the training fold and score held-out validation candidates strictly out-of-fold.
        model.fit(X.iloc[tr_idx][fold_cols], y_tr)
        oof_probs[va_idx] = model.predict_proba(X.iloc[va_idx][fold_cols])[:, 1]

        # Accumulate per-fold feature importances for cross-fold mean ranking
        imps = model.get_feature_importance()
        for cname, val in zip(fold_cols, imps):
            imp_accum.setdefault(cname, []).append(float(val))

    # Average per-fold importances into a deterministic rounded dictionary.
    mean_imp = {k: round(float(np.mean(v)), 6) for k, v in imp_accum.items()}
    return oof_probs, mean_imp


def cluster_bootstrap_delta(
    y_a: np.ndarray,
    p_a: np.ndarray,
    g_a: np.ndarray,
    y_b: np.ndarray,
    p_b: np.ndarray,
    g_b: np.ndarray,
    n_boot: int,
    seed: int,
) -> Dict[str, Optional[float]]:
    """Cluster-level paired bootstrap across shared family/sample groups (B minus A)."""
    # Restrict resampling to groups evaluated in both arms so paired differences stay aligned
    shared_groups = sorted(set(map(str, g_a)) & set(map(str, g_b)))
    # Require at least three shared clusters before attempting bootstrap uncertainty intervals.
    if len(shared_groups) < 3 or n_boot <= 0:
        return {
            "n_shared_groups": len(shared_groups),
            "d_auroc": None, "d_auroc_ci_lo": None, "d_auroc_ci_hi": None, "p_auroc": None,
            "d_prauc": None, "d_prauc_ci_lo": None, "d_prauc_ci_hi": None, "p_prauc": None,
        }
    # Pre-index candidate positions per shared cluster to keep bootstrap resampling fast.
    idx_a = {grp: np.where(g_a == grp)[0] for grp in shared_groups}
    idx_b = {grp: np.where(g_b == grp)[0] for grp in shared_groups}

    # Compute point-estimate metrics on the full OOF predictions before bootstrapping
    obs_a = compute_binary_metrics(y_a, p_a)
    obs_b = compute_binary_metrics(y_b, p_b)
    if obs_a["auroc"] is None or obs_b["auroc"] is None:
        return {
            "n_shared_groups": len(shared_groups),
            "d_auroc": None, "d_auroc_ci_lo": None, "d_auroc_ci_hi": None, "p_auroc": None,
            "d_prauc": None, "d_prauc_ci_lo": None, "d_prauc_ci_hi": None, "p_prauc": None,
        }

    # Draw n_boot paired cluster resamples with replacement across shared sample/family clusters
    rng = np.random.default_rng(seed)
    d_roc, d_pr = [], []
    n_g = len(shared_groups)
    for _ in range(n_boot):
        # Sample the exact same cluster indices for both arms to preserve paired variance reduction.
        draw = rng.integers(0, n_g, size=n_g)
        ia = np.concatenate([idx_a[shared_groups[i]] for i in draw])
        ib = np.concatenate([idx_b[shared_groups[i]] for i in draw])
        ya_s, pa_s = y_a[ia], p_a[ia]
        yb_s, pb_s = y_b[ib], p_b[ib]
        # Filter non-finite predictions and skip resamples collapsing to a single truth class.
        va, vb = np.isfinite(pa_s), np.isfinite(pb_s)
        ya_s, pa_s = ya_s[va], pa_s[va]
        yb_s, pb_s = yb_s[vb], pb_s[vb]
        if len(np.unique(ya_s)) < 2 or len(np.unique(yb_s)) < 2:
            continue
        # Store paired AU-ROC and PR-AUC gains (Arm B minus Arm A) for this bootstrap replicate.
        d_roc.append(float(roc_auc_score(yb_s, pb_s) - roc_auc_score(ya_s, pa_s)))
        d_pr.append(float(average_precision_score(yb_s, pb_s) - average_precision_score(ya_s, pa_s)))

    def _stats(arr: List[float], obs_delta: float) -> Tuple[Optional[float], Optional[float], Optional[float]]:
        """Compute percentile 95% CI and two-sided bootstrap p-value with +1 continuity correction."""
        # Require at least ten valid replicates before reporting percentile intervals or p-values.
        if len(arr) < 10:
            return None, None, None
        a = np.asarray(arr, dtype=float)
        lo, hi = float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))
        # Compute two-sided Phipson-Smyth (+1) bootstrap p-value testing H0: delta == 0.
        p_pos = (np.sum(a <= 0.0) + 1.0) / (len(a) + 1.0)
        p_neg = (np.sum(a >= 0.0) + 1.0) / (len(a) + 1.0)
        pval = float(min(1.0, 2.0 * min(p_pos, p_neg)))
        return round(lo, 6), round(hi, 6), round(pval, 6)

    # Summarise observed point differences alongside paired bootstrap 95% CIs and p-values.
    obs_d_roc = round(obs_b["auroc"] - obs_a["auroc"], 6)
    obs_d_pr = round(obs_b["prauc"] - obs_a["prauc"], 6)
    r_lo, r_hi, r_p = _stats(d_roc, obs_d_roc)
    p_lo, p_hi, p_p = _stats(d_pr, obs_d_pr)
    return {
        "n_shared_groups": len(shared_groups),
        "n_valid_boot": len(d_roc),
        "d_auroc": obs_d_roc, "d_auroc_ci_lo": r_lo, "d_auroc_ci_hi": r_hi, "p_auroc": r_p,
        "d_prauc": obs_d_pr, "d_prauc_ci_lo": p_lo, "d_prauc_ci_hi": p_hi, "p_prauc": p_p,
    }


def eval_zero_shot(model_path: str, X: pd.DataFrame, y: pd.Series) -> Dict[str, object]:
    """Evaluate a frozen external CatBoost .cbm model out-of-sample with strict column alignment."""
    # Load the frozen CatBoost binary and inspect its embedded ordered feature contract.
    from catboost import CatBoostClassifier

    model = CatBoostClassifier()
    model.load_model(model_path)
    feat_names = list(model.feature_names_ or [])
    if not feat_names:
        return {"error": "Frozen model has empty feature_names_."}
    # Align columns in the exact frozen feature order, filling absent columns with NaN for CatBoost nan_mode
    X_aligned = pd.DataFrame(index=X.index)
    missing = []
    for fn in feat_names:
        if fn in X.columns:
            X_aligned[fn] = pd.to_numeric(X[fn], errors="coerce")
        else:
            X_aligned[fn] = np.nan
            missing.append(fn)
    # Predict probabilities and attach schema audit metadata (AUD-028)
    probs = model.predict_proba(X_aligned[feat_names])[:, 1]
    res = compute_binary_metrics(y.to_numpy(), probs)
    res["n_model_features"] = len(feat_names)
    res["n_missing_features"] = len(missing)
    res["missing_features"] = missing
    res["schema_sha256"] = sha256_schema(feat_names)
    return res


def main() -> None:
    """CLI entrypoint orchestrating the 8-arm linear vs pangenome CatBoost ablation and reporting."""
    # Parse command-line inputs, cross-validation parameters, and output paths
    parser = argparse.ArgumentParser(description="Native Nextflow 8-arm Linear vs. Pangenome CatBoost Ablation.")
    parser.add_argument("--cohort-name", default="Cohort", help="Cohort display name (e.g. 1KGP_AFR_100).")
    parser.add_argument("--pangenome-features-dir", required=True, help="Directory of pangenome *_features.tsv files.")
    parser.add_argument("--linear-features-dir", default=None, help="Optional paired linear *_features.tsv directory.")
    parser.add_argument("--truth-bed", required=True, help="Truth labels TSV or headerless 5-col truth BED.")
    parser.add_argument("--probes-bed", default=None, help="Optional target capture probes BED.")
    parser.add_argument("--map-file", default=None, help="Optional truth->sample ID map file.")
    parser.add_argument("--family-map", default=None, help="Optional sample->family map TSV or PLINK .ped.")
    parser.add_argument("--zero-shot-model", default=None, help="Optional frozen CatBoost .cbm model for out-of-sample transfer eval.")
    parser.add_argument("--n-folds", type=int, default=5, help="Number of StratifiedGroupKFold splits (default: 5).")
    parser.add_argument("--bootstrap-n", type=int, default=1000, help="Paired cluster-bootstrap replicates (default: 1000).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    parser.add_argument("--threads", type=int, default=4, help="CatBoost CPU threads (default: 4).")
    parser.add_argument("--output-dir", default=".", help="Output directory.")
    parser.add_argument("--output-prefix", default="catboost_ablation", help="Output filename prefix.")
    args = parser.parse_args()

    # Configure structured INFO logging and ensure the destination output directory exists.
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
    os.makedirs(args.output_dir, exist_ok=True)

    # Load benchmark truth labels, optional exome probe index, and pedigree/family grouping map
    truth_df = load_truth_labels(args.truth_bed)
    probes_lookup = load_probes_lookup(args.probes_bed) if args.probes_bed else None
    family_map = load_family_map(args.family_map)

    # Build the labelled pangenome matrix and fail fast if zero truth positives overlap
    X_pg, y_pg, s_pg, g_pg = prepare_labelled_matrix(
        args.pangenome_features_dir, truth_df, probes_lookup, family_map,
        map_path=args.map_file, label="pangenome",
    )
    if int(y_pg.sum()) == 0:
        raise ValueError(
            f"Zero truth positives matched in pangenome matrix ({len(y_pg)} candidates across "
            f"{s_pg.nunique()} samples; truth rows={len(truth_df)}). Check sample ID namespace, "
            f"--map-file orientation, or chromosome prefixes."
        )
    # Separate explicit pangenome graph features (pg_*) from standard analytical features
    pg_cols = sorted(c for c in X_pg.columns if c.startswith("pg_"))
    non_pg_pg = sorted(c for c in X_pg.columns if not c.startswith("pg_"))

    # Optionally load paired linear GRCh38 feature matrix and enforce identical non-PG contract for Arm 0 vs Arm 5
    has_linear = bool(args.linear_features_dir and os.path.isdir(args.linear_features_dir))
    X_lin = y_lin = s_lin = g_lin = None
    shared_non_pg = list(non_pg_pg)
    if has_linear:
        X_lin, y_lin, s_lin, g_lin = prepare_labelled_matrix(
            args.linear_features_dir, truth_df, probes_lookup, family_map,
            map_path=args.map_file, label="linear",
        )
        # Abort immediately if truth-label matching fails on the paired linear cohort.
        if int(y_lin.sum()) == 0:
            raise ValueError(
                f"Zero truth positives matched in linear matrix ({len(y_lin)} candidates across "
                f"{s_lin.nunique()} samples; truth rows={len(truth_df)}). Check sample ID namespace, "
                f"--map-file orientation, or chromosome prefixes."
            )
        # Intersect non-PG features across both aligners so Arm 0 vs Arm 5 stays strictly apples-to-apples.
        non_pg_lin = sorted(c for c in X_lin.columns if not c.startswith("pg_"))
        shared_non_pg = sorted(set(non_pg_pg) & set(non_pg_lin))
        logging.info(f"Paired linear matrix loaded: {len(X_lin)} rows, {len(shared_non_pg)} shared non-PG features.")

    # Partition non-PG features into Concordance+Depth (Arm 3) and Biophysical+QC (Arm 4) groups
    conc_depth_cols = [c for c in non_pg_pg if c.startswith(CONCORDANCE_DEPTH_PREFIXES)]
    biophys_qc_cols = [c for c in non_pg_pg if any(k in c.lower() for k in BIOPHYS_QC_KEYWORDS)]

    # Initialise result accumulators and out-of-fold storage for downstream paired contrasts.
    arms_results = []
    oof_store: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    full_imp: Dict[str, float] = {}

    # Arm 0: Linear GRCh38 baseline using the exact shared non-PG feature set
    if has_linear and X_lin is not None and y_lin is not None and g_lin is not None:
        logging.info(f"Running Arm 0 (Linear All Non-PG, p={len(shared_non_pg)})...")
        p0, _ = run_cv_arm(X_lin, y_lin, g_lin, shared_non_pg, args.n_folds, args.seed, args.threads)
        m0 = compute_binary_metrics(y_lin.to_numpy(), p0)
        arms_results.append({
            "arm_id": "0", "arm_name": "Linear All Non-PG", "aligner": "linear",
            "n_features": len(shared_non_pg), "schema_sha256": sha256_schema(shared_non_pg), **m0,
        })
        oof_store["0"] = (y_lin.to_numpy(), p0, g_lin.to_numpy(dtype=str))

    # Define Arms 1-7 on the HPRC pangenome matrix to decompose alignment lift vs explicit pg_* lift
    pg_arm_specs = [
        ("1", "PG Top-12 Recursive SHAP (Non-PG)", non_pg_pg, 12, None),
        ("2", "PG Top-12 Non-PG + pg_*", non_pg_pg, 12, pg_cols),
        ("3", "PG Concordance + Depth", conc_depth_cols or non_pg_pg, None, None),
        ("4", "PG Biophysical + QC", biophys_qc_cols or non_pg_pg, None, None),
        ("5", "PG All Non-PG", shared_non_pg, None, None),
        ("6", "PG All Non-PG + pg_*", shared_non_pg + pg_cols, None, None),
    ]
    # Include the standalone pg_* arm only when explicit graph alignment features are present.
    if pg_cols:
        pg_arm_specs.append(("7", "PG Standalone pg_*", pg_cols, None, None))

    # Execute cross-validation for every pangenome ablation arm and store OOF predictions
    for aid, aname, fcols, shap_k, app_cols in pg_arm_specs:
        logging.info(f"Running Arm {aid} ({aname}, p_pool={len(fcols)}, append={len(app_cols or [])})...")
        pa, imps = run_cv_arm(
            X_pg, y_pg, g_pg, fcols, args.n_folds, args.seed, args.threads,
            nested_shap_k=shap_k, append_cols=app_cols,
        )
        ma = compute_binary_metrics(y_pg.to_numpy(), pa)
        # Track effective feature cardinality per fold when nested SHAP selection is active.
        effective_p = (min(shap_k, len(fcols)) + len(app_cols or [])) if shap_k else len(fcols)
        arms_results.append({
            "arm_id": aid, "arm_name": aname, "aligner": "pangenome",
            "n_features": effective_p, "schema_sha256": sha256_schema(fcols + (app_cols or [])), **ma,
        })
        oof_store[aid] = (y_pg.to_numpy(), pa, g_pg.to_numpy(dtype=str))
        # Retain full-model (Arm 6) feature importances for the per-feature diagnostic table.
        if aid == "6":
            full_imp = imps

    # Paired cluster-bootstrap contrasts isolating pure alignment lift, additive pg_* lift, and end-to-end gain
    contrasts = []
    contrast_pairs = [("5", "6", "Additive pg_* features (Arm 6 - Arm 5)")]
    if "0" in oof_store:
        contrast_pairs.insert(0, ("0", "5", "Pure vg giraffe alignment (Arm 5 - Arm 0)"))
        contrast_pairs.append(("0", "6", "End-to-end pangenome (Arm 6 - Arm 0)"))
    for a_id, b_id, label in contrast_pairs:
        if a_id in oof_store and b_id in oof_store:
            ya, pa, ga = oof_store[a_id]
            yb, pb, gb = oof_store[b_id]
            st = cluster_bootstrap_delta(ya, pa, ga, yb, pb, gb, args.bootstrap_n, args.seed)
            contrasts.append({"contrast": label, "arm_a": a_id, "arm_b": b_id, **st})

    # Per-feature univariate symmetric AU-ROC & Arm 6 mean CatBoost feature importance
    feat_rows = []
    for c in shared_non_pg + pg_cols:
        vals = pd.to_numeric(X_pg[c], errors="coerce").to_numpy(dtype=float)
        mask = np.isfinite(vals)
        u_roc = None
        # Compute direction-invariant AU-ROC (max(r, 1-r)) whenever both classes and variance exist.
        if mask.sum() > 2 and len(np.unique(y_pg.to_numpy()[mask])) == 2 and len(np.unique(vals[mask])) > 1:
            r = float(roc_auc_score(y_pg.to_numpy()[mask], vals[mask]))
            u_roc = round(max(r, 1.0 - r), 6)
        feat_rows.append({
            "feature": c,
            "is_pg": c.startswith("pg_"),
            "mean_importance": full_imp.get(c, 0.0),
            "univ_auroc_sym": u_roc,
            "non_null_frac": round(float(mask.mean()), 6),
        })
    # Rank features in descending importance order with alphabetical tie-breaking.
    feat_rows.sort(key=lambda r: (-r["mean_importance"], r["feature"]))
    for rank, r in enumerate(feat_rows, start=1):
        r["rank"] = rank

    # Optional zero-shot transfer evaluation of a frozen cross-cohort CatBoost model
    zero_shot = {}
    if args.zero_shot_model and os.path.exists(args.zero_shot_model):
        zero_shot["pangenome"] = eval_zero_shot(args.zero_shot_model, X_pg, y_pg)
        if has_linear and X_lin is not None and y_lin is not None:
            zero_shot["linear"] = eval_zero_shot(args.zero_shot_model, X_lin, y_lin)

    # Assemble POPIA-clean structured JSON summary (aggregate counts only; zero raw sample IDs)
    summary = {
        "schema_version": "2.0.0",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "cohort_name": args.cohort_name,
        "n_folds": args.n_folds,
        "bootstrap_n": args.bootstrap_n,
        "seed": args.seed,
        "pangenome_n_samples": int(s_pg.nunique()),
        "pangenome_n_groups": int(g_pg.nunique()),
        "pangenome_n_candidates": int(len(X_pg)),
        "pangenome_n_pos": int((y_pg == 1).sum()),
        "n_pg_features": len(pg_cols),
        "pg_features": pg_cols,
        "n_shared_non_pg_features": len(shared_non_pg),
        "has_paired_linear": has_linear,
        "arms": arms_results,
        "paired_bootstrap_contrasts": contrasts,
        "zero_shot_transfer": zero_shot,
        "feature_importance": feat_rows,
    }
    # Attach aggregate linear cohort counts whenever a paired linear feature set was evaluated.
    if has_linear and X_lin is not None and y_lin is not None and s_lin is not None and g_lin is not None:
        summary["linear_n_samples"] = int(s_lin.nunique())
        summary["linear_n_groups"] = int(g_lin.nunique())
        summary["linear_n_candidates"] = int(len(X_lin))
        summary["linear_n_pos"] = int((y_lin == 1).sum())

    # Export JSON summary plus tabular TSV artefacts for downstream SQLite/thesis ingestion
    base = os.path.join(args.output_dir, args.output_prefix)
    with open(f"{base}_ablation_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    pd.DataFrame(arms_results).to_csv(f"{base}_ablation_arms.tsv", sep="\t", index=False)
    pd.DataFrame(contrasts).to_csv(f"{base}_paired_bootstrap.tsv", sep="\t", index=False)
    pd.DataFrame(feat_rows).to_csv(f"{base}_feature_importance.tsv", sep="\t", index=False)

    # Render human-readable Markdown ablation summary report
    md = [
        f"# CatBoost Pangenome Feature-Arm Ablation: {args.cohort_name}",
        "",
        f"- Generated (UTC): `{summary['generated_utc']}` | Folds: `{args.n_folds}` | Bootstrap replicates: `{args.bootstrap_n}` | Seed: `{args.seed}`",
        f"- Pangenome cohort: `{summary['pangenome_n_samples']}` samples (`{summary['pangenome_n_groups']}` groups), `{summary['pangenome_n_candidates']:,}` candidates (`{summary['pangenome_n_pos']:,}` truth positives), `{len(pg_cols)}` `pg_*` features.",
        "",
        "| Arm | Description | Features | AU-ROC | PR-AUC | F2 | MCC | Precision | Recall | Brier | ECE |",
        "| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    def _fmt(v):
        """Format numeric metrics to 4 decimal places, returning 'NA' when missing."""
        return f"{v:.4f}" if isinstance(v, (int, float)) and v is not None else "NA"
    # Populate the per-arm Markdown performance table in evaluation order.
    for r in arms_results:
        md.append(
            f"| {r['arm_id']} | {r['arm_name']} | {r['n_features']} | "
            f"{_fmt(r['auroc'])} | {_fmt(r['prauc'])} | {_fmt(r['f2'])} | {_fmt(r['mcc'])} | "
            f"{_fmt(r['precision'])} | {_fmt(r['recall'])} | {_fmt(r['brier'])} | {_fmt(r['ece'])} |"
        )
    # Append the paired cluster-bootstrap contrast table when at least one contrast was computed.
    if contrasts:
        md += [
            "",
            "## Paired Cluster-Bootstrap Contrasts",
            "",
            "| Contrast | Shared Groups | ΔAU-ROC (95% CI) | p (AU-ROC) | ΔPR-AUC (95% CI) | p (PR-AUC) |",
            "| :--- | :---: | :---: | :---: | :---: | :---: |",
        ]
        for c in contrasts:
            md.append(
                f"| {c['contrast']} | {c['n_shared_groups']} | "
                f"{_fmt(c['d_auroc'])} [{_fmt(c['d_auroc_ci_lo'])}, {_fmt(c['d_auroc_ci_hi'])}] | {_fmt(c['p_auroc'])} | "
                f"{_fmt(c['d_prauc'])} [{_fmt(c['d_prauc_ci_lo'])}, {_fmt(c['d_prauc_ci_hi'])}] | {_fmt(c['p_prauc'])} |"
            )
    # Write the finalised Markdown report to disk alongside the JSON and TSV outputs.
    with open(f"{base}_ablation_report.md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")
    logging.info(f"Ablation complete -> {base}_ablation_summary.json")


# Invoke the CLI ablation pipeline when executed directly.
if __name__ == "__main__":
    main()
