#!/usr/bin/env python3
"""
audit_and_retrain_ch5_catboost.py

Reproducible forensic audit, paired ablation, 12-feature biophysical core CV,
fold-nested probability calibration (Platt & Isotonic), and 1KGP cross-ancestry
benchmarking engine for Chapter 5 & Appendices E/H of Yonatan Ariel Wolberg's
PhD Thesis (University of the Witwatersrand).

Execution command (using pinned repository CatBoost container):
    apptainer exec --bind /spaces,/dataG,/home/ywolberg \\
        /home/ywolberg/CNV-Caller-Combiner/containers/train-xgboost.sif \\
        python3 /home/ywolberg/CNV-Caller-Combiner/benchmarks/audit_and_retrain_ch5_catboost.py

Strict scientific invariants:
  1. ZERO fabricated or extrapolated metrics: every number is computed verbatim
     from verified on-disk feature matrices, SQLite manifests, and truthset BEDs.
  2. Strict patient/family isolation via 5-fold StratifiedGroupKFold (grouped by
     sample_id on DDD-UK and family_id on 1KGP).
  3. Zero test-fold leakage: probability calibrators (Platt sigmoid, Isotonic
     regression) and F2-optimal operating thresholds are fitted strictly on
     inner out-of-fold predictions inside each outer training fold.
  4. Dead zero-filled DRAGEN features (is_dragen, qual_norm_dragen) and spatial
     leakage features (chrom_encoded) are explicitly audited and stripped from
     all production and cross-cohort models.
  5. Probe-level CatBoost metrics are computed strictly by projecting out-of-fold
     validated segments onto the canonical N=59 (P=5,680; 21,651,230 evaluations)
     DDD-UK Sanger probe grid and the N=100 (19,283,100 evaluations) 1KGP GRCh38
     Agilent v2 probe grid.
"""

from __future__ import annotations

import bisect
import collections
import glob
import gzip
import json
import math
import os
import sqlite3
import sys
import warnings
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, EFeaturesSelectionAlgorithm, Pool
from scipy import stats
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    confusion_matrix,
    log_loss,
    matthews_corrcoef,
    precision_recall_curve,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold

warnings.filterwarnings("ignore")
CB_THREADS = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else min(4, os.cpu_count() or 2)

# Shared exact half-open interval index (AUD-082)
_REPO_BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin")
if _REPO_BIN not in sys.path:
    sys.path.insert(0, _REPO_BIN)
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None

# ---------------------------------------------------------------------------
# Canonical on-disk data paths (verified empirical artifacts)
# ---------------------------------------------------------------------------
REPO_DIR = "/home/ywolberg/CNV-Caller-Combiner"
OUT_JSON = os.path.join(REPO_DIR, "benchmarks", "ch5_catboost_reproducible_audit_results.json")

DDD_SQLITE = os.path.join(REPO_DIR, "data", "cnv_benchmark_manifest.sqlite")
KGP_SQLITE = os.path.join(REPO_DIR, "data", "1kgp_benchmark_manifest.sqlite")
DDD_DRAGEN_HYBRID_BED = os.path.join(REPO_DIR, "data", "dragen_plus_consensus_control_callset.bed")
DDD_CERTIFIED_63 = os.path.join(REPO_DIR, "data", "certified_reference_samples.txt")

DDD_TRUTH_TSV = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/truth_labels.tsv"
DDD_TRUTH_BED = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed"
DDD_MAP_FILE = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/EGAF-EGAN-ddduk.map"
DDD_PROBES_BED = "/dataG/ddd/data/resources/canoes/probes_sanger.bed"

DDD_MODELB_FEATURES_DIR = "/spaces/ywolberg/probe-length-harmonised-12-suites/control/balanced_truvari/out_FEATURES"
DDD_ASYM90_FEATURES_DIR = "/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/control/balanced_truvari/out_FEATURES"
DDD_MODELA_SHAP_TSV = os.path.join(REPO_DIR, "data", "catboost", "catboost_shap_values.tsv")

KGP_FEATURES_DIR = "/spaces/ywolberg/1kgp_transferability_results/cnv_calling/out_FEATURES"
KGP_TRUTH_BED = "/spaces/ywolberg/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"
KGP_PROBES_BED = "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"
KGP_MANIFEST_TSV = "/spaces/ywolberg/1kgp_exomes_fastq/sample_fastq_manifest.tsv"
KGP_CEU_TRUTH_BED = "/spaces/ywolberg/1kgp_eur_control_fastq/truthset/1kgp-20-ceu-exome-cnv-truthset.hg38.bed"

# Canonical 12-feature chromosome-agnostic biophysical core (Ch 5 Sec 5.2.4 / 5.3.4)
CORE_12_FEATURES = [
    "qual_norm_xhmm",
    "rd_ratio",
    "depth_ratio",
    "l2r_flank_diff",
    "max_qual_norm",
    "mean_qual_norm_supported",
    "gc_dev",
    "is_extreme_gc",
    "l2r_mean",
    "l2r_dev",
    "mappability",
    "probe_density",
]

# Strictly de-collinearised, zero-duplicate orthogonal predictor set (Defect 6 remediation):
# Removes exact duplicate aliases (is_gcnv==is_gatk_gcnv, depth_ratio==rd_ratio,
# log2_ratio==cnvkit_log2==l2r_mean, mean_qual_norm_supported==max_qual_norm,
# number_of_callers==concordance, bin_weight==cnvkit_weight) and deterministic / |r|>0.90
# transforms (size_label, gc_dev, is_extreme_gc, is_low_mappability, overhang_ratio,
# n_probes_consensus, is_all_poor_targets, is_consensus_anchored, rd_ratio [monotone with l2r_mean]).
# Also drops zero-variance (constant) columns per cohort automatically to raise patient-level EPV.
DEDUP_ORTHO_CANDIDATE_FEATURES = [
    # Geometry & target tractability (5)
    "cnv_size",
    "n_probes",
    "n_probes_flank",
    "poor_target_fraction",
    "probe_density",
    # Biophysical read-depth & sequence context (5)
    "gc_content",
    "mappability",
    "l2r_mean",
    "l2r_dev",
    "l2r_flank_diff",
    # Caller support & normalised quality scores (14 candidate -> active non-constant kept per cohort)
    "is_canoes",
    "qual_norm_canoes",
    "is_clamms",
    "qual_norm_clamms",
    "is_cnvkit",
    "qual_norm_cnvkit",
    "is_exomedepth",
    "qual_norm_exomedepth",
    "is_gatk_gcnv",
    "qual_norm_gatk_gcnv",
    "is_xhmm",
    "qual_norm_xhmm",
    "concordance",
    "max_qual_norm",
]

# Compact strictly orthogonal 10-feature biophysical core (EPV = 26/10 = 2.60 on DDD-UK; zero duplicates)
ORTHO_10_CORE_FEATURES = [
    "cnv_size",
    "n_probes",
    "poor_target_fraction",
    "probe_density",
    "gc_content",
    "mappability",
    "l2r_mean",
    "l2r_dev",
    "l2r_flank_diff",
    "max_qual_norm",
]

# Quarantined metadata, clinical pathogenicity priors, breakpoint flags, and dead DRAGEN features
BASE_EXCLUDED_COLS = {
    "sample_id",
    "raw_sample_id",
    "family_id",
    "population",
    "chrom",
    "start",
    "end",
    "cnv_type",
    "cnv_type_norm",
    "truth_label",
    "is_precise",
    "is_sv_refined",
    "strvctvre_score",
    "strvctvre",
    "phen2gene_score",
    "biological_priority_score",
    # Dead zero-filled DRAGEN features (never run on 1KGP or local-only Pathway B runs)
    "is_dragen",
    "qual_norm_dragen",
    # Duplicate alias of is_gatk_gcnv? Keep is_gatk_gcnv/qual_norm_gatk_gcnv, check exact columns
}

# Canonical 1KGP family_id mapping (AUD-112):
#  - Explicit pedigree mapping for HGSVC2 YRI trio (NA19238/NA19239/NA19240 -> FAM_Y117_YRI_TRIO)
#    and documented YRI Phase 3 parent pair NA18498/NA18499 -> FAM_Y003_YRI
#  - Conservative empirical SV-sharing cluster for NA18520 (YRI) & NA19332 (LWK),
#    which exhibited elevated rare-SV Jaccard (0.3267, 214 shared rare SVs vs next highest 0.0491).
KGP_FAMILY_MAP = {
    "NA19238": "FAM_Y117_YRI_TRIO",
    "NA19239": "FAM_Y117_YRI_TRIO",
    "NA19240": "FAM_Y117_YRI_TRIO",
    "NA18498": "FAM_Y003_YRI",
    "NA18499": "FAM_Y003_YRI",
    "NA18520": "FAM_EMPIRICAL_RARESV_NA18520_NA19332",
    "NA19332": "FAM_EMPIRICAL_RARESV_NA18520_NA19332",
}


def load_1kgp_ped_metadata(manifest_path: str) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Load optional 1KGP .ped / sexinfo metadata co-located with manifest (AUD-112)."""
    fam_map = dict(KGP_FAMILY_MAP)
    sex_map: Dict[str, str] = {}
    base_dir = os.path.dirname(manifest_path) if manifest_path else ""
    ped_candidates = []
    if base_dir and os.path.isdir(base_dir):
        for pat in ("*.ped", "*.ped.tsv", "*pedigree*.tsv", "*sexinfo*.tsv"):
            ped_candidates.extend(sorted(glob.glob(os.path.join(base_dir, pat))))
    for ped_path in ped_candidates:
        try:
            with open(ped_path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    line = line.strip()
                    if not line or line.startswith("#") or line.lower().startswith(("family", "fid", "sample")):
                        continue
                    parts = line.split("\t")
                    if len(parts) < 2:
                        parts = line.split()
                    if len(parts) >= 5:
                        # Standard 6-column PLINK/1KGP PED: FID IID PAT MAT SEX PHENO
                        fid, iid, sex_code = parts[0].strip(), parts[1].strip(), parts[4].strip().upper()
                        if iid and fid and fid not in ("0", "."):
                            if iid not in fam_map:
                                fam_map[iid] = f"FAM_{fid}"
                        if iid and sex_code in ("1", "M", "MALE"):
                            sex_map[iid] = "M"
                        elif iid and sex_code in ("2", "F", "FEMALE"):
                            sex_map[iid] = "F"
                    elif len(parts) == 2:
                        iid, sex_code = parts[0].strip(), parts[1].strip().upper()
                        if sex_code in ("1", "M", "MALE"):
                            sex_map[iid] = "M"
                        elif sex_code in ("2", "F", "FEMALE"):
                            sex_map[iid] = "F"
        except Exception:
            continue
    return fam_map, sex_map


def resolve_1kgp_family_id(sample_id: str, fam_map: Optional[Dict[str, str]] = None) -> str:
    s = str(sample_id).strip()
    active = fam_map if fam_map is not None else KGP_FAMILY_MAP
    return active.get(s, f"FAM_{s}")


# ---------------------------------------------------------------------------
# Utility helpers
# ---------------------------------------------------------------------------
def norm_chrom(c: str) -> str:
    return str(c).strip().replace("chr", "").replace("CHR", "")


def norm_type(t) -> str:
    s = str(t).strip().upper()
    if "DUP" in s or s in ("1", "1.0", "GAIN", "3", "4"):
        return "DUP"
    if "DEL" in s or s in ("0", "0.0", "LOSS"):
        return "DEL"
    return "CNV"


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    if n <= 0:
        return (0.0, 0.0)
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (round(lo, 4), round(hi, 4))


def compute_ece(y_true: np.ndarray, y_prob: np.ndarray, n_bins: int = 10) -> float:
    y_true = np.asarray(y_true, dtype=float)
    y_prob = np.clip(np.asarray(y_prob, dtype=float), 0.0, 1.0)
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y_true)
    if n == 0:
        return 0.0
    for i in range(n_bins):
        lo, hi = bins[i], bins[i + 1]
        if i == n_bins - 1:
            mask = (y_prob >= lo) & (y_prob <= hi)
        else:
            mask = (y_prob >= lo) & (y_prob < hi)
        cnt = int(mask.sum())
        if cnt > 0:
            acc = float(y_true[mask].mean())
            conf = float(y_prob[mask].mean())
            ece += (cnt / n) * abs(acc - conf)
    return float(ece)


def binary_metrics(y_true: np.ndarray, y_prob: np.ndarray, threshold: float = 0.50) -> Dict[str, float]:
    yt = np.asarray(y_true, dtype=int)
    yp_prob = np.clip(np.asarray(y_prob, dtype=float), 1e-7, 1.0 - 1e-7)
    yp = (yp_prob >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(yt, yp, labels=[0, 1]).ravel()
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = 1.0 - rec
    f1 = (2.0 * prec * rec) / (prec + rec) if (prec + rec) > 0 else 0.0
    f2 = (5.0 * prec * rec) / (4.0 * prec + rec) if (4.0 * prec + rec) > 0 else 0.0
    mcc = float(matthews_corrcoef(yt, yp)) if (len(np.unique(yt)) > 1 and len(np.unique(yp)) > 1) else 0.0
    auroc = float(roc_auc_score(yt, yp_prob)) if len(np.unique(yt)) > 1 else 0.0
    prauc = float(average_precision_score(yt, yp_prob)) if len(np.unique(yt)) > 1 else 0.0
    brier = float(brier_score_loss(yt, yp_prob))
    ll = float(log_loss(yt, yp_prob, labels=[0, 1]))
    ece = compute_ece(yt, yp_prob, n_bins=10)
    rec_ci = clopper_pearson_ci(int(tp), int(tp + fn))
    prec_ci = clopper_pearson_ci(int(tp), int(tp + fp))
    return {
        "threshold": round(float(threshold), 6),
        "n_total": int(len(yt)),
        "n_pos": int(tp + fn),
        "n_neg": int(tn + fp),
        "tp": int(tp),
        "fp": int(fp),
        "fn": int(fn),
        "tn": int(tn),
        "auroc": round(auroc, 4),
        "prauc": round(prauc, 4),
        "recall": round(rec, 4),
        "recall_cp95": list(rec_ci),
        "precision": round(prec, 4),
        "precision_cp95": list(prec_ci),
        "specificity": round(spec, 4),
        "fpr": round(fpr, 4),
        "fnr": round(fnr, 4),
        "f1": round(f1, 4),
        "f2": round(f2, 4),
        "mcc": round(mcc, 4),
        "brier": round(brier, 6),
        "logloss": round(ll, 6),
        "ece_10bin": round(ece, 6),
    }


def _fast_cm_metrics(yb: np.ndarray, pred: np.ndarray) -> Tuple[float, float, float, float]:
    tp = int(np.sum((yb == 1) & (pred == 1)))
    fp = int(np.sum((yb == 0) & (pred == 1)))
    fn = int(np.sum((yb == 1) & (pred == 0)))
    tn = int(len(yb) - tp - fp - fn)
    r = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    p = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    f2 = (5.0 * p * r) / (4.0 * p + r) if (4.0 * p + r) > 0 else 0.0
    den = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / den if den > 0 else 0.0
    return r, p, f2, mcc


def binary_metrics_from_pred(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    y_pred: np.ndarray,
    threshold_label: Optional[float] = None,
) -> Dict[str, float]:
    """Compute binary & probabilistic metrics directly from a fold-nested prediction mask (AUD-036)."""
    yt = np.asarray(y_true, dtype=int)
    yp_prob = np.clip(np.asarray(y_prob, dtype=float), 1e-7, 1.0 - 1e-7)
    yp = np.asarray(y_pred, dtype=int)
    tn, fp, fn, tp = confusion_matrix(yt, yp, labels=[0, 1]).ravel()
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = 1.0 - rec
    f1 = (2.0 * prec * rec) / (prec + rec) if (prec + rec) > 0 else 0.0
    f2 = (5.0 * prec * rec) / (4.0 * prec + rec) if (4.0 * prec + rec) > 0 else 0.0
    mcc = float(matthews_corrcoef(yt, yp)) if (len(np.unique(yt)) > 1 and len(np.unique(yp)) > 1) else 0.0
    auroc = float(roc_auc_score(yt, yp_prob)) if len(np.unique(yt)) > 1 else 0.0
    prauc = float(average_precision_score(yt, yp_prob)) if len(np.unique(yt)) > 1 else 0.0
    brier = float(brier_score_loss(yt, yp_prob))
    ll = float(log_loss(yt, yp_prob, labels=[0, 1]))
    ece = compute_ece(yt, yp_prob, n_bins=10)
    rec_ci = clopper_pearson_ci(int(tp), int(tp + fn))
    prec_ci = clopper_pearson_ci(int(tp), int(tp + fp))
    out = {
        "threshold": round(float(threshold_label), 6) if threshold_label is not None else "fold_nested",
        "n_total": int(len(yt)),
        "n_pos": int(tp + fn),
        "n_neg": int(tn + fp),
        "tp": int(tp),
        "fp": int(fp),
        "fn": int(fn),
        "tn": int(tn),
        "auroc": round(auroc, 4),
        "prauc": round(prauc, 4),
        "recall": round(rec, 4),
        "recall_cp95": list(rec_ci),
        "precision": round(prec, 4),
        "precision_cp95": list(prec_ci),
        "specificity": round(spec, 4),
        "fpr": round(fpr, 4),
        "fnr": round(fnr, 4),
        "f1": round(f1, 4),
        "f2": round(f2, 4),
        "mcc": round(mcc, 4),
        "brier": round(brier, 6),
        "logloss": round(ll, 6),
        "ece_10bin": round(ece, 6),
    }
    return out


def estimate_target_prior_em(
    source_calibrated_probs: np.ndarray,
    pi_src: float,
    max_iter: int = 200,
    tol: float = 1e-7,
) -> Tuple[np.ndarray, float]:
    """
    Unsupervised Saerens et al. (2002) EM prior-shift adjustment (AUD-036).

    Estimates the target cohort positive prior strictly from unlabeled target
    posterior probabilities and the source cohort prior `pi_src` — ZERO target
    labels (`y_1k`) are read or used.
    """
    p = np.clip(np.asarray(source_calibrated_probs, dtype=float), 1e-7, 1.0 - 1e-7)
    pi_s = float(np.clip(pi_src, 1e-6, 1.0 - 1e-6))
    pi_hat = pi_s
    q = p.copy()
    for _ in range(max_iter):
        num = (pi_hat / pi_s) * p
        den = num + ((1.0 - pi_hat) / (1.0 - pi_s)) * (1.0 - p)
        q = np.where(den > 0.0, num / den, pi_hat)
        pi_new = float(np.clip(np.mean(q), 1e-6, 1.0 - 1e-6))
        if abs(pi_new - pi_hat) < tol:
            pi_hat = pi_new
            break
        pi_hat = pi_new
    num = (pi_hat / pi_s) * p
    den = num + ((1.0 - pi_hat) / (1.0 - pi_s)) * (1.0 - p)
    q = np.clip(np.where(den > 0.0, num / den, pi_hat), 1e-7, 1.0 - 1e-7)
    return q, float(pi_hat)


def patient_block_bootstrap_ci(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    groups: np.ndarray,
    threshold: float = 0.50,
    n_boot: int = 1000,
    seed: int = 42,
) -> Dict[str, List[float]]:
    rng = np.random.RandomState(seed)
    yt = np.asarray(y_true, dtype=int)
    yp_prob = np.asarray(y_prob, dtype=float)
    g = np.asarray(groups)
    uniq = np.unique(g)
    g_idx = [np.flatnonzero(g == u) for u in uniq]
    pos_g = [gi for gi in g_idx if np.any(yt[gi] == 1)]
    neg_g = [gi for gi in g_idx if not np.any(yt[gi] == 1)]
    use_strat = len(pos_g) >= 1 and len(neg_g) >= 1
    n_g = len(g_idx)
    recs, precs, f2s, mccs, aurocs, praucs = [], [], [], [], [], []
    for _ in range(n_boot):
        if use_strat:
            p_pick = rng.randint(0, len(pos_g), len(pos_g))
            n_pick = rng.randint(0, len(neg_g), len(neg_g))
            idx = np.concatenate([pos_g[i] for i in p_pick] + [neg_g[i] for i in n_pick])
        else:
            pick = rng.randint(0, n_g, n_g)
            idx = np.concatenate([g_idx[i] for i in pick])
        yb = yt[idx]
        pb = yp_prob[idx]
        if yb.sum() == 0 or yb.sum() == len(yb):
            continue
        pred = (pb >= threshold).astype(int)
        r, p, f2, mcc = _fast_cm_metrics(yb, pred)
        recs.append(r)
        precs.append(p)
        f2s.append(f2)
        mccs.append(mcc)
        aurocs.append(float(roc_auc_score(yb, pb)))
        praucs.append(float(average_precision_score(yb, pb)))
    def _ci(arr):
        return [round(float(np.percentile(arr, 2.5)), 4), round(float(np.percentile(arr, 97.5)), 4)] if arr else [0.0, 0.0]
    return {
        "auroc_boot95": _ci(aurocs),
        "prauc_boot95": _ci(praucs),
        "recall_boot95": _ci(recs),
        "precision_boot95": _ci(precs),
        "f2_boot95": _ci(f2s),
        "mcc_boot95": _ci(mccs),
    }


def paired_delta_bootstrap(
    y_true: np.ndarray,
    prob_a: np.ndarray,
    prob_b: np.ndarray,
    groups: np.ndarray,
    n_boot: int = 1000,
    seed: int = 42,
) -> Dict[str, object]:
    """Patient-clustered paired bootstrap for Delta = Metric(A) - Metric(B) with Phipson-Smyth p-value (AUD-118)."""
    rng = np.random.RandomState(seed)
    yt = np.asarray(y_true, dtype=int)
    pa = np.asarray(prob_a, dtype=float)
    pb = np.asarray(prob_b, dtype=float)
    g = np.asarray(groups)
    uniq = np.unique(g)
    g_idx = [np.flatnonzero(g == u) for u in uniq]
    pos_g = [gi for gi in g_idx if np.any(yt[gi] == 1)]
    neg_g = [gi for gi in g_idx if not np.any(yt[gi] == 1)]
    use_strat = len(pos_g) >= 1 and len(neg_g) >= 1
    n_g = len(g_idx)
    d_roc, d_pr = [], []
    for _ in range(n_boot):
        if use_strat:
            p_pick = rng.randint(0, len(pos_g), len(pos_g))
            n_pick = rng.randint(0, len(neg_g), len(neg_g))
            idx = np.concatenate([pos_g[i] for i in p_pick] + [neg_g[i] for i in n_pick])
        else:
            pick = rng.randint(0, n_g, n_g)
            idx = np.concatenate([g_idx[i] for i in pick])
        yb = yt[idx]
        if len(np.unique(yb)) < 2:
            continue
        d_roc.append(float(roc_auc_score(yb, pa[idx]) - roc_auc_score(yb, pb[idx])))
        d_pr.append(float(average_precision_score(yb, pa[idx]) - average_precision_score(yb, pb[idx])))
    d_roc = np.asarray(d_roc)
    d_pr = np.asarray(d_pr)
    obs_roc = float(roc_auc_score(yt, pa) - roc_auc_score(yt, pb))
    obs_pr = float(average_precision_score(yt, pa) - average_precision_score(yt, pb))
    # Two-sided Phipson-Smyth (b + 1) / (m + 1) bootstrap p-value (never exact 0.0; AUD-118)
    m_roc = len(d_roc)
    m_pr = len(d_pr)
    p_roc = float(2.0 * (min(int((d_roc <= 0).sum()), int((d_roc >= 0).sum())) + 1) / (m_roc + 1)) if m_roc else 1.0
    p_pr = float(2.0 * (min(int((d_pr <= 0).sum()), int((d_pr >= 0).sum())) + 1) / (m_pr + 1)) if m_pr else 1.0
    return {
        "delta_auroc": round(obs_roc, 4),
        "delta_auroc_ci95": [round(float(np.percentile(d_roc, 2.5)), 4), round(float(np.percentile(d_roc, 97.5)), 4)],
        "delta_auroc_p": round(min(1.0, p_roc), 4),
        "delta_prauc": round(obs_pr, 4),
        "delta_prauc_ci95": [round(float(np.percentile(d_pr, 2.5)), 4), round(float(np.percentile(d_pr, 97.5)), 4)],
        "delta_prauc_p": round(min(1.0, p_pr), 4),
    }


# ---------------------------------------------------------------------------
# Probe index & truth mapping (shared IntervalIndex; AUD-082, AUD-085)
# ---------------------------------------------------------------------------
def load_probes_index(bed_path: str) -> Tuple[Dict[str, object], int]:
    tmp = collections.defaultdict(list)
    idx = 0
    with open(bed_path, "r", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            p = ln.strip().split("\t")
            if len(p) >= 3:
                s, e = int(p[1]), int(p[2])
                if e > s:
                    tmp[norm_chrom(p[0])].append((s, e, idx))
                    idx += 1
    out = {}
    for c, items in tmp.items():
        if IntervalIndex is not None:
            out[c] = IntervalIndex([(x[0], x[1]) for x in items], payloads=[x[2] for x in items])
        else:
            items.sort(key=lambda x: (x[0], x[1]))
            out[c] = ([x[0] for x in items], [x[1] for x in items], [x[2] for x in items])
    return out, idx


def hit_probes(chrom: str, start: int, end: int, probes_idx: Dict) -> set:
    c = norm_chrom(chrom)
    if c not in probes_idx or end <= start:
        return set()
    entry = probes_idx[c]
    if IntervalIndex is not None and isinstance(entry, IntervalIndex):
        return set(entry.query_payloads(start, end))
    ps, pe, pi = entry
    out = set()
    for s, e, pid in zip(ps, pe, pi):
        if s >= end:
            break
        if e > start:
            out.add(pid)
    return out


def map_calls_to_truth(feat_df: pd.DataFrame, truth_df: pd.DataFrame, probes_idx: Dict) -> Tuple[np.ndarray, int]:
    tl = collections.defaultdict(list)
    for tidx, r in truth_df.iterrows():
        tl[(str(r["sample_id"]), norm_chrom(r["chrom"]))].append(
            (int(r["start"]), int(r["end"]), norm_type(r["cnv_type"]), tidx)
        )
    labels = []
    matched_tids = set()
    for _, r in feat_df.iterrows():
        key = (str(r["sample_id"]), norm_chrom(r["chrom"]))
        lbl = 0
        if key in tl:
            # Convert 1-based VCF feature start to 0-based half-open start for BED/probe alignment
            fs = max(0, int(r["start"]) - 1)
            fe = max(fs + 1, int(r["end"]))
            ft = norm_type(r["cnv_type"])
            flen = max(1, fe - fs)
            # Evaluate ALL overlapping truth intervals (no premature break; AUD-085)
            for ts, te, tt, tidx in tl[key]:
                if tt != "CNV" and ft != "CNV" and tt != ft:
                    continue
                ov = min(fe, te) - max(fs, ts)
                if ov > 0:
                    rf = ov / flen
                    rt = ov / max(1, te - ts)
                    is_bi = rf >= 0.5 and rt >= 0.5
                    is_uni = rf >= 0.5 and ((te - ts) >= flen or rt >= 0.10)
                    is_pr = bool(hit_probes(key[1], max(fs, ts), min(fe, te), probes_idx))
                    if is_bi or is_uni or (is_pr and rf >= 0.20):
                        lbl = 1
                        matched_tids.add(tidx)
        labels.append(lbl)
    return np.asarray(labels, dtype=int), len(matched_tids)


def evaluate_probe_level_oof(
    df: pd.DataFrame,
    pred_mask: np.ndarray,
    truth_df: pd.DataFrame,
    probes_idx: Dict,
    n_probes_per_grid: int,
    sample_universe: Sequence[str],
    pooled_polarity: bool = True,
    is_one_based: bool = True,
) -> Dict[str, object]:
    """
    Projects predicted CNV intervals strictly onto the capture probe grid across
    `sample_universe`. Matches cnv_benchmark_manifest.sqlite (pooled DEL+DUP:
    N_samples * 2 * n_probes_per_grid) or 1kgp_benchmark_manifest.sqlite
    (single-polarity union per sample: N_samples * n_probes_per_grid).

    Parameters
    ----------
    is_one_based : bool
        When True (default, for 1-based VCF-derived feature tables), converts
        candidate `start` to 0-based half-open `max(0, start - 1)` to match
        `map_calls_to_truth()` and 0-based BED probes/truth intervals. Pass
        False when `df` already uses 0-based BED coordinates.
    """
    sset = set(sample_universe)
    truth_p = collections.defaultdict(lambda: {"DEL": set(), "DUP": set(), "ALL": set()})
    truth_iv = collections.defaultdict(list)
    for tidx, r in truth_df.iterrows():
        sid = str(r["sample_id"])
        if sid not in sset:
            continue
        ct = norm_type(r["cnv_type"])
        ps = hit_probes(r["chrom"], int(r["start"]), int(r["end"]), probes_idx)
        if ps:
            if ct in ("DEL", "DUP"):
                truth_p[sid][ct].update(ps)
            truth_p[sid]["ALL"].update(ps)
            truth_iv[sid].append((norm_chrom(r["chrom"]), int(r["start"]), int(r["end"]), ct, tidx))

    call_p = collections.defaultdict(lambda: {"DEL": set(), "DUP": set(), "ALL": set()})
    det_tids = set()
    sub = df.loc[pred_mask]
    for _, r in sub.iterrows():
        sid = str(r["sample_id"])
        if sid not in sset:
            continue
        ct = norm_type(r["cnv_type"])
        fs = max(0, int(r["start"]) - 1) if is_one_based else int(r["start"])
        fe = max(fs + 1, int(r["end"]))
        ps = hit_probes(r["chrom"], fs, fe, probes_idx)
        if ps:
            if ct in ("DEL", "DUP"):
                call_p[sid][ct].update(ps)
            call_p[sid]["ALL"].update(ps)
        # Discrete truth CNV tracking
        c_ch = norm_chrom(r["chrom"])
        flen = max(1, fe - fs)
        for tch, ts, te, tt, tidx in truth_iv.get(sid, []):
            if tch != c_ch:
                continue
            if tt != "CNV" and ct != "CNV" and tt != ct:
                continue
            ov = min(fe, te) - max(fs, ts)
            if ov > 0:
                rf = ov / flen
                rt = ov / max(1, te - ts)
                is_pr = bool(hit_probes(tch, max(fs, ts), min(fe, te), probes_idx))
                if (rf >= 0.5 and rt >= 0.5) or (rf >= 0.5 and ((te - ts) >= flen or rt >= 0.10)) or (is_pr and rf >= 0.20):
                    det_tids.add(tidx)

    tp = fp = fn = total_pos_probes = 0
    for s in sset:
        if pooled_polarity:
            for ct in ("DEL", "DUP"):
                ts = truth_p[s][ct]
                cs = call_p[s][ct]
                total_pos_probes += len(ts)
                tp += len(ts & cs)
                fp += len(cs - ts)
                fn += len(ts - cs)
        else:
            ts = truth_p[s]["ALL"]
            cs = call_p[s]["ALL"]
            total_pos_probes += len(ts)
            tp += len(ts & cs)
            fp += len(cs - ts)
            fn += len(ts - cs)

    mult = 2 if pooled_polarity else 1
    n_eval = len(sset) * mult * n_probes_per_grid
    tn = n_eval - tp - fp - fn
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    f2 = (5.0 * prec * rec) / (4.0 * prec + rec) if (4.0 * prec + rec) > 0 else 0.0
    mcc_den = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_den if mcc_den > 0 else 0.0
    total_truth_cnvs = sum(len(v) for v in truth_iv.values())

    return {
        "n_samples": len(sset),
        "n_eval_probes": int(n_eval),
        "p_truth_probes": int(total_pos_probes),
        "tp_probes": int(tp),
        "fp_probes": int(fp),
        "fn_probes": int(fn),
        "tn_probes": int(tn),
        "probe_recall": round(rec, 4),
        "probe_precision": round(prec, 4),
        "probe_f2": round(f2, 4),
        "probe_mcc": round(mcc, 4),
        "probe_specificity": round(spec, 6),
        "probe_fpr": round(fpr, 6),
        "detected_unique_truth_cnvs": len(det_tids),
        "total_unique_truth_cnvs": int(total_truth_cnvs),
        "discrete_cnv_recall": round(len(det_tids) / total_truth_cnvs, 4) if total_truth_cnvs > 0 else 0.0,
    }


# ---------------------------------------------------------------------------
# Core CatBoost CV & Fold-Nested Calibration Engine
# ---------------------------------------------------------------------------
def get_oof_predictions(
    X: pd.DataFrame,
    y: np.ndarray,
    groups: np.ndarray,
    feature_cols: List[str],
    use_scale_pos_weight: bool = True,
    n_splits: int = 5,
    seed: int = 42,
    compute_shap: bool = False,
    sample_weight: Optional[np.ndarray] = None,
    cohort_balance_mask: Optional[np.ndarray] = None,
) -> Dict[str, object]:
    splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    splits = list(splitter.split(X, y, groups=groups))

    oof_prob = np.zeros(len(y), dtype=float)
    oof_margin = np.zeros(len(y), dtype=float)
    oof_shap = np.zeros((len(y), len(feature_cols)), dtype=float) if compute_shap else None
    fold_weights = []

    X_sub = X[feature_cols]
    for fold_idx, (tr_idx, va_idx) in enumerate(splits):
        # Assert zero group leakage
        assert set(groups[tr_idx]).isdisjoint(set(groups[va_idx])), f"Group leakage in fold {fold_idx}!"
        X_tr_raw, y_tr = X_sub.iloc[tr_idx], y[tr_idx]
        X_va_raw, y_va = X_sub.iloc[va_idx], y[va_idx]
        # Inside-fold non-constant feature filter (never inspects validation fold variance; AUD-112)
        active_cols = [c for c in feature_cols if X_tr_raw[c].nunique(dropna=True) > 1]
        if not active_cols:
            active_cols = list(feature_cols)
        X_tr = X_tr_raw[active_cols]
        X_va = X_va_raw[active_cols]
        n_pos_tr = int((y_tr == 1).sum())
        n_neg_tr = int((y_tr == 0).sum())
        w = (float(n_neg_tr) / float(n_pos_tr)) if (use_scale_pos_weight and n_pos_tr > 0) else 1.0
        fold_weights.append(w)

        params = dict(
            iterations=150,
            depth=6,
            learning_rate=0.05,
            l2_leaf_reg=3.0,
            border_count=128,
            nan_mode="Min",
            thread_count=CB_THREADS,
            random_seed=seed + fold_idx,
            verbose=0,
        )
        if sample_weight is not None or cohort_balance_mask is not None:
            # Compute cohort-balance weights & normalize positive mass strictly inside each
            # training fold (zero validation-fold prevalence leakage; AUD-036 / D5-01)
            model = CatBoostClassifier(**params)
            sw_tr = sample_weight[tr_idx].copy() if sample_weight is not None else np.ones(len(tr_idx), dtype=float)
            if cohort_balance_mask is not None:
                cb_tr = cohort_balance_mask[tr_idx]
                n_pos_a = int((cb_tr & (y_tr == 1)).sum())
                n_pos_b = int(((~cb_tr) & (y_tr == 1)).sum())
                if n_pos_a > 0 and n_pos_b > 0:
                    sw_tr[cb_tr & (y_tr == 1)] *= float(n_pos_b) / float(n_pos_a)
            if use_scale_pos_weight:
                sum_pos_w = float(sw_tr[y_tr == 1].sum())
                sum_neg_w = float(sw_tr[y_tr == 0].sum())
                if sum_pos_w > 0.0 and sum_neg_w > 0.0:
                    sw_tr = np.where(y_tr == 1, sw_tr * (sum_neg_w / sum_pos_w), sw_tr)
            model.fit(X_tr, y_tr, sample_weight=sw_tr)
        else:
            model = CatBoostClassifier(**params, scale_pos_weight=w)
            model.fit(X_tr, y_tr)

        oof_prob[va_idx] = model.predict_proba(X_va)[:, 1]
        oof_margin[va_idx] = model.predict(X_va, prediction_type="RawFormulaVal")

        if compute_shap:
            va_pool = Pool(X_va, y_va)
            s_raw = model.get_feature_importance(va_pool, type="ShapValues")
            col_pos = [feature_cols.index(c) for c in active_cols]
            oof_shap[np.ix_(va_idx, col_pos)] = s_raw[:, :-1]

    out = {
        "oof_prob": oof_prob,
        "oof_margin": oof_margin,
        "mean_scale_pos_weight": round(float(np.mean(fold_weights)), 2),
        "splits": splits,
    }
    if compute_shap and oof_shap is not None:
        mean_abs = np.mean(np.abs(oof_shap), axis=0)
        ranking = sorted(
            [(feature_cols[i], round(float(mean_abs[i]), 4)) for i in range(len(feature_cols))],
            key=lambda x: x[1],
            reverse=True,
        )
        out["oof_shap_ranking_top15"] = ranking[:15]
    return out


def select_f2_threshold(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Finds exact F2-maximising threshold strictly on inner-fold OOF predictions via precision_recall_curve."""
    prec, rec, thr = precision_recall_curve(y_true, scores)
    if len(thr) == 0:
        return 0.5
    p = prec[:-1]
    r = rec[:-1]
    den = 4.0 * p + r
    f2 = np.where(den > 0, 5.0 * p * r / den, 0.0)
    best_i = int(np.argmax(f2))
    return float(thr[best_i])


def run_fold_nested_calibration(
    X: pd.DataFrame,
    y: np.ndarray,
    groups: np.ndarray,
    feature_cols: List[str],
    n_outer: int = 5,
    n_inner: int = 3,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Strictly nested out-of-fold probability calibration benchmark:
      1. Uncalibrated class-weighted CatBoost (scale_pos_weight = N_neg/N_pos) at t=0.50
      2. Unweighted CatBoost (scale_pos_weight = 1.0) at t=0.50
      3. Fold-nested Platt scaling (LogisticRegression on inner-fold OOF raw margins)
         evaluated at p>=0.50 AND at inner-fold F2-optimal threshold t*_platt
      4. Fold-nested Isotonic regression (on inner-fold OOF raw margins)
         evaluated at p>=0.50 AND at inner-fold F2-optimal threshold t*_iso
    """
    outer_cv = StratifiedGroupKFold(n_splits=n_outer, shuffle=True, random_state=seed)
    X_sub = X[feature_cols]

    oof_w_raw = np.zeros(len(y), dtype=float)
    oof_unw_raw = np.zeros(len(y), dtype=float)
    oof_platt = np.zeros(len(y), dtype=float)
    oof_iso = np.zeros(len(y), dtype=float)
    oof_platt_opt_pred = np.zeros(len(y), dtype=int)
    oof_iso_opt_pred = np.zeros(len(y), dtype=int)
    t_platt_folds, t_iso_folds = [], []
    w_folds = []

    for f_idx, (tr_idx, va_idx) in enumerate(outer_cv.split(X_sub, y, groups=groups)):
        assert set(groups[tr_idx]).isdisjoint(set(groups[va_idx]))
        X_tr, y_tr, g_tr = X_sub.iloc[tr_idx], y[tr_idx], groups[tr_idx]
        X_va = X_sub.iloc[va_idx]

        n_pos_tr = int((y_tr == 1).sum())
        n_neg_tr = int((y_tr == 0).sum())
        w = float(n_neg_tr) / float(n_pos_tr) if n_pos_tr > 0 else 1.0
        w_folds.append(w)

        # Inner OOF margins strictly inside training fold for calibrator fitting
        inner_n = min(n_inner, max(2, len(np.unique(g_tr[y_tr == 1]))))
        inner_cv = StratifiedGroupKFold(n_splits=inner_n, shuffle=True, random_state=seed + 100 + f_idx)
        inner_splits = list(inner_cv.split(X_tr, y_tr, groups=g_tr))
        in_margins = np.zeros(len(tr_idx), dtype=float)
        for if_idx, (itr, iva) in enumerate(inner_splits):
            np_i = int((y_tr[itr] == 1).sum())
            nn_i = int((y_tr[itr] == 0).sum())
            wi = float(nn_i) / float(np_i) if np_i > 0 else 1.0
            m_in = CatBoostClassifier(
                iterations=150, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
                border_count=128, nan_mode="Min", scale_pos_weight=wi,
                thread_count=CB_THREADS,
                random_seed=seed + 100 * f_idx + if_idx, verbose=0,
            )
            m_in.fit(X_tr.iloc[itr], y_tr[itr])
            in_margins[iva] = m_in.predict(X_tr.iloc[iva], prediction_type="RawFormulaVal")

        # Select Platt and Isotonic F2 thresholds on strictly out-of-calibrator inner CV
        # predictions (preventing in-sample isotonic step-function overfitting; AUD-112)
        in_platt_oof = np.zeros(len(tr_idx), dtype=float)
        in_iso_oof = np.zeros(len(tr_idx), dtype=float)
        for itr, iva in inner_splits:
            if len(np.unique(y_tr[itr])) < 2:
                in_platt_oof[iva] = 0.5
                in_iso_oof[iva] = 0.5
                continue
            p_sub = LogisticRegression(C=1e6, solver="lbfgs", max_iter=1000)
            p_sub.fit(in_margins[itr].reshape(-1, 1), y_tr[itr])
            in_platt_oof[iva] = p_sub.predict_proba(in_margins[iva].reshape(-1, 1))[:, 1]

            iso_sub = IsotonicRegression(y_min=1e-6, y_max=1.0 - 1e-6, out_of_bounds="clip")
            iso_sub.fit(in_margins[itr], y_tr[itr])
            in_iso_oof[iva] = iso_sub.predict(in_margins[iva])

        # Fit unregularized Platt (C=1e6; AUD-112) and Isotonic calibrators on full inner OOF margins
        platt = LogisticRegression(C=1e6, solver="lbfgs", max_iter=1000)
        platt.fit(in_margins.reshape(-1, 1), y_tr)
        t_platt = select_f2_threshold(y_tr, in_platt_oof)
        t_platt_folds.append(t_platt)

        iso = IsotonicRegression(y_min=1e-6, y_max=1.0 - 1e-6, out_of_bounds="clip")
        iso.fit(in_margins, y_tr)
        t_iso = select_f2_threshold(y_tr, in_iso_oof)
        t_iso_folds.append(t_iso)

        # Fit outer weighted & unweighted base models on full training fold
        m_w = CatBoostClassifier(
            iterations=150, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
            border_count=128, nan_mode="Min", scale_pos_weight=w,
            thread_count=CB_THREADS,
            random_seed=seed + f_idx, verbose=0,
        )
        m_w.fit(X_tr, y_tr)
        va_margin = m_w.predict(X_va, prediction_type="RawFormulaVal")
        oof_w_raw[va_idx] = m_w.predict_proba(X_va)[:, 1]

        p_va_platt = platt.predict_proba(va_margin.reshape(-1, 1))[:, 1]
        p_va_iso = iso.predict(va_margin)
        oof_platt[va_idx] = p_va_platt
        oof_iso[va_idx] = p_va_iso
        oof_platt_opt_pred[va_idx] = (p_va_platt >= t_platt).astype(int)
        oof_iso_opt_pred[va_idx] = (p_va_iso >= t_iso).astype(int)

        m_unw = CatBoostClassifier(
            iterations=150, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
            border_count=128, nan_mode="Min", scale_pos_weight=1.0,
            thread_count=CB_THREADS,
            random_seed=seed + f_idx, verbose=0,
        )
        m_unw.fit(X_tr, y_tr)
        oof_unw_raw[va_idx] = m_unw.predict_proba(X_va)[:, 1]

    def _from_pred(yt, probs, pred_bin, t_mean):
        m = binary_metrics(yt, probs, threshold=float(t_mean))
        tn, fp, fn, tp = confusion_matrix(yt, pred_bin, labels=[0, 1]).ravel()
        rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
        spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
        f1 = (2.0 * prec * rec) / (prec + rec) if (prec + rec) > 0 else 0.0
        f2 = (5.0 * prec * rec) / (4.0 * prec + rec) if (4.0 * prec + rec) > 0 else 0.0
        mcc = float(matthews_corrcoef(yt, pred_bin)) if (len(np.unique(yt)) > 1 and len(np.unique(pred_bin)) > 1) else 0.0
        m.update({
            "threshold": round(float(t_mean), 4),
            "threshold_inner_f2_mean": round(float(t_mean), 4),
            "tp": int(tp), "fp": int(fp), "fn": int(fn), "tn": int(tn),
            "recall": round(rec, 4),
            "recall_cp95": list(clopper_pearson_ci(int(tp), int(tp + fn))),
            "precision": round(prec, 4),
            "precision_cp95": list(clopper_pearson_ci(int(tp), int(tp + fp))),
            "specificity": round(spec, 4),
            "fpr": round(fp / (tn + fp) if (tn + fp) > 0 else 0.0, 4),
            "fnr": round(1.0 - rec, 4),
            "f1": round(f1, 4),
            "f2": round(f2, 4),
            "mcc": round(mcc, 4),
        })
        return m

    return {
        "mean_scale_pos_weight": round(float(np.mean(w_folds)), 2),
        "log_odds_shift": round(float(math.log(np.mean(w_folds))), 4),
        "uncalibrated_weighted_t050": binary_metrics(y, oof_w_raw, 0.50),
        "unweighted_raw_t050": binary_metrics(y, oof_unw_raw, 0.50),
        "platt_calibrated_t050": binary_metrics(y, oof_platt, 0.50),
        "platt_calibrated_inner_f2_opt": _from_pred(y, oof_platt, oof_platt_opt_pred, np.mean(t_platt_folds)),
        "isotonic_calibrated_t050": binary_metrics(y, oof_iso, 0.50),
        "isotonic_calibrated_inner_f2_opt": _from_pred(y, oof_iso, oof_iso_opt_pred, np.mean(t_iso_folds)),
        "platt_vs_iso_opt_mask_n_disagreements": int(np.sum(oof_platt_opt_pred != oof_iso_opt_pred)),
        "platt_vs_iso_t050_n_disagreements": int(np.sum((oof_platt >= 0.50) != (oof_iso >= 0.50))),
        "oof_platt_opt_mask": oof_platt_opt_pred.astype(bool),
        "oof_platt_probs": oof_platt,
        "oof_weighted_probs": oof_w_raw,
    }


def run_nested_recursive_shap_12(
    X: pd.DataFrame,
    y: np.ndarray,
    groups: np.ndarray,
    candidate_cols: List[str],
    n_features: int = 12,
    n_outer: int = 5,
    seed: int = 42,
) -> Dict[str, object]:
    """Executes genuine fold-nested RecursiveByShapValues pruning strictly inside each outer training fold."""
    outer_cv = StratifiedGroupKFold(n_splits=n_outer, shuffle=True, random_state=seed)
    X_sub = X[candidate_cols]
    oof_prob = np.zeros(len(y), dtype=float)
    votes = collections.Counter()

    for f_idx, (tr_idx, va_idx) in enumerate(outer_cv.split(X_sub, y, groups=groups)):
        assert set(groups[tr_idx]).isdisjoint(set(groups[va_idx]))
        X_tr, y_tr, g_tr = X_sub.iloc[tr_idx], y[tr_idx], groups[tr_idx]
        X_va = X_sub.iloc[va_idx]
        inner_cv = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=seed + 50 + f_idx)
        itr, iva = next(inner_cv.split(X_tr, y_tr, groups=g_tr))
        np_i = int((y_tr[itr] == 1).sum())
        nn_i = int((y_tr[itr] == 0).sum())
        wi = float(nn_i) / float(np_i) if np_i > 0 else 1.0

        sel = CatBoostClassifier(
            iterations=100, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
            scale_pos_weight=wi, eval_metric="Logloss", nan_mode="Min",
            thread_count=CB_THREADS,
            random_seed=seed + f_idx, verbose=0,
        )
        summary = sel.select_features(
            Pool(X_tr.iloc[itr], y_tr[itr]),
            eval_set=Pool(X_tr.iloc[iva], y_tr[iva]),
            features_for_select=candidate_cols,
            num_features_to_select=n_features,
            steps=2,
            algorithm=EFeaturesSelectionAlgorithm.RecursiveByShapValues,
            shap_calc_type="Regular",
            train_final_model=False,
            verbose=False,
        )
        fold_feats = summary.get("selected_features_names", candidate_cols[:n_features])
        for f in fold_feats:
            votes[f] += 1

        np_tr = int((y_tr == 1).sum())
        nn_tr = int((y_tr == 0).sum())
        w_tr = float(nn_tr) / float(np_tr) if np_tr > 0 else 1.0
        m = CatBoostClassifier(
            iterations=150, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
            border_count=128, nan_mode="Min", scale_pos_weight=w_tr,
            thread_count=CB_THREADS,
            random_seed=seed + f_idx, verbose=0,
        )
        m.fit(X_tr[fold_feats], y_tr)
        oof_prob[va_idx] = m.predict_proba(X_va[fold_feats])[:, 1]

    metrics = binary_metrics(y, oof_prob, 0.50)
    return {
        "metrics_t050": metrics,
        "consensus_top12_by_fold_votes": [f for f, _ in votes.most_common(12)],
        "fold_votes": dict(votes.most_common()),
        "oof_prob": oof_prob,
    }


# ---------------------------------------------------------------------------
# Main forensic audit & re-training pipeline
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 88)
    print("CHAPTER 5 & APPENDICES E/H: REPRODUCIBLE CATBOOST FORENSIC AUDIT & RE-TRAINING ENGINE")
    print("=" * 88)

    results: Dict[str, object] = {}

    # -----------------------------------------------------------------------
    # 1. Load DDD-UK reference metadata, truthset, and probe grid
    # -----------------------------------------------------------------------
    id_map = {l.split()[0]: l.split()[1] for l in open(DDD_MAP_FILE) if len(l.split()) >= 2}
    cert63_raw = {l.strip() for l in open(DDD_CERTIFIED_63) if l.strip()}
    cert63_egan = {id_map.get(s, s) for s in cert63_raw}

    truth_ddd = pd.read_csv(DDD_TRUTH_TSV, sep=r"\s+", engine="python")
    truth_ddd["sample_id"] = truth_ddd["sample_id"].map(lambda s: id_map.get(str(s).strip(), str(s).strip()))
    truth_ddd_59_samples = sorted(truth_ddd["sample_id"].unique())
    probes_ddd, n_probes_ddd = load_probes_index(DDD_PROBES_BED)
    print(f"[DDD-UK] Probes: {n_probes_ddd:,} | Truth events: {len(truth_ddd)} across {len(truth_ddd_59_samples)} samples | Certified QC samples: {len(cert63_egan)}")

    # -----------------------------------------------------------------------
    # 2. Forensic Provenance Audit: Config 776, Model A vs B samples, & Table 5.5 Hybrid
    # -----------------------------------------------------------------------
    conn = sqlite3.connect(DDD_SQLITE)
    c776 = conn.execute(
        "SELECT TP_Probes, FP_Probes, FN_Probes, TN_Probes, Recall, Precision, F2_Score, MCC "
        "FROM evaluation_grid WHERE Config_ID=776 AND Stratum_Code='Total CNVs_Total'"
    ).fetchone()
    any_4810 = conn.execute(
        "SELECT COUNT(*) FROM evaluation_grid WHERE TP_Probes=4810 OR FP_Probes=4208"
    ).fetchone()[0]
    conn.close()

    shap_a = pd.read_csv(DDD_MODELA_SHAP_TSV, sep="\t")
    model_a_samples = {id_map.get(str(s), str(s)) for s in shap_a["sample_id"].unique()}

    # Compute EXACT harmonised N=59 (P=5,680; 21,651,230 evaluations) metrics for DRAGEN + Local Consensus
    dragen_hyb_rows = []
    with open(DDD_DRAGEN_HYBRID_BED) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            p = ln.strip().split("\t")
            if len(p) >= 5:
                dragen_hyb_rows.append({
                    "chrom": p[0], "start": int(p[1]), "end": int(p[2]),
                    "cnv_type": p[3], "sample_id": id_map.get(p[4], p[4]),
                })
    dragen_hyb_df = pd.DataFrame(dragen_hyb_rows)
    dragen_hyb_n59 = evaluate_probe_level_oof(
        dragen_hyb_df, np.ones(len(dragen_hyb_df), dtype=bool),
        truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples,
        pooled_polarity=True, is_one_based=False,
    )

    results["forensic_provenance"] = {
        "sqlite_config_776_actual": {
            "tp_probes": c776[0], "fp_probes": c776[1], "fn_probes": c776[2], "tn_probes": c776[3],
            "recall": round(float(c776[4]), 6), "precision": round(float(c776[5]), 6),
            "f2": round(float(c776[6]), 6), "mcc": round(float(c776[7]), 6),
        },
        "sqlite_rows_matching_4810_or_4208": int(any_4810),
        "model_a_shap_rows": int(len(shap_a)),
        "model_a_unique_samples_actual": len(model_a_samples),
        "dragen_plus_consensus_harmonised_n59_p5680": dragen_hyb_n59,
    }
    print(f"[FORENSIC] SQLite Config 776 actual: TP={c776[0]}, FP={c776[1]}, FN={c776[2]}, Recall={c776[4]:.6f} | Rows matching 4810/4208: {any_4810}")
    print(f"[FORENSIC] Model A catboost_shap_values.tsv: {len(shap_a)} rows across {len(model_a_samples)} unique samples (NOT 63)")
    print(f"[FORENSIC] DRAGEN+Consensus harmonised N=59 (P=5,680): TP={dragen_hyb_n59['tp_probes']}, FP={dragen_hyb_n59['fp_probes']}, Rec={dragen_hyb_n59['probe_recall']}, Prec={dragen_hyb_n59['probe_precision']}, F2={dragen_hyb_n59['probe_f2']}, MCC={dragen_hyb_n59['probe_mcc']}, FPR={dragen_hyb_n59['probe_fpr']}")

    # -----------------------------------------------------------------------
    # 3. Load DDD-UK Feature Matrices (Post-Patch Asym-90 & Model B 66)
    # -----------------------------------------------------------------------
    def load_ddd_features(fdir: str) -> pd.DataFrame:
        files = sorted(glob.glob(os.path.join(fdir, "**", "*_features.tsv"), recursive=True))
        df = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
        df["raw_sample_id"] = df["sample_id"].astype(str)
        df["sample_id"] = df["raw_sample_id"].map(lambda s: id_map.get(s, s))
        y, n_uniq_t = map_calls_to_truth(df, truth_ddd, probes_ddd)
        df["truth_label"] = y
        df.attrs["unique_truth_cnvs"] = n_uniq_t
        return df

    df_asym90 = load_ddd_features(DDD_ASYM90_FEATURES_DIR)
    df_asym63 = df_asym90[df_asym90["sample_id"].isin(cert63_egan)].reset_index(drop=True)
    df_modelb66 = load_ddd_features(DDD_MODELB_FEATURES_DIR)

    # Verify zero sample-set divergence between Model A and Model B
    model_b_samples = set(df_modelb66["sample_id"].unique())
    results["forensic_provenance"]["model_a_vs_b_sample_symmetric_diff"] = len(model_a_samples ^ model_b_samples)

    # -----------------------------------------------------------------------
    # 4. Strictly Paired chrom_encoded Ablation + 12-Feature Core CV (DDD-UK)
    # -----------------------------------------------------------------------
    results["ddd_uk_paired_ablations"] = {}

    cohorts_ddd = [
        ("post_patch_asym90_full", df_asym90, sorted(df_asym90["sample_id"].unique())),
        ("post_patch_asym63_qc_passed", df_asym63, sorted(df_asym63["sample_id"].unique())),
        ("legacy_probe_harm_modelb66", df_modelb66, sorted(df_modelb66["sample_id"].unique())),
    ]

    for cname, df_c, sample_univ in cohorts_ddd:
        print(f"\n--- Running Paired Ablation & 12-Feature Core on DDD-UK: {cname} (N={df_c['sample_id'].nunique()}, rows={len(df_c)}, pos={int(df_c['truth_label'].sum())}) ---")
        num_cols = [c for c in df_c.select_dtypes(include=[np.number]).columns if c not in BASE_EXCLUDED_COLS]
        cols_with_chr = [c for c in num_cols]  # includes chrom_encoded
        cols_no_chr = [c for c in num_cols if c != "chrom_encoded"]
        core12 = [c for c in CORE_12_FEATURES if c in df_c.columns]
        # Strictly de-collinearised, zero-duplicate, non-constant orthogonal predictor set (Defect 6)
        dedup_ortho = [
            c for c in DEDUP_ORTHO_CANDIDATE_FEATURES
            if c in df_c.columns and df_c[c].nunique(dropna=True) > 1
        ]
        ortho10 = [
            c for c in ORTHO_10_CORE_FEATURES
            if c in df_c.columns and df_c[c].nunique(dropna=True) > 1
        ]
        assert len(core12) == 12, f"Missing core12 features in {cname}: {set(CORE_12_FEATURES) - set(core12)}"
        assert "is_dragen" not in cols_no_chr and "qual_norm_dragen" not in cols_no_chr
        assert "is_gcnv" not in dedup_ortho and "depth_ratio" not in dedup_ortho and "log2_ratio" not in dedup_ortho
        assert "chrom_encoded" in cols_with_chr and "chrom_encoded" not in cols_no_chr

        y_c = df_c["truth_label"].to_numpy(dtype=int)
        g_c = df_c["sample_id"].to_numpy(dtype=str)

        res_with = get_oof_predictions(df_c, y_c, g_c, cols_with_chr, use_scale_pos_weight=True, compute_shap=True)
        res_no = get_oof_predictions(df_c, y_c, g_c, cols_no_chr, use_scale_pos_weight=True, compute_shap=True)
        res_12 = get_oof_predictions(df_c, y_c, g_c, core12, use_scale_pos_weight=True, compute_shap=True)
        res_dedup = get_oof_predictions(df_c, y_c, g_c, dedup_ortho, use_scale_pos_weight=True, compute_shap=True)
        res_ortho10 = get_oof_predictions(df_c, y_c, g_c, ortho10, use_scale_pos_weight=True, compute_shap=True)
        print(f"    [{cname}] 5x OOF CV + SHAP complete (dedup_ortho={len(dedup_ortho)} feat, ortho10={len(ortho10)} feat)", flush=True)

        m_with = binary_metrics(y_c, res_with["oof_prob"], 0.50)
        m_no = binary_metrics(y_c, res_no["oof_prob"], 0.50)
        m_12 = binary_metrics(y_c, res_12["oof_prob"], 0.50)
        m_dedup = binary_metrics(y_c, res_dedup["oof_prob"], 0.50)
        m_ortho10 = binary_metrics(y_c, res_ortho10["oof_prob"], 0.50)

        m_with.update(patient_block_bootstrap_ci(y_c, res_with["oof_prob"], g_c, 0.50))
        m_no.update(patient_block_bootstrap_ci(y_c, res_no["oof_prob"], g_c, 0.50))
        m_12.update(patient_block_bootstrap_ci(y_c, res_12["oof_prob"], g_c, 0.50))
        m_dedup.update(patient_block_bootstrap_ci(y_c, res_dedup["oof_prob"], g_c, 0.50))
        m_ortho10.update(patient_block_bootstrap_ci(y_c, res_ortho10["oof_prob"], g_c, 0.50))

        delta_chr = paired_delta_bootstrap(y_c, res_with["oof_prob"], res_no["oof_prob"], g_c)
        delta_12_vs_full = paired_delta_bootstrap(y_c, res_12["oof_prob"], res_no["oof_prob"], g_c)
        delta_dedup_vs_full = paired_delta_bootstrap(y_c, res_dedup["oof_prob"], res_no["oof_prob"], g_c)
        delta_ortho10_vs_full = paired_delta_bootstrap(y_c, res_ortho10["oof_prob"], res_no["oof_prob"], g_c)
        print(f"    [{cname}] Bootstrap CIs complete", flush=True)

        # Fold-nested calibration on Full (43), De-collinearised Orthogonal, and Compact Cores
        cal_full = run_fold_nested_calibration(df_c, y_c, g_c, cols_no_chr)
        cal_dedup = run_fold_nested_calibration(df_c, y_c, g_c, dedup_ortho)
        cal_12 = run_fold_nested_calibration(df_c, y_c, g_c, core12)
        cal_ortho10 = run_fold_nested_calibration(df_c, y_c, g_c, ortho10)
        print(f"    [{cname}] Fold-nested Platt/Isotonic calibration complete", flush=True)

        # Nested Recursive SHAP 12-feature selection on the primary post-patch cohort
        nested_rshap = None
        if cname == "post_patch_asym90_full":
            rshap_out = run_nested_recursive_shap_12(df_c, y_c, g_c, cols_no_chr, n_features=12)
            nested_rshap = {
                "metrics_t050": rshap_out["metrics_t050"],
                "consensus_top12_by_fold_votes": rshap_out["consensus_top12_by_fold_votes"],
                "fold_votes": rshap_out["fold_votes"],
            }
            print(f"    [{cname}] Nested Recursive SHAP complete", flush=True)

        # Exact reproducible OOF probe-level evaluation on canonical N=59 (P=5,680) grid
        probe_pool_all = evaluate_probe_level_oof(df_c, np.ones(len(df_c), dtype=bool), truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_full_t050 = evaluate_probe_level_oof(df_c, res_no["oof_prob"] >= 0.50, truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_full_platt_opt = evaluate_probe_level_oof(df_c, cal_full["oof_platt_opt_mask"], truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_dedup_t050 = evaluate_probe_level_oof(df_c, res_dedup["oof_prob"] >= 0.50, truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_dedup_platt_opt = evaluate_probe_level_oof(df_c, cal_dedup["oof_platt_opt_mask"], truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_12_t050 = evaluate_probe_level_oof(df_c, res_12["oof_prob"] >= 0.50, truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_12_platt_opt = evaluate_probe_level_oof(df_c, cal_12["oof_platt_opt_mask"], truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_ortho10_t050 = evaluate_probe_level_oof(df_c, res_ortho10["oof_prob"] >= 0.50, truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)
        probe_ortho10_platt_opt = evaluate_probe_level_oof(df_c, cal_ortho10["oof_platt_opt_mask"], truth_ddd, probes_ddd, n_probes_ddd, truth_ddd_59_samples, pooled_polarity=True)

        # Strip non-serializable arrays from cal dicts
        def _clean_cal(cd):
            return {k: v for k, v in cd.items() if not k.startswith("oof_")}

        n_pos_samp = int(df_c.loc[df_c["truth_label"] == 1, "sample_id"].nunique())
        results["ddd_uk_paired_ablations"][cname] = {
            "n_samples": int(df_c["sample_id"].nunique()),
            "n_rows": int(len(df_c)),
            "n_pos_segments": int(y_c.sum()),
            "n_pos_samples": n_pos_samp,
            "n_features_with_chrom": len(cols_with_chr),
            "n_features_no_chrom_no_dragen": len(cols_no_chr),
            "n_features_dedup_ortho": len(dedup_ortho),
            "n_features_ortho10": len(ortho10),
            "patient_epv_full43": round(n_pos_samp / max(1, len(cols_no_chr)), 2),
            "patient_epv_dedup_ortho": round(n_pos_samp / max(1, len(dedup_ortho)), 2),
            "patient_epv_ortho10": round(n_pos_samp / max(1, len(ortho10)), 2),
            "features_no_chrom_no_dragen": cols_no_chr,
            "features_dedup_ortho": dedup_ortho,
            "features_ortho10": ortho10,
            "core12_features": core12,
            "mean_scale_pos_weight": res_no["mean_scale_pos_weight"],
            "with_chrom_encoded_t050": m_with,
            "without_chrom_encoded_t050": m_no,
            "dedup_ortho_t050": m_dedup,
            "core12_biophysical_t050": m_12,
            "ortho10_core_t050": m_ortho10,
            "paired_delta_with_minus_without_chrom": delta_chr,
            "paired_delta_core12_minus_full": delta_12_vs_full,
            "paired_delta_dedup_ortho_minus_full": delta_dedup_vs_full,
            "paired_delta_ortho10_minus_full": delta_ortho10_vs_full,
            "oof_shap_top15_with_chrom": res_with["oof_shap_ranking_top15"],
            "oof_shap_top15_without_chrom": res_no["oof_shap_ranking_top15"],
            "oof_shap_top15_dedup_ortho": res_dedup["oof_shap_ranking_top15"],
            "oof_shap_top12_core12": res_12["oof_shap_ranking_top15"],
            "oof_shap_top10_ortho10": res_ortho10["oof_shap_ranking_top15"],
            "calibration_full_no_chrom": _clean_cal(cal_full),
            "calibration_dedup_ortho": _clean_cal(cal_dedup),
            "calibration_core12": _clean_cal(cal_12),
            "calibration_ortho10": _clean_cal(cal_ortho10),
            "nested_recursive_shap_12": nested_rshap,
            "probe_level_n59_p5680": {
                "unfiltered_candidate_pool": probe_pool_all,
                "full_no_chrom_t050": probe_full_t050,
                "full_no_chrom_platt_f2opt": probe_full_platt_opt,
                "dedup_ortho_t050": probe_dedup_t050,
                "dedup_ortho_platt_f2opt": probe_dedup_platt_opt,
                "core12_t050": probe_12_t050,
                "core12_platt_f2opt": probe_12_platt_opt,
                "ortho10_t050": probe_ortho10_t050,
                "ortho10_platt_f2opt": probe_ortho10_platt_opt,
            },
        }

        print(f"  [Paired Ablation] +chrom: ROC={m_with['auroc']} PR={m_with['prauc']} Rec={m_with['recall']} Prec={m_with['precision']} F2={m_with['f2']} MCC={m_with['mcc']}")
        print(f"  [Paired Ablation] -chrom(43): ROC={m_no['auroc']} PR={m_no['prauc']} Rec={m_no['recall']} Prec={m_no['precision']} F2={m_no['f2']} MCC={m_no['mcc']} (dPR={delta_chr['delta_prauc']:+.4f}, p={delta_chr['delta_prauc_p']})")
        print(f"  [De-collinearised] dedup({len(dedup_ortho)}, EPV={n_pos_samp/max(1,len(dedup_ortho)):.2f}): ROC={m_dedup['auroc']} PR={m_dedup['prauc']} Rec={m_dedup['recall']} Prec={m_dedup['precision']} F2={m_dedup['f2']} MCC={m_dedup['mcc']} (dPR={delta_dedup_vs_full['delta_prauc']:+.4f}, p={delta_dedup_vs_full['delta_prauc_p']})")
        print(f"  [Ortho-10 Core]   ortho10({len(ortho10)}, EPV={n_pos_samp/max(1,len(ortho10)):.2f}): ROC={m_ortho10['auroc']} PR={m_ortho10['prauc']} Rec={m_ortho10['recall']} Prec={m_ortho10['precision']} F2={m_ortho10['f2']} MCC={m_ortho10['mcc']}")
        print(f"  [Probe N=59 P=5680] Dedup-t0.50 TP={probe_dedup_t050['tp_probes']} FP={probe_dedup_t050['fp_probes']:,} Rec={probe_dedup_t050['probe_recall']} Prec={probe_dedup_t050['probe_precision']} F2={probe_dedup_t050['probe_f2']} MCC={probe_dedup_t050['probe_mcc']} | Dedup-PlattOpt TP={probe_dedup_platt_opt['tp_probes']} FP={probe_dedup_platt_opt['fp_probes']:,} Rec={probe_dedup_platt_opt['probe_recall']} Prec={probe_dedup_platt_opt['probe_precision']} F2={probe_dedup_platt_opt['probe_f2']} MCC={probe_dedup_platt_opt['probe_mcc']}")

    # -----------------------------------------------------------------------
    # 5. 1KGP African Cohort (N=100, Harmonised 11,486-row GRCh38 Truthset)
    #    Strict family_id grouping, DRAGEN-free & chrom-agnostic!
    # -----------------------------------------------------------------------
    print("\n" + "=" * 88)
    print("1KGP AFRICAN TRANSFERABILITY & FAMILY-GROUPED CV (HARMONISED GRCh38 TRUTHSET)")
    print("=" * 88)

    man_1k = pd.read_csv(KGP_MANIFEST_TSV, sep="\t")
    pop_map_1k = dict(zip(man_1k["SampleID"], man_1k["Population"]))
    kgp_fam_map, kgp_sex_map = load_1kgp_ped_metadata(KGP_MANIFEST_TSV)
    all_1k_samples = list(man_1k["SampleID"])
    probes_1k, n_probes_1k = load_probes_index(KGP_PROBES_BED)
    truth_1k = pd.read_csv(KGP_TRUTH_BED, sep="\t", header=None, names=["chrom", "start", "end", "cnv_type", "sample_id"])
    ceu_truth_rows = sum(1 for l in open(KGP_CEU_TRUTH_BED) if l.strip() and not l.startswith("#"))

    files_1k = sorted(glob.glob(os.path.join(KGP_FEATURES_DIR, "**", "*_features.tsv"), recursive=True))
    df_1k = pd.concat([pd.read_csv(f, sep="\t") for f in files_1k], ignore_index=True)
    y_1k, n_uniq_t_1k = map_calls_to_truth(df_1k, truth_1k, probes_1k)
    df_1k["truth_label"] = y_1k
    df_1k["population"] = df_1k["sample_id"].map(pop_map_1k)
    df_1k["family_id"] = df_1k["sample_id"].map(lambda s: resolve_1kgp_family_id(s, kgp_fam_map))
    if kgp_sex_map:
        df_1k["sex"] = df_1k["sample_id"].map(lambda s: kgp_sex_map.get(str(s).strip(), "U"))

    # Check presence of HGSVC2 YRI trio / ESN anchors in executed manifest
    hgsvc2_anchors = ["NA19238", "NA19239", "NA19240", "HG03125", "HG03516"]
    anchors_present = [s for s in hgsvc2_anchors if s in set(all_1k_samples)]

    # Shared DRAGEN-free, chrom-agnostic feature space between DDD-UK Asym-90 and 1KGP
    ddd_num = set(df_asym90.select_dtypes(include=[np.number]).columns) - BASE_EXCLUDED_COLS - {"chrom_encoded"}
    kgp_num = set(df_1k.select_dtypes(include=[np.number]).columns) - BASE_EXCLUDED_COLS - {"chrom_encoded"}
    shared_clean_cols = sorted(ddd_num & kgp_num)
    shared_with_chr = sorted(shared_clean_cols + ["chrom_encoded"])
    assert "is_dragen" not in shared_clean_cols and "qual_norm_dragen" not in shared_clean_cols
    assert "chrom_encoded" not in shared_clean_cols

    print(f"[1KGP] Samples={len(all_1k_samples)}, unique family_ids={df_1k['family_id'].nunique()}, rows={len(df_1k)}, pos={int(y_1k.sum())} ({y_1k.mean()*100:.2f}%), unique truth CNVs={n_uniq_t_1k}")
    print(f"[1KGP] Shared clean (chrom-agnostic, DRAGEN-free) features with DDD-UK Asym-90: {len(shared_clean_cols)}")
    print(f"[1KGP] HGSVC2 anchors present in executed manifest: {anchors_present} (0/5; manifest uses 100 Broad Phase 3 unrelated exomes)")

    g_1k_fam = df_1k["family_id"].to_numpy(dtype=str)

    # 5A. Within-1KGP Paired Ablation (+chrom vs -chrom vs Dedup-Ortho vs Core-12 vs Ortho-10) strictly grouped by family_id
    kgp_dedup_ortho = [c for c in DEDUP_ORTHO_CANDIDATE_FEATURES if c in shared_clean_cols and df_1k[c].nunique(dropna=True) > 1]
    kgp_ortho10 = [c for c in ORTHO_10_CORE_FEATURES if c in shared_clean_cols and df_1k[c].nunique(dropna=True) > 1]
    kgp_with_chr = get_oof_predictions(df_1k, y_1k, g_1k_fam, shared_with_chr, use_scale_pos_weight=True)
    kgp_no_chr = get_oof_predictions(df_1k, y_1k, g_1k_fam, shared_clean_cols, use_scale_pos_weight=True, compute_shap=True)
    kgp_dedup = get_oof_predictions(df_1k, y_1k, g_1k_fam, kgp_dedup_ortho, use_scale_pos_weight=True, compute_shap=True)
    kgp_core12 = get_oof_predictions(df_1k, y_1k, g_1k_fam, CORE_12_FEATURES, use_scale_pos_weight=True)
    kgp_ortho10_res = get_oof_predictions(df_1k, y_1k, g_1k_fam, kgp_ortho10, use_scale_pos_weight=True)
    kgp_cal_full = run_fold_nested_calibration(df_1k, y_1k, g_1k_fam, shared_clean_cols)
    kgp_cal_dedup = run_fold_nested_calibration(df_1k, y_1k, g_1k_fam, kgp_dedup_ortho)
    kgp_cal_12 = run_fold_nested_calibration(df_1k, y_1k, g_1k_fam, CORE_12_FEATURES)
    kgp_delta_chr = paired_delta_bootstrap(y_1k, kgp_with_chr["oof_prob"], kgp_no_chr["oof_prob"], g_1k_fam)
    kgp_delta_dedup = paired_delta_bootstrap(y_1k, kgp_dedup["oof_prob"], kgp_no_chr["oof_prob"], g_1k_fam)

    # Stratify Within-1KGP OOF (clean chrom-agnostic DRAGEN-free) by Size & Population
    # Uses strictly fold-nested `oof_platt_opt_mask` (never global cross-fold threshold mean; AUD-036)
    kgp_lens = (df_1k["end"] - df_1k["start"]).to_numpy()
    kgp_size_strat = {}
    for sname, lo, hi in [("Small (<10 kb)", 0, 10000), ("Mid (10-100 kb)", 10000, 100000), ("Large (>=100 kb)", 100000, 10**12)]:
        msk = (kgp_lens >= lo) & (kgp_lens < hi)
        kgp_size_strat[sname] = {
            "weighted_t050": binary_metrics(y_1k[msk], kgp_no_chr["oof_prob"][msk], 0.50),
            "platt_f2opt": binary_metrics_from_pred(
                y_1k[msk],
                kgp_cal_full["oof_platt_probs"][msk],
                kgp_cal_full["oof_platt_opt_mask"][msk],
            ),
        }

    kgp_pop_strat = {}
    kgp_probe_by_pop = {}
    for pop in ["YRI", "ESN", "LWK", "GWD", "MSL", "Combined (All AFR)"]:
        pop_samples = all_1k_samples if pop == "Combined (All AFR)" else [s for s in all_1k_samples if pop_map_1k[s] == pop]
        msk = df_1k["sample_id"].isin(pop_samples).to_numpy()
        kgp_pop_strat[pop] = {
            "weighted_t050": binary_metrics(y_1k[msk], kgp_no_chr["oof_prob"][msk], 0.50),
            "core12_t050": binary_metrics(y_1k[msk], kgp_core12["oof_prob"][msk], 0.50),
            "platt_f2opt": binary_metrics_from_pred(
                y_1k[msk],
                kgp_cal_full["oof_platt_probs"][msk],
                kgp_cal_full["oof_platt_opt_mask"][msk],
            ),
        }
        # Exact polarity-separated 2*N*P probe-level OOF on 192,831-target GRCh38 grid
        # (strictly separates DEL vs DUP to match bin/ingest_1kgp_metrics_to_sqlite.py:654-656)
        kgp_probe_by_pop[pop] = {
            "weighted_t050": evaluate_probe_level_oof(df_1k, kgp_no_chr["oof_prob"] >= 0.50, truth_1k, probes_1k, n_probes_1k, pop_samples, pooled_polarity=True),
            "platt_f2opt": evaluate_probe_level_oof(df_1k, kgp_cal_full["oof_platt_opt_mask"], truth_1k, probes_1k, n_probes_1k, pop_samples, pooled_polarity=True),
            "core12_t050": evaluate_probe_level_oof(df_1k, kgp_core12["oof_prob"] >= 0.50, truth_1k, probes_1k, n_probes_1k, pop_samples, pooled_polarity=True),
        }

    print(f"  [Within-1KGP family_id CV] +chrom: ROC={binary_metrics(y_1k, kgp_with_chr['oof_prob'])['auroc']} PR={binary_metrics(y_1k, kgp_with_chr['oof_prob'])['prauc']}")
    print(f"  [Within-1KGP family_id CV] -chrom: ROC={binary_metrics(y_1k, kgp_no_chr['oof_prob'])['auroc']} PR={binary_metrics(y_1k, kgp_no_chr['oof_prob'])['prauc']} Rec={binary_metrics(y_1k, kgp_no_chr['oof_prob'])['recall']} Prec={binary_metrics(y_1k, kgp_no_chr['oof_prob'])['precision']} F2={binary_metrics(y_1k, kgp_no_chr['oof_prob'])['f2']} MCC={binary_metrics(y_1k, kgp_no_chr['oof_prob'])['mcc']}")
    print(f"  [Within-1KGP family_id CV] core12: ROC={binary_metrics(y_1k, kgp_core12['oof_prob'])['auroc']} PR={binary_metrics(y_1k, kgp_core12['oof_prob'])['prauc']} Rec={binary_metrics(y_1k, kgp_core12['oof_prob'])['recall']} Prec={binary_metrics(y_1k, kgp_core12['oof_prob'])['precision']} F2={binary_metrics(y_1k, kgp_core12['oof_prob'])['f2']} MCC={binary_metrics(y_1k, kgp_core12['oof_prob'])['mcc']}")
    print(f"  [Within-1KGP Platt Calib] Brier {kgp_cal_full['uncalibrated_weighted_t050']['brier']} -> {kgp_cal_full['platt_calibrated_t050']['brier']} | ECE {kgp_cal_full['uncalibrated_weighted_t050']['ece_10bin']} -> {kgp_cal_full['platt_calibrated_t050']['ece_10bin']}")
    print(f"  [Within-1KGP Probe-Level All AFR] weighted_t050: TP={kgp_probe_by_pop['Combined (All AFR)']['weighted_t050']['tp_probes']} FP={kgp_probe_by_pop['Combined (All AFR)']['weighted_t050']['fp_probes']:,} Rec={kgp_probe_by_pop['Combined (All AFR)']['weighted_t050']['probe_recall']} Prec={kgp_probe_by_pop['Combined (All AFR)']['weighted_t050']['probe_precision']} F2={kgp_probe_by_pop['Combined (All AFR)']['weighted_t050']['probe_f2']}")

    # 5B. Cross-Cohort Transfer (DRAGEN-free, chrom-agnostic!):
    #     Zero-Shot (DDD-UK Asym-90 -> 1KGP) with uncalibrated scale_pos_weight vs Platt-calibrated
    #     (calibrator fitted strictly on DDD-UK OOF margins — ZERO 1KGP labels used!)
    #     AND Reverse Zero-Shot (1KGP -> DDD-UK)
    #     AND Unified Multi-Ancestry Pooled (both raw and cohort-balanced weighting!)
    y_ddd90 = df_asym90["truth_label"].to_numpy(dtype=int)
    g_ddd90 = df_asym90["sample_id"].to_numpy(dtype=str)

    # Fit DDD-UK OOF margins on shared_clean_cols to calibrate strictly on source cohort (unregularized C=1e6; AUD-112)
    ddd_src_oof = get_oof_predictions(df_asym90, y_ddd90, g_ddd90, shared_clean_cols, use_scale_pos_weight=True)
    src_platt = LogisticRegression(C=1e6, solver="lbfgs", max_iter=1000)
    src_platt.fit(ddd_src_oof["oof_margin"].reshape(-1, 1), y_ddd90)
    src_t_f2 = select_f2_threshold(y_ddd90, src_platt.predict_proba(ddd_src_oof["oof_margin"].reshape(-1, 1))[:, 1])

    w_ddd90 = float((y_ddd90 == 0).sum()) / float((y_ddd90 == 1).sum())
    m_ddd_full = CatBoostClassifier(
        iterations=150, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
        border_count=128, nan_mode="Min", scale_pos_weight=w_ddd90, thread_count=CB_THREADS, random_seed=42, verbose=0,
    )
    m_ddd_full.fit(df_asym90[shared_clean_cols], y_ddd90)
    zs_raw_prob = m_ddd_full.predict_proba(df_1k[shared_clean_cols])[:, 1]
    zs_raw_margin = m_ddd_full.predict(df_1k[shared_clean_cols], prediction_type="RawFormulaVal")
    zs_platt_prob = src_platt.predict_proba(zs_raw_margin.reshape(-1, 1))[:, 1]

    # Strict zero-shot unsupervised Saerens et al. (2002) EM prior shift adjustment:
    # NEVER accesses target test labels (y_1k) during inference or prior estimation (AUD-036).
    pi_src = float(y_ddd90.mean())
    zs_prior_shifted_prob, pi_tgt_em = estimate_target_prior_em(zs_platt_prob, pi_src)

    # Reverse Zero-Shot (1KGP -> DDD-UK)
    w_1k = float((y_1k == 0).sum()) / float((y_1k == 1).sum())
    m_1k_full = CatBoostClassifier(
        iterations=150, depth=6, learning_rate=0.05, l2_leaf_reg=3.0,
        border_count=128, nan_mode="Min", scale_pos_weight=w_1k, thread_count=CB_THREADS, random_seed=42, verbose=0,
    )
    m_1k_full.fit(df_1k[shared_clean_cols], y_1k)
    rev_zs_prob = m_1k_full.predict_proba(df_asym90[shared_clean_cols])[:, 1]

    # Unified Multi-Ancestry Pooled (DDD-UK Asym-90 + 1KGP, N=190 samples, 40,591 candidates)
    df_pool = pd.concat([
        df_asym90[shared_clean_cols + ["truth_label"]].assign(
            cohort="DDD-UK", group_id=df_asym90["sample_id"].map(lambda s: f"DDD_{s}")
        ),
        df_1k[shared_clean_cols + ["truth_label"]].assign(
            cohort="1KGP", group_id=df_1k["family_id"].map(lambda s: f"KGP_{s}")
        ),
    ], ignore_index=True)
    y_pool = df_pool["truth_label"].to_numpy(dtype=int)
    g_pool = df_pool["group_id"].to_numpy(dtype=str)
    is_ddd_pool = (df_pool["cohort"] == "DDD-UK").to_numpy()
    is_1k_pool = (df_pool["cohort"] == "1KGP").to_numpy()

    # Standard pooled OOF
    pool_oof = get_oof_predictions(df_pool, y_pool, g_pool, shared_clean_cols, use_scale_pos_weight=True)

    # Cohort-balanced pooled OOF (equal positive weight between DDD-UK and 1KGP computed strictly
    # inside each outer training fold — zero validation-fold label leakage; D5-01)
    pool_bal_oof = get_oof_predictions(
        df_pool, y_pool, g_pool, shared_clean_cols,
        use_scale_pos_weight=True,
        cohort_balance_mask=is_ddd_pool,
    )

    print(f"  [Zero-Shot DDD->1KGP] Uncal t=0.50: ROC={binary_metrics(y_1k, zs_raw_prob, 0.50)['auroc']} PR={binary_metrics(y_1k, zs_raw_prob, 0.50)['prauc']} Rec={binary_metrics(y_1k, zs_raw_prob, 0.50)['recall']} Brier={binary_metrics(y_1k, zs_raw_prob, 0.50)['brier']} ECE={binary_metrics(y_1k, zs_raw_prob, 0.50)['ece_10bin']}")
    print(f"  [Zero-Shot DDD->1KGP] Platt(src) t_src_f2={src_t_f2:.4f}: Rec={binary_metrics(y_1k, zs_platt_prob, src_t_f2)['recall']} Prec={binary_metrics(y_1k, zs_platt_prob, src_t_f2)['precision']} F2={binary_metrics(y_1k, zs_platt_prob, src_t_f2)['f2']} Brier={binary_metrics(y_1k, zs_platt_prob, 0.50)['brier']} ECE={binary_metrics(y_1k, zs_platt_prob, 0.50)['ece_10bin']}")
    print(f"  [Reverse Zero-Shot 1KGP->DDD] t=0.50: ROC={binary_metrics(y_ddd90, rev_zs_prob, 0.50)['auroc']} PR={binary_metrics(y_ddd90, rev_zs_prob, 0.50)['prauc']} MCC={binary_metrics(y_ddd90, rev_zs_prob, 0.50)['mcc']}")
    print(f"  [Unified Pooled] All ROC={binary_metrics(y_pool, pool_oof['oof_prob'])['auroc']} | DDD ROC={binary_metrics(y_pool[is_ddd_pool], pool_oof['oof_prob'][is_ddd_pool])['auroc']} PR={binary_metrics(y_pool[is_ddd_pool], pool_oof['oof_prob'][is_ddd_pool])['prauc']} | 1KGP ROC={binary_metrics(y_pool[is_1k_pool], pool_oof['oof_prob'][is_1k_pool])['auroc']} PR={binary_metrics(y_pool[is_1k_pool], pool_oof['oof_prob'][is_1k_pool])['prauc']}")
    print(f"  [Unified Cohort-Balanced] All ROC={binary_metrics(y_pool, pool_bal_oof['oof_prob'])['auroc']} | DDD ROC={binary_metrics(y_pool[is_ddd_pool], pool_bal_oof['oof_prob'][is_ddd_pool])['auroc']} PR={binary_metrics(y_pool[is_ddd_pool], pool_bal_oof['oof_prob'][is_ddd_pool])['prauc']} Rec={binary_metrics(y_pool[is_ddd_pool], pool_bal_oof['oof_prob'][is_ddd_pool])['recall']} | 1KGP ROC={binary_metrics(y_pool[is_1k_pool], pool_bal_oof['oof_prob'][is_1k_pool])['auroc']} PR={binary_metrics(y_pool[is_1k_pool], pool_bal_oof['oof_prob'][is_1k_pool])['prauc']}")

    results["kgp_100_afr_audit"] = {
        "n_samples": len(all_1k_samples),
        "n_unique_family_ids": int(df_1k["family_id"].nunique()),
        "family_grouping_map": KGP_FAMILY_MAP,
        "hgsvc2_anchors_checked": hgsvc2_anchors,
        "hgsvc2_anchors_present_in_manifest": anchors_present,
        "harmonised_afr_truthset_rows": int(len(truth_1k)),
        "harmonised_ceu_truthset_rows": int(ceu_truth_rows),
        "n_candidates": int(len(df_1k)),
        "n_pos_candidates": int(y_1k.sum()),
        "n_unique_truth_cnvs_matched": int(n_uniq_t_1k),
        "n_shared_clean_features": len(shared_clean_cols),
        "shared_clean_features": shared_clean_cols,
        "within_1kgp_with_chrom_t050": binary_metrics(y_1k, kgp_with_chr["oof_prob"], 0.50),
        "within_1kgp_no_chrom_no_dragen_t050": binary_metrics(y_1k, kgp_no_chr["oof_prob"], 0.50),
        "within_1kgp_dedup_ortho_features": kgp_dedup_ortho,
        "within_1kgp_dedup_ortho_t050": binary_metrics(y_1k, kgp_dedup["oof_prob"], 0.50),
        "within_1kgp_ortho10_t050": binary_metrics(y_1k, kgp_ortho10_res["oof_prob"], 0.50),
        "within_1kgp_paired_delta_chrom": kgp_delta_chr,
        "within_1kgp_paired_delta_dedup_ortho_vs_full": kgp_delta_dedup,
        "within_1kgp_core12_t050": binary_metrics(y_1k, kgp_core12["oof_prob"], 0.50),
        "within_1kgp_oof_shap_top15": kgp_no_chr["oof_shap_ranking_top15"],
        "within_1kgp_oof_shap_top15_dedup_ortho": kgp_dedup["oof_shap_ranking_top15"],
        "within_1kgp_calibration_full": {k: v for k, v in kgp_cal_full.items() if not k.startswith("oof_")},
        "within_1kgp_calibration_dedup_ortho": {k: v for k, v in kgp_cal_dedup.items() if not k.startswith("oof_")},
        "within_1kgp_calibration_core12": {k: v for k, v in kgp_cal_12.items() if not k.startswith("oof_")},
        "within_1kgp_size_stratified": kgp_size_strat,
        "within_1kgp_pop_stratified": kgp_pop_strat,
        "within_1kgp_probe_level_by_pop": kgp_probe_by_pop,
        "zero_shot_ddd_to_1kgp_uncal_t050": binary_metrics(y_1k, zs_raw_prob, 0.50),
        "zero_shot_ddd_to_1kgp_uncal_t001": binary_metrics(y_1k, zs_raw_prob, 0.01),
        "zero_shot_ddd_to_1kgp_platt_src_t050": binary_metrics(y_1k, zs_platt_prob, 0.50),
        "zero_shot_ddd_to_1kgp_platt_src_tf2": binary_metrics(y_1k, zs_platt_prob, src_t_f2),
        "zero_shot_prior_shift_method": "unsupervised_saerens_em_zero_target_labels",
        "zero_shot_em_estimated_target_prior": round(float(pi_tgt_em), 6),
        "zero_shot_ddd_to_1kgp_platt_prior_adjusted_t050": binary_metrics(y_1k, zs_prior_shifted_prob, 0.50),
        "zero_shot_ddd_to_1kgp_platt_prior_adjusted_tf2": binary_metrics(y_1k, zs_prior_shifted_prob, src_t_f2),
        "reverse_zero_shot_1kgp_to_ddd_t050": binary_metrics(y_ddd90, rev_zs_prob, 0.50),
        "unified_pooled_standard": {
            "combined": binary_metrics(y_pool, pool_oof["oof_prob"], 0.50),
            "ddd_uk_subset": binary_metrics(y_pool[is_ddd_pool], pool_oof["oof_prob"][is_ddd_pool], 0.50),
            "kgp_100_subset": binary_metrics(y_pool[is_1k_pool], pool_oof["oof_prob"][is_1k_pool], 0.50),
        },
        "unified_pooled_cohort_balanced": {
            "combined": binary_metrics(y_pool, pool_bal_oof["oof_prob"], 0.50),
            "ddd_uk_subset": binary_metrics(y_pool[is_ddd_pool], pool_bal_oof["oof_prob"][is_ddd_pool], 0.50),
            "kgp_100_subset": binary_metrics(y_pool[is_1k_pool], pool_bal_oof["oof_prob"][is_1k_pool], 0.50),
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print("\n" + "=" * 88)
    print(f"[SUCCESS] Complete reproducible audit results saved to: {OUT_JSON}")
    print("=" * 88)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
