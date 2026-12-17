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
"""Analytical in silico CNV candidate prioritisation engine powered by CatBoost.

Implements Pathway B analytical validation strictly separated from downstream clinical
pathogenicity scoring: patient-grouped nested StratifiedGroupKFold/GroupKFold CV,
fold-nested Platt sigmoid calibration, zero-leakage feature quarantine, Recursive
TreeSHAP pruning, Bayesian Optuna TPE tuning, patient-clustered block bootstrap CIs,
and per-carrier Hybrid Clinical Megabase Rescue on multi-sample cohort VCFs.
"""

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
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
try:
    from sklearn.model_selection import StratifiedGroupKFold
except ImportError:
    StratifiedGroupKFold = None
from sklearn.metrics import (
    precision_recall_curve,
    roc_curve,
    auc,
    average_precision_score,
    fbeta_score,
    matthews_corrcoef,
    confusion_matrix
)

# Suppress minor scientific package warnings to maintain clean, auditable log streams
warnings.filterwarnings('ignore')
logging.basicConfig(level=logging.INFO, format='%(asctime)s - [%(levelname)s] - %(message)s')


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
    from lib.interval_utils import IntervalIndex, norm_chrom as _norm_chrom, reciprocal_overlap as _reciprocal_overlap
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Write suppressed exception details to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
    IntervalIndex = None
    def _norm_chrom(c):
        """Normalise chromosome token to canonical chr-prefixed string."""
        s = str(c).strip()
        if s.lower().startswith('chr'):
            s = s[3:]
        return f"chr{s}" if s else ""
    def _reciprocal_overlap(s1, e1, s2, e2):
        """Compute bilateral reciprocal overlap min(ov/len1, ov/len2) on half-open intervals."""
        if e1 <= s1 or e2 <= s2:
            return 0.0
        ov = min(e1, e2) - max(s1, s2)
        return min(ov / float(e1 - s1), ov / float(e2 - s2)) if ov > 0 else 0.0
# ---------------------------------------------------------------------------

def parse_args():
    """
    Parses and sanitizes command-line arguments governing model training and VCF filtering.
    """
    parser = argparse.ArgumentParser(
        description="Train CatBoost classifier and perform in silico analytical validation on CNV VCFs."
    )
    parser.add_argument('--features-dir', required=True,
                        help="Directory housing per-sample feature matrix TSVs extracted across caller outputs.")
    parser.add_argument('--vcf-dir', default=None,
                        help="Directory housing consensus merged VCF files destined for analytical filtering (optional when --train-only is set).")
    parser.add_argument('--train-only', action='store_true',
                        help="Train and serialize catboost_model.cbm + calibrator/metrics without VCF annotation or filtering (used by --workflow train).")
    parser.add_argument('--truth-labels', default=None,
                        help="Path to gold-standard benchmark truth labels (required for OOF training; optional when --pretrained-model is provided for clinical inference).")
    parser.add_argument('--pretrained-model', default=None,
                        help="Optional path to a frozen pretrained CatBoost .cbm model for inference-only deployment on unlabelled clinical cohorts (e.g., DDD-Africa; D3-09).")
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
                        help="Optional sample ID mapping file.")
    parser.add_argument('--eval-metric', choices=['PRAUC', 'F2', 'MCC'], default='PRAUC',
                        help="Primary optimization metric for tuning and feature pruning (default: PRAUC).")
    parser.add_argument('--exclude-pangenome-features', action='store_true',
                        help="Exclude all pg_* pangenome features from training for paired ablation or linear-equivalent benchmarking.")
    parser.add_argument('--allow-mixed-aligner-pg-features', action='store_true',
                        help="Override automatic quarantine of pg_* features when a training cohort mixes linear and pangenome BAMs.")
    parser.add_argument('--calibrator-json', default=None,
                        help="Optional path to companion Platt calibrator JSON sidecar for --pretrained-model inference "
                             "(auto-discovered alongside <model>.calibration.json when omitted).")
    parser.add_argument('--allow-single-sample-cv', action='store_true',
                        help="Explicitly allow non-grouped StratifiedKFold fallback when N=1 patient (clearly flagged in outputs).")
    parser.add_argument('--clinical-mb-rescue', action='store_true', default=False,
                        help="Hybrid clinical Mb-scale rescue: retain multi-caller (>= min-callers) consensus CNVs >= min-bp "
                             "even when a healthy-control-trained CatBoost model assigns P < threshold (mitigates Mb-scale OOD size-shift).")
    parser.add_argument('--clinical-mb-rescue-min-bp', type=int, default=1000000,
                        help="Minimum CNV span in bp for --clinical-mb-rescue (default: 1000000 = 1.0 Mb).")
    parser.add_argument('--clinical-mb-rescue-min-callers', type=int, default=2,
                        help="Minimum supporting caller concordance (k) for --clinical-mb-rescue (default: 2).")
    return parser.parse_args()


# =============================================================================
# HYBRID CLINICAL MEGABASE-SCALE RESCUE (PER-CARRIER OOD SIZE-SHIFT GUARD)
# =============================================================================
# Why healthy-control-trained CatBoost models need an explicit Mb rescue gate:
#   When a CatBoost model is trained on healthy reference populations (such as
#   1000 Genomes controls), genuine >= 1.0 Mb deletions and duplications are
#   almost completely absent from the positive class, while huge single-caller
#   GC-wave / arm-drift false positives do occur in the negative class. As a
#   result, the model learns a negative out-of-distribution (OOD) prior for
#   megabase-scale spans and can assign P < 0.50 to real paediatric syndromic
#   CNVs (e.g. 22q11.2del, 15q11-q13, 1p36del) during clinical deployment!
#
#   The Hybrid Clinical Mb-Scale Rescue predicate protects those rare clinical
#   syndromes whenever BOTH conditions hold simultaneously:
#     1. Structural span >= 1.0 Mb (min_bp = 1,000,000 bp); AND
#     2. Multi-caller analytical concordance k >= 2 independent callers.
#   Crucially, on multi-sample cohort VCFs, _carrier_rescue_span_and_k evaluates
#   each individual carrier's own FORMAT/CONCORDANCE and FORMAT/S_POS..S_END so
#   that non-qualifying k = 1 single-caller bystanders on the same merged site
#   can be masked to (None, None) rather than piggybacking on another carrier's
#   qualifying k >= 2 rescue (see Stage 8 VCF annotation loop below).
# =============================================================================
def should_rescue_large_clinical_cnv(size_bp, num_callers, enabled=False, min_bp=1000000, min_callers=2):
    """
    Hybrid Clinical Mb-Scale Rescue predicate: returns True when enabled and a
    consensus call spans >= min_bp with >= min_callers supporting callers.
    Protects rare paediatric Mb-scale microdeletion/microduplication syndromes from
    out-of-distribution size-prior suppression in healthy-control-trained CatBoost models.
    """
    if not enabled:
        return False
    # Reject missing/non-integer spans or caller counts conservatively (fail closed).
    try:
        sz = int(size_bp)
        k = int(num_callers)
    except (TypeError, ValueError):
        return False
    return sz >= int(min_bp) and k >= int(min_callers)


def _carrier_rescue_span_and_k(record, sample_name, default_span, info_k):
    """Return (carrier_span_bp, carrier_k) for one sample on a VCF record."""
    # Prefer per-sample FORMAT/CONCORDANCE, then unique callers in FORMAT/TOOLS,
    # falling back to site-level info_k ONLY when per-sample metadata is absent.
    try:
        call = record.samples[sample_name]
    except Exception:
        return max(0, int(default_span)), info_k
    sk = 0
    c_val = call.get('CONCORDANCE', None)
    if c_val is not None:
        try:
            sk = int(c_val[0] if isinstance(c_val, (list, tuple)) else c_val)
        except (ValueError, TypeError):
            sk = 0
    if sk <= 0:
        t_val = call.get('TOOLS', None)
        if t_val is not None:
            if isinstance(t_val, (list, tuple)):
                toks = [str(x).strip() for x in t_val if str(x).strip() and str(x).strip() != '.']
            else:
                toks = [x.strip() for x in str(t_val).split(',') if x.strip() and x.strip() != '.']
            sk = len(set(toks))
    if sk <= 0:
        sk = info_k
    # Likewise prefer this carrier's own merged interval span (FORMAT/S_END - S_POS)
    # over the outer multi-sample site envelope so a short bystander never inherits a 1 Mb span.
    s_span = max(0, int(default_span))
    s_pos = call.get('S_POS', None)
    s_end = call.get('S_END', None)
    if s_pos is not None and s_end is not None:
        try:
            sp = int(s_pos[0] if isinstance(s_pos, (list, tuple)) else s_pos)
            se = int(s_end[0] if isinstance(s_end, (list, tuple)) else s_end)
            if se > sp:
                s_span = se - sp
        except (ValueError, TypeError):
            pass
    return s_span, sk


def _extract_record_caller_count_and_span(record, eval_samples=None, default_span=0):
    """
    Extract maximum (span_bp, caller_concordance) across actual carrier samples in a VCF record,
    preferring per-carrier FORMAT/CONCORDANCE + FORMAT/S_POS..S_END and falling back to INFO/NUM_TOOLS.
    """
    # Resolve site-level caller concordance fallback from INFO/NUM_TOOLS, CONCORDANCE, or TOOLS.
    info_k = 0
    try:
        if 'NUM_TOOLS' in record.info and record.info['NUM_TOOLS'] is not None:
            nt = record.info['NUM_TOOLS']
            info_k = int(nt[0] if isinstance(nt, (list, tuple)) else nt)
        elif 'CONCORDANCE' in record.info and record.info['CONCORDANCE'] is not None:
            nt = record.info['CONCORDANCE']
            info_k = int(nt[0] if isinstance(nt, (list, tuple)) else nt)
        elif 'TOOLS' in record.info and record.info['TOOLS']:
            tv = record.info['TOOLS']
            if isinstance(tv, (list, tuple)):
                toks = [str(x).strip() for x in tv if str(x).strip() and str(x).strip() != '.']
            else:
                toks = [x.strip() for x in str(tv).split(',') if x.strip() and x.strip() != '.']
            info_k = len(set(toks))
    except (ValueError, TypeError):
        info_k = 0

    # Take the strongest (k, span) tuple across active carriers to decide site-level eligibility;
    # Stage 8 then re-verifies every individual carrier to mask non-qualifying k = 1 bystanders.
    best_k = 0
    best_span = max(0, int(default_span))
    if eval_samples:
        for s in eval_samples:
            s_span, sk = _carrier_rescue_span_and_k(record, s, default_span, info_k)
            if (sk, s_span) > (best_k, best_span):
                best_k = sk
                best_span = s_span
    if best_k <= 0:
        best_k = info_k
    return best_span, best_k


# =============================================================================
# TRUTH-LABEL INGESTION & CALL-TO-TRUTH GEOMETRIC PROJECTION
# =============================================================================
# Benchmark cohorts supply gold-standard CNVs in two distinct formats:
#   1. Headered TSV/CSV manifests (sample_id, chrom, start, end, cnv_type[, label]);
#   2. Headerless 5/6-column pipeline BED files where column 4 vs column 5 can
#      appear in either order (SVTYPE, SAMPLE) or (SAMPLE, SVTYPE).
# Auto-detecting format from the first non-comment data line avoids brittle CLI
# flags while normalising chromosomes (stripping 'chr'), integer bounds, and
# polarity (DEL / DUP / CNV) uniformly across DDD-UK and 1KGP benchmarks.
# =============================================================================
def load_truth_labels(truth_file):
    """
    Ingests and harmonizes gold-standard truth annotations from headered TSV/CSV OR
    headerless 5/6-column pipeline truth BED files (e.g. ``chr1 10000 20000 DEL S1``; CRIT-09).

    Returns a DataFrame with columns:
    ['sample_id', 'chrom', 'start', 'end', 'cnv_type', 'truth_label'].
    """
    if not os.path.exists(truth_file) or os.path.getsize(truth_file) == 0:
        raise ValueError(f"Truth labels file is missing or empty: {truth_file}")

    # Peek first non-comment, non-blank line (stripping UTF-8 BOM) to auto-detect headerless BED
    first_data_line = None
    with open(truth_file, 'r', encoding='utf-8-sig', errors='replace') as fh:
        for raw in fh:
            s = raw.strip()
            if not s or s.startswith(('#', 'track', 'browser')):
                continue
            first_data_line = s
            break
    if not first_data_line:
        raise ValueError(f"Truth labels file contains no data records: {truth_file}")

    sep_char = ',' if (',' in first_data_line and '\t' not in first_data_line and len(first_data_line.split(',')) >= 4) else None
    first_tokens = [t.strip() for t in (first_data_line.split(',') if sep_char == ',' else first_data_line.split())]
    header_keywords = {
        'sample_id', 'egan_id', 'sample', 'egaf', 'egan',
        'chrom', 'chr', 'chromosome', 'start', 'pos', 'start_pos', 'begin',
        'end', 'stop', 'end_pos', 'cnv_type', 'svtype', 'type', 'event_type',
        'truth_label', 'label', 'class', 'validation_status',
    }
    def _is_int_tok(tok):
        """Return True if string token parses cleanly as an integer coordinate."""
        try:
            int(tok)
            return True
        except ValueError:
            return False

    is_headerless_bed = (
        len(first_tokens) >= 5
        and _is_int_tok(first_tokens[1])
        and _is_int_tok(first_tokens[2])
        and not any(t.lower() in header_keywords for t in first_tokens[:5])
    )

    if is_headerless_bed:
        read_kw = {'sep': ',', 'engine': 'python'} if sep_char == ',' else {'sep': r'\s+', 'engine': 'python'}
        df = pd.read_csv(truth_file, header=None, comment='#', encoding='utf-8-sig', **read_kw)
        # Disambiguate standard 5-col BED: (chr, start, end, DEL/DUP, sample_id) vs (chr, start, end, sample_id, DEL/DUP)
        c3_vals = set(df[3].astype(str).str.strip().str.upper().head(20))
        c4_vals = set(df[4].astype(str).str.strip().str.upper().head(20))
        sv_tokens = {'DEL', 'DUP', 'CNV', 'LOSS', 'GAIN', '<DEL>', '<DUP>', 'DELETION', 'DUPLICATION'}
        if c3_vals & sv_tokens:
            col_names = ['chrom', 'start', 'end', 'cnv_type', 'sample_id']
        elif c4_vals & sv_tokens:
            col_names = ['chrom', 'start', 'end', 'sample_id', 'cnv_type']
        else:
            col_names = ['chrom', 'start', 'end', 'cnv_type', 'sample_id']
        if df.shape[1] >= 6:
            col_names.append('truth_label')
            col_names.extend([f'extra_{i}' for i in range(6, df.shape[1])])
        df.columns = col_names[:df.shape[1]]
        logging.info(f"Auto-detected headerless truth BED ({df.shape[1]} columns, {len(df)} rows) in {truth_file}")
    else:
        try:
            df = pd.read_csv(truth_file, sep=r'\s+', engine='python', encoding='utf-8-sig')
            if len(df.columns) < 4:
                df = pd.read_csv(truth_file, sep=',', engine='python', encoding='utf-8-sig')
        except Exception:
            try:
                df = pd.read_csv(truth_file, sep='\t', encoding='utf-8-sig')
            except Exception:
                df = pd.read_csv(truth_file, sep=None, engine='python', encoding='utf-8-sig')

    # Semantic column dictionary: harmonizing diverse laboratory nomenclature into standard schema
    col_mapping = {}
    for col in df.columns:
        col_lower = str(col).lstrip('\ufeff').lower().strip()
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
    if df.empty:
        raise ValueError(
            f"Parsed 0 valid truth records from non-empty --truth-labels file '{truth_file}'. "
            "Verify column headers (sample_id, chrom, start, end, cnv_type[, truth_label]) or 5-column BED format."
        )

    # Enforce integer coordinate typing and string sample identifiers
    df['start'] = pd.to_numeric(df['start'], errors='coerce')
    df['end'] = pd.to_numeric(df['end'], errors='coerce')
    df['truth_label'] = pd.to_numeric(df['truth_label'], errors='coerce')
    df = df.dropna(subset=['start', 'end', 'truth_label'])
    if df.empty:
        raise ValueError(f"All rows in --truth-labels file '{truth_file}' had non-numeric coordinates/labels.")
    df['start'] = df['start'].astype(int)
    df['end'] = df['end'].astype(int)
    df['truth_label'] = df['truth_label'].astype(int)
    df['chrom'] = df['chrom'].astype(str).str.replace('^chr', '', regex=True, case=False)
    df['sample_id'] = df['sample_id'].astype(str).str.strip()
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
    Ingests and parses target capture probes into per-chromosome IntervalIndex structures
    for exact O(log N + k) nested/overlapping half-open interval queries (AUD-082).
    """
    if not probes_bed_path or not os.path.exists(probes_bed_path) or os.path.getsize(probes_bed_path) == 0:
        return {}
    probes_lookup = {}
    try:
        df = pd.read_csv(probes_bed_path, sep='\t', header=None, usecols=[0, 1, 2], comment='#')
        df[0] = df[0].astype(str).str.replace('^chr', '', regex=True, case=False)
        df[1] = df[1].astype(int)
        df[2] = df[2].astype(int)
        for chrom, grp in df.groupby(0):
            ivs = list(zip(grp[1].tolist(), grp[2].tolist()))
            if IntervalIndex is not None:
                probes_lookup[str(chrom)] = IntervalIndex(ivs)
            else:
                grp_sorted = grp.sort_values(1)
                probes_lookup[str(chrom)] = (grp_sorted[1].tolist(), grp_sorted[2].tolist())
        logging.info(f"Loaded target probe lookup across {len(probes_lookup)} chromosomes from {probes_bed_path}.")
    except Exception as e:
        logging.warning(f"Could not load probes lookup from {probes_bed_path}: {e}")
    return probes_lookup


def _probes_overlap(probes_entry, start, end):
    """Exact half-open [start, end) overlap check against an IntervalIndex or tuple fallback."""
    if probes_entry is None or end <= start:
        return False
    if IntervalIndex is not None and isinstance(probes_entry, IntervalIndex):
        return probes_entry.has_overlap(start, end)
    p_starts, p_ends = probes_entry
    for s, e in zip(p_starts, p_ends):
        if s >= end:
            break
        if e > start:
            return True
    return False


# =============================================================================
# CANDIDATE-TO-TRUTH LABEL ASSIGNMENT (EXON-BOUNDED vs BROAD ARRAY TRUTH)
# =============================================================================
# Projects each candidate consensus CNV onto gold-standard truth labels within
# the exact same (sample_id, chrom) and compatible copy-state polarity (DEL <-> DEL,
# DUP <-> DUP). Converts 1-based VCF POS to 0-based start before computing half-open
# overlap against BED truth intervals and target capture probes.
# A candidate receives truth_label = 1 if ANY of three harmonised overlap rules pass:
#   1. Bilateral reciprocal overlap: both ro_feature >= 0.50 and ro_truth >= 0.50;
#   2. Unilateral exome containment: ro_feature >= 0.50 on a broader array/WGS truth
#      interval (t_len >= f_len or ro_truth >= 0.10);
#   3. Probe-supported intersection: overlap covers >= 1 physical capture probe AND
#      ro_feature >= 0.20 (preventing tiny 1-bp boundary touches from labelling TPs).
# =============================================================================
def map_calls_to_truth(features_df, labels_df, min_reciprocal_overlap=0.5, probes_lookup=None):
    """
    Projects candidate consensus calls onto gold-standard truth annotations using
    unilateral overlap and target probe intersection.
    """
    features = features_df.copy()
    labels = labels_df.copy()

    features['chrom'] = features['chrom'].astype(str).str.replace('^chr', '', regex=True, case=False)
    labels['chrom'] = labels['chrom'].astype(str).str.replace('^chr', '', regex=True, case=False)
    features['cnv_type_norm'] = features['cnv_type'].apply(_normalise_cnv_type)
    labels['cnv_type_norm'] = labels['cnv_type'].apply(_normalise_cnv_type)

    features['start'] = features['start'].astype(int)
    features['end'] = features['end'].astype(int)
    labels['start'] = labels['start'].astype(int)
    labels['end'] = labels['end'].astype(int)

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
            # Convert 1-based VCF POS to 0-based start for half-open BED/probe overlap
            f_start = max(0, int(row['start']) - 1)
            f_end = max(f_start + 1, int(row['end']))
            f_len = max(1, f_end - f_start)
            f_type = row['cnv_type_norm']

            for t in truth_lookup[key]:
                if t['type'] != 'CNV' and f_type != 'CNV' and t['type'] != f_type:
                    continue

                t_start = int(t['start'])
                t_end = max(t_start + 1, int(t['end']))
                t_len = max(1, t_end - t_start)

                ov_start = max(f_start, t_start)
                ov_end = min(f_end, t_end)
                overlap = max(0, ov_end - ov_start)

                if overlap > 0:
                    ro_feature = overlap / f_len
                    ro_truth = overlap / t_len

                    is_bilateral = (ro_feature >= min_reciprocal_overlap and ro_truth >= min_reciprocal_overlap)
                    is_unilateral = (ro_feature >= min_reciprocal_overlap and (t_len >= f_len or ro_truth >= 0.10))

                    is_probe_supported = False
                    if probes_lookup and key[1] in probes_lookup:
                        is_probe_supported = _probes_overlap(probes_lookup[key[1]], ov_start, ov_end)

                    if is_bilateral or is_unilateral or (is_probe_supported and ro_feature >= 0.20):
                        if t['label'] == 1:
                            assigned_label = 1
                            break
                        assigned_label = t['label']

        truth_labels.append(assigned_label)

    features['truth_label'] = truth_labels
    return features


# =============================================================================
# PATIENT-GROUPED CROSS-VALIDATION (ZERO SAMPLE / SIBLING LEAKAGE GUARD)
# =============================================================================
# Why standard random K-fold splits are invalid for exome CNV classification:
#   A single patient exome emits dozens to hundreds of candidate CNVs sharing:
#     1. Identical sample-level library QC signatures (sample_penalty_omega,
#        sample_qc_tier, sequencing depth profile, and GC wave distortion); and
#     2. Correlated or split calls across nearby exons / inherited loci.
#   If candidate rows are split randomly, tree splits can memorise a patient's
#   library noise profile in training and recognise the same patient's remaining
#   calls in validation — inflating AU-ROC and PR-AUC while failing on unseen
#   clinical patients!
#
#   StratifiedGroupKFold (preferred) or GroupKFold keeps EVERY variant from a
#   given patient strictly in either train or validation, while stratifying
#   positive-carrier patients evenly across folds. For N = 1 single-patient
#   cohorts, this function refuses to silently fall back to leaky StratifiedKFold
#   unless --allow-single-sample-cv is explicitly requested by the user.
# =============================================================================
def _make_group_splitter(y, sample_ids, max_splits=5, random_seed=42, allow_single_sample_cv=False):
    """Build a StratifiedGroupKFold (preferred) or GroupKFold splitter safely.

    CRIT-09: Never silently downgrades an N=1 single-patient cohort to non-grouped
    StratifiedKFold (which leaks the same patient across train/val folds). Returns []
    unless ``allow_single_sample_cv=True`` is explicitly requested.
    """
    g_arr = np.asarray(sample_ids, dtype=str)
    y_arr = np.asarray(y, dtype=int)
    n_groups = len(np.unique(g_arr))
    pos_groups = len(np.unique(g_arr[y_arr == 1]))
    neg_groups = len(np.unique(g_arr[y_arr == 0]))
    if n_groups >= 2:
        # Cap fold count at available distinct patients; prefer StratifiedGroupKFold
        # whenever at least 2 positive-carrier and 2 negative-carrier patients exist.
        k = min(max_splits, n_groups)
        if StratifiedGroupKFold is not None and min(pos_groups, neg_groups) >= 2:
            k_strat = min(k, pos_groups, neg_groups)
            if k_strat >= 2:
                return list(StratifiedGroupKFold(n_splits=k_strat, shuffle=True, random_state=random_seed).split(np.zeros(len(y_arr)), y_arr, groups=g_arr))
        return list(GroupKFold(n_splits=k).split(np.zeros(len(y_arr)), y_arr, groups=g_arr))
    # Fail closed on N = 1 unless the caller explicitly opts into non-grouped CV.
    if not allow_single_sample_cv:
        return []
    min_class = min(int((y_arr == 1).sum()), int((y_arr == 0).sum()))
    if min_class < 2:
        return []
    from sklearn.model_selection import StratifiedKFold
    k = min(max_splits, min_class)
    return list(StratifiedKFold(n_splits=k, shuffle=True, random_state=random_seed).split(np.zeros(len(y_arr)), y_arr))


def _drop_constant_columns(X_train_df):
    """Return columns with >1 distinct finite value strictly inside a training fold (AUD-034)."""
    # Prune dead/all-NaN/constant features strictly using training-fold statistics
    # so validation-fold distributions never influence feature eligibility.
    keep = []
    for col in X_train_df.columns:
        vals = X_train_df[col].dropna()
        if vals.nunique() > 1:
            keep.append(col)
    return keep if keep else list(X_train_df.columns)


# =============================================================================
# FOLD-NESTED PLATT SIGMOID CALIBRATION & CLASS-IMBALANCE WEIGHTING
# =============================================================================
# Why raw CatBoost scores under scale_pos_weight = N_neg / N_pos need Platt calibration:
#   1. True CNVs are rare compared to false-positive exome segments (often 1:20
#      to 1:100). Setting scale_pos_weight = N_neg / N_pos prevents gradient
#      boosting from collapsing onto the majority-negative class, shifting raw
#      log-odds margins onto an effective 50/50 balanced prior.
#   2. Because each outer CV fold sees a slightly different N_neg / N_pos ratio
#      and tree depth/iteration count, raw validation probabilities across outer
#      folds do not sit on an identical probability scale, and they do NOT reflect
#      true cohort prevalence P(y=1 | x).
#   3. Fitting a 1-D unregularised logistic regression (Platt scaling, C = 1e6)
#      strictly on INNER patient-grouped out-of-fold raw margins inside each
#      outer training fold produces TWO leakage-free calibrated outputs:
#        * cal_bal  (class_weight='balanced'): aligned across all outer folds
#          for uniform pooling at decision threshold = 0.50;
#        * cal_prev (unweighted logistic fit): true prevalence-calibrated
#          posterior probability P(y = 1 | x) for calibration diagnostics.
# =============================================================================
def _calibrate_fold_scores_platt(fold_hp, X_tr, y_tr, g_tr, raw_va_margins, random_seed=42):
    """Fit inner-CV Platt sigmoid calibration strictly inside training fold (AUD-034).

    Calibrates raw CatBoost log-odds margins on inner OOF predictions using
    unregularized balanced logistic regression (C=1e6, class_weight='balanced') so
    probabilities pooled across outer folds share an identical calibrated 50/50
    balanced-prior decision scale (compatible with threshold=0.5), while also
    returning prevalence-calibrated probabilities for diagnostics.
    """
    n_pos_tr = int((y_tr == 1).sum())
    n_neg_tr = int((y_tr == 0).sum())
    pos_groups = len(np.unique(np.asarray(g_tr, dtype=str)[np.asarray(y_tr) == 1]))
    # Guard against tiny folds lacking enough positive patients for inner CV;
    # fall back cleanly to clipped sigmoid(margin) rather than overfitting Platt.
    if n_pos_tr < 4 or n_neg_tr < 4 or pos_groups < 2:
        raw_probs = 1.0 / (1.0 + np.exp(-np.clip(raw_va_margins, -30.0, 30.0)))
        return raw_probs, raw_probs

    # Generate inner patient-grouped OOF raw margins strictly within the outer training fold.
    inner_splits = _make_group_splitter(y_tr, g_tr, max_splits=min(3, pos_groups), random_seed=random_seed + 100)
    inner_oof_margins = np.full(len(y_tr), np.nan, dtype=float)
    for idx_i, (itr, iva) in enumerate(inner_splits):
        y_itr = y_tr.iloc[itr]
        if len(np.unique(y_itr)) < 2:
            continue
        hp_i = dict(fold_hp)
        hp_i['scale_pos_weight'] = float((y_itr == 0).sum()) / float((y_itr == 1).sum())
        hp_i['random_seed'] = random_seed + 100 + idx_i
        m_i = CatBoostClassifier(**hp_i)
        m_i.fit(X_tr.iloc[itr], y_itr)
        inner_oof_margins[iva] = m_i.predict(X_tr.iloc[iva], prediction_type='RawFormulaVal')

    valid = np.isfinite(inner_oof_margins)
    if valid.sum() < 6 or len(np.unique(y_tr.iloc[valid])) < 2:
        raw_probs = 1.0 / (1.0 + np.exp(-np.clip(raw_va_margins, -30.0, 30.0)))
        return raw_probs, raw_probs

    m_in = inner_oof_margins[valid].reshape(-1, 1)
    y_in = np.asarray(y_tr.iloc[valid], dtype=int)
    m_va = np.asarray(raw_va_margins, dtype=float).reshape(-1, 1)

    # Balanced-prior Platt for uniform cross-fold pooling at threshold = 0.50
    platt_bal = LogisticRegression(C=1e6, class_weight='balanced', solver='lbfgs', max_iter=500)
    platt_bal.fit(m_in, y_in)
    cal_bal = platt_bal.predict_proba(m_va)[:, 1]

    # Prevalence-calibrated Platt posterior P(y = 1 | x)
    platt_prev = LogisticRegression(C=1e6, solver='lbfgs', max_iter=500)
    platt_prev.fit(m_in, y_in)
    cal_prev = platt_prev.predict_proba(m_va)[:, 1]
    return cal_bal, cal_prev


def _sigmoid_margins(margins):
    """Map raw log-odds margins through the numerically clamped logistic sigmoid in (0, 1)."""
    # Clipping inputs to [-30, 30] eliminates IEEE-754 exp() overflow while keeping
    # output probabilities accurate to < 1e-13.
    arr = np.asarray(margins, dtype=float)
    return 1.0 / (1.0 + np.exp(-np.clip(arr, -30.0, 30.0)))


def _resolve_calibrator_path(model_path, explicit_path=None):
    """Locate companion Platt calibrator JSON sidecar next to a serialized .cbm model."""
    if explicit_path and os.path.exists(explicit_path):
        return explicit_path
    if not model_path:
        return None
    stem, _ = os.path.splitext(model_path)
    for cand in (f"{stem}.calibration.json", f"{model_path}.calibration.json"):
        if os.path.exists(cand):
            return cand
    return None


def _extract_model_scale_pos_weight(cb_model):
    """Extract training class imbalance weight from a loaded CatBoost model."""
    try:
        all_p = cb_model.get_all_params() or {}
        if 'scale_pos_weight' in all_p and all_p['scale_pos_weight'] is not None:
            spw = float(all_p['scale_pos_weight'])
            if np.isfinite(spw) and spw > 0:
                return spw
        cw = all_p.get('class_weights')
        if isinstance(cw, (list, tuple)) and len(cw) >= 2 and float(cw[0]) > 0:
            spw = float(cw[1]) / float(cw[0])
            if np.isfinite(spw) and spw > 0:
                return spw
    except Exception:
        pass
    return 1.0


# =============================================================================
# DEPLOYMENT PLATT SIDECAR SERIALISATION & POLARITY-CONSISTENT L2R FEATURE
# =============================================================================
# When training completes, _fit_deploy_platt_calibrator fits BOTH prevalence-
# calibrated and balanced-prior logistic calibrators strictly on pooled outer-CV
# OOF raw margins (never in-sample training margins, which are overconfident!).
# Serialising these two (coef, intercept) pairs into catboost_model.calibration.json
# lets frozen pretrained inference on unlabelled clinical cohorts (e.g. DDD-Africa)
# reproduce the exact calibrated probability scale without refitting on target data.
# =============================================================================
def _fit_deploy_platt_calibrator(oof_margins, y, feature_names, scale_weight, pg_active):
    """Fit prevalence- and balanced-prior Platt calibrators strictly on OOF raw margins (HIGH-05)."""
    m_arr = np.asarray(oof_margins, dtype=float)
    y_arr = np.asarray(y, dtype=int)
    valid = np.isfinite(m_arr)
    n_pos = int((y_arr[valid] == 1).sum())
    n_neg = int((y_arr[valid] == 0).sum())
    if valid.sum() < 4 or n_pos < 2 or n_neg < 2:
        return None
    m_col = m_arr[valid].reshape(-1, 1)
    y_v = y_arr[valid]
    platt_prev = LogisticRegression(C=1e6, solver='lbfgs', max_iter=500)
    platt_prev.fit(m_col, y_v)
    platt_bal = LogisticRegression(C=1e6, class_weight='balanced', solver='lbfgs', max_iter=500)
    platt_bal.fit(m_col, y_v)
    return {
        'schema_version': 1,
        'calibration_method': 'platt_oof_logistic',
        'feature_names': list(feature_names),
        'n_train': int(valid.sum()),
        'n_pos': n_pos,
        'n_neg': n_neg,
        'pi_train': round(float(n_pos) / float(n_pos + n_neg), 6),
        'scale_pos_weight': round(float(scale_weight), 6),
        'platt_prevalence': {
            'coef': float(platt_prev.coef_[0][0]),
            'intercept': float(platt_prev.intercept_[0]),
        },
        'platt_balanced': {
            'coef': float(platt_bal.coef_[0][0]),
            'intercept': float(platt_bal.intercept_[0]),
        },
        'pangenome_features_active': list(pg_active),
    }


# =============================================================================
# SIGNED POLARITY-CONCORDANT LOG2 RATIO (SIGN-FLIPPED BY DEL vs DUP)
# =============================================================================
# Raw log2 depth ratio is negative for true deletions (approx -1.0) and positive
# for true duplications (approx +0.58). Multiplying l2r by +1 for DUP (cnv_type=1)
# and -1 for DEL (cnv_type=0) produces a single unified biophysical strength score
# that is POSITIVE whenever read depth agrees with the called copy-state polarity
# and NEGATIVE on polarity-inverted caller artefacts (e.g. a <DEL> over a copy gain).
# =============================================================================
def _ensure_polarity_consistent_l2r(df):
    """Derive signed polarity-consistent log2 ratio (+ve when copy signal matches SVTYPE; HIGH-05)."""
    if 'polarity_consistent_l2r' in df.columns and df['polarity_consistent_l2r'].notna().any():
        return
    l2r_series = None
    for col in ('l2r_mean', 'log2_ratio', 'cnvkit_log2'):
        if col in df.columns:
            s = pd.to_numeric(df[col], errors='coerce')
            l2r_series = s if l2r_series is None else l2r_series.combine_first(s)
    if l2r_series is None or 'cnv_type' not in df.columns:
        return
    ct_num = pd.to_numeric(df['cnv_type'], errors='coerce')
    sign = np.where(ct_num == 1.0, 1.0, np.where(ct_num == 0.0, -1.0, np.nan))
    df['polarity_consistent_l2r'] = np.where(
        np.isfinite(l2r_series.to_numpy(dtype=float)) & np.isfinite(sign),
        np.round(l2r_series.to_numpy(dtype=float) * sign, 4),
        np.nan,
    )


# =============================================================================
# RECURSIVE TREESHAP FEATURE ELIMINATION (NESTED INSIDE TRAINING FOLD)
# =============================================================================
# Pruning collinear or noisy features via CatBoost's native RecursiveByShapValues
# reduces overfitting and sharpens clinical interpretability. Critically, this
# routine runs strictly inside each outer training fold (using an internal
# patient-grouped train/eval split of X_tr alone) so held-out validation patients
# never influence which features are kept.
# =============================================================================
def run_recursive_shap_feature_selection(X, y, sample_ids, n_features=12, eval_metric='PRAUC', random_seed=42):
    """
    Executes automated recursive feature pruning using CatBoost's native RecursiveByShapValues
    under StratifiedGroupKFold partitioning (AUD-034).
    """
    from catboost import CatBoostClassifier, Pool, EFeaturesSelectionAlgorithm

    # Drop constant / all-NaN columns strictly inside this training subset
    active_cols = _drop_constant_columns(X)
    X_act = X[active_cols]

    splits = _make_group_splitter(y, sample_ids, max_splits=5, random_seed=random_seed)
    if not splits:
        logging.warning("Insufficient groups/classes for Recursive SHAP feature selection; retaining active columns.")
        return list(X_act.columns), {}
    train_idx, eval_idx = splits[0]
    for tr_i, ev_i in splits:
        if len(np.unique(y.iloc[tr_i])) == 2 and len(np.unique(y.iloc[ev_i])) == 2:
            train_idx, eval_idx = tr_i, ev_i
            break

    X_train, y_train = X_act.iloc[train_idx], y.iloc[train_idx]
    X_eval, y_eval = X_act.iloc[eval_idx], y.iloc[eval_idx]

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
        nan_mode='Min',
        random_seed=random_seed,
        verbose=0
    )

    features_to_select = list(X_act.columns)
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
    Conducts zero-leakage Bayesian Hyperparameter Optimization via Optuna under
    StratifiedGroupKFold cross-validation (AUD-034).

    Never passes the scored validation fold (X_val, y_val) to CatBoost's eval_set /
    early_stopping_rounds, preventing validation-fold early-stopping leakage.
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

    # Pre-build deterministic StratifiedGroupKFold inner splits once so every Optuna
    # trial is evaluated on the exact same patient partitions (zero fold-jitter noise).
    inner_splits = _make_group_splitter(y, sample_ids, max_splits=5, random_seed=random_seed)

    def objective(trial):
        """Evaluate one Optuna hyperparameter proposal across patient-grouped inner CV folds."""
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

        # Score candidate hyperparameters strictly without passing (X_val, y_val) to
        # eval_set / early_stopping_rounds, eliminating validation-fold early-stopping leakage.
        scores = []
        for train_idx, val_idx in inner_splits:
            X_train, y_train = X.iloc[train_idx], y.iloc[train_idx]
            X_val, y_val = X.iloc[val_idx], y.iloc[val_idx]

            n_pos = int((y_train == 1).sum())
            n_neg = int((y_train == 0).sum())
            if n_pos == 0 or n_neg == 0 or len(np.unique(y_val)) < 2:
                continue
            scale_weight = float(n_neg) / float(n_pos)

            # Fit strictly on X_train without passing (X_val, y_val) to eval_set (AUD-034)
            model = CatBoostClassifier(**params, scale_pos_weight=scale_weight)
            model.fit(X_train, y_train, verbose=False)

            val_probs = model.predict_proba(X_val)[:, 1]
            val_preds = (val_probs >= 0.5).astype(int)

            # Support PR-AUC (default for imbalanced CNV triage), F2 (recall-weighted), or MCC.
            if eval_metric == 'PRAUC':
                score = float(average_precision_score(y_val, val_probs))
            elif eval_metric == 'F2':
                score = float(fbeta_score(y_val, val_preds, beta=2, zero_division=0))
            elif eval_metric == 'MCC':
                score = float(matthews_corrcoef(y_val, val_preds)) if len(np.unique(val_preds)) > 1 else 0.0
            else:
                score = float(average_precision_score(y_val, val_probs))
            scores.append(score)

        return float(np.mean(scores)) if scores else 0.0

    logging.info(f"Launching zero-leakage Bayesian Hyperparameter Search ({n_trials} trials, metric: {eval_metric}, StratifiedGroupKFold={len(inner_splits)})...")
    study = optuna.create_study(direction='maximize', sampler=optuna.samplers.TPESampler(seed=random_seed))
    study.optimize(objective, n_trials=n_trials)

    best_params = study.best_params
    logging.info(f"Bayesian Optimization Completed. Optimal Mean {eval_metric}: {study.best_value:.4f}")
    logging.info(f"Optimal Hyperparameter Ensemble: {best_params}")
    return best_params, float(study.best_value)


def main():
    """Run the complete Pathway B CatBoost training, calibration, bootstrap, and VCF filtering workflow."""
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    # -------------------------------------------------------------------------
    # STAGE 1: Feature Matrix Aggregation & Sample-ID Crosswalk Ingestion
    # -------------------------------------------------------------------------
    # Recursively discovers per-sample *_features.tsv tables emitted by Stage 6
    # feature_extraction.py, concatenates them into a cohort-wide candidate matrix,
    # and optionally translates sample IDs via --map-file so feature rows, truth
    # BED intervals, and multi-sample VCF columns share canonical identifiers.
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
    # STAGE 2: Inference-Only Mode (--pretrained-model) OR Truthset Projection
    # -------------------------------------------------------------------------
    has_pretrained = bool(args.pretrained_model and os.path.exists(args.pretrained_model))
    has_truth = bool(args.truth_labels and os.path.exists(args.truth_labels))

    if not has_pretrained and not has_truth:
        logging.error(
            "Either --truth-labels (training/OOF CV mode) or --pretrained-model <.cbm> "
            "(clinical inference-only mode) must be provided and exist."
        )
        sys.exit(2)

    if has_truth:
        truth_df = load_truth_labels(args.truth_labels)
        if args.map_file and 'id_map' in locals() and id_map:
            truth_df['sample_id'] = truth_df['sample_id'].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))
        logging.info(f"Loaded {len(truth_df)} validated gold-standard truth intervals.")
        probes_lookup = load_probes_lookup(args.probes_bed) if args.probes_bed else None
        merged = map_calls_to_truth(features_all, truth_df, probes_lookup=probes_lookup)
    else:
        merged = features_all.copy()
        merged['chrom'] = merged['chrom'].astype(str).str.replace('^chr', '', regex=True, case=False)
        if 'cnv_type' in merged.columns:
            merged['cnv_type_norm'] = merged['cnv_type'].apply(_normalise_cnv_type)
        else:
            merged['cnv_type_norm'] = 'CNV'
        merged['start'] = merged['start'].astype(int)
        merged['end'] = merged['end'].astype(int)
        merged['truth_label'] = np.nan

    # Ensure numeric polarity encoding (DEL=0, DUP=1) and signed polarity_consistent_l2r (HIGH-05)
    if 'cnv_type' in merged.columns and not pd.api.types.is_numeric_dtype(merged['cnv_type']):
        merged['cnv_type'] = merged['cnv_type_norm'].map({'DEL': 0.0, 'DUP': 1.0})
    _ensure_polarity_consistent_l2r(merged)

    # -------------------------------------------------------------------------
    # STAGE 3: Feature-Contract Lock & Zero-Leakage Exclusions
    # -------------------------------------------------------------------------
    # Why these four classes of columns are strictly excluded from CatBoost:
    #   1. Breakpoint-refinement flags ('is_precise', 'is_sv_refined'):
    #      In short-read exomes, true CNV breakpoints usually lie inside uncaptured
    #      introns, so split-read refinement succeeds on only a small minority of
    #      calls. Feeding refinement flags into CatBoost would penalise genuine
    #      multi-exon read-depth deletions simply because their breakends sit off-bait.
    #   2. Clinical pathogenicity priors ('strvctvre', 'strvctvre_score',
    #      'phen2gene_score', 'biological_priority_score'):
    #      Under Pathway B separation, Stage 7 validates *physical analytical truth*
    #      blind to disease phenotype; including pathogenicity priors would create
    #      circularity with Stage 9/14 clinical scoring and drop benign true CNVs
    #      needed for unbiased benchmark evaluation.
    #   3. Genomic coordinates & chromosome identity ('chrom_encoded', 'start', 'end'):
    #      Prevents trees from memorising cohort-specific karyotype hotspots (e.g.
    #      recurrent 22q11.2 or chrX loci) instead of learning transferable biophysical
    #      signal-to-noise patterns that generalise from DDD-UK/1KGP to DDD-Africa.
    #      (Note: DRAGEN outputs are similarly kept absent from cross-cohort open-source
    #      models unless DRAGEN is genuinely available across both train and target cohorts.)
    #   4. Exact collinear duplicate aliases ('is_gcnv', 'number_of_callers',
    #      'bin_weight', 'depth_ratio'):
    #      Retained in the feature TSV for backward compatibility, but excluded here
    #      so TreeSHAP attribution is never split arbitrarily across identical twins.
    # -------------------------------------------------------------------------
    excluded_cols = [
        'sample_id', 'chrom', 'chrom_encoded', 'start', 'end', 'cnv_type_norm',
        'is_precise', 'is_sv_refined', 'strvctvre_score', 'biological_priority_score',
        'strvctvre', 'phen2gene_score',
        # Exact collinear duplicate aliases produced for backward-compatible TSV export (AUD-034)
        'is_gcnv', 'number_of_callers', 'bin_weight', 'depth_ratio',
    ]
    X_cols = [c for c in merged.columns if c not in excluded_cols and c != 'truth_label']

    # Isolate continuous and discrete numerical columns for CatBoost ingestion
    X = merged[X_cols].select_dtypes(include=[np.number])
    sample_ids = merged['sample_id'].astype(str)

    # -------------------------------------------------------------------------
    # Pangenome Feature Governance & Mixed-Aligner Confounding Guard:
    # Because CatBoost uses nan_mode='Min', mixing vg giraffe pangenome BAMs
    # (finite pg_* values) with linear BWA-MEM BAMs (all-NaN pg_* columns) in
    # the same training run lets decision trees branch on "pg_* is NaN" as an
    # aligner/batch proxy rather than CNV biology! Whenever 0 < n_pg < n_total
    # training samples carry pg_* metrics, we auto-quarantine all pg_* columns
    # unless --allow-mixed-aligner-pg-features is explicitly passed.
    # -------------------------------------------------------------------------
    pg_cols_present = [c for c in X.columns if c.startswith('pg_')]
    bam_pg_cols = [c for c in pg_cols_present if c != 'pg_refgap_overlap_pct']
    mixed_aligner_quarantined = False
    pangenome_sample_coverage = {'n_pg_samples': 0, 'n_total_samples': int(sample_ids.nunique())}
    if bam_pg_cols:
        sample_has_pg = merged.groupby(sample_ids)[bam_pg_cols].apply(lambda d: bool(d.notna().any().any()))
        n_pg_samples = int(sample_has_pg.sum())
        n_tot_samples = int(len(sample_has_pg))
        pangenome_sample_coverage = {'n_pg_samples': n_pg_samples, 'n_total_samples': n_tot_samples}
    else:
        n_pg_samples = 0
        n_tot_samples = int(sample_ids.nunique())

    if args.exclude_pangenome_features and pg_cols_present:
        X = X.drop(columns=pg_cols_present)
        logging.info(f"Excluded {len(pg_cols_present)} pangenome pg_* feature(s) via --exclude-pangenome-features: {pg_cols_present}")
    elif (not has_pretrained) and bam_pg_cols and (0 < n_pg_samples < n_tot_samples):
        if not args.allow_mixed_aligner_pg_features:
            X = X.drop(columns=pg_cols_present)
            mixed_aligner_quarantined = True
            logging.warning(
                f"MIXED-ALIGNER CONFOUNDING GUARD: {n_pg_samples}/{n_tot_samples} training samples carry "
                f"pangenome BAM pg_* features while {n_tot_samples - n_pg_samples}/{n_tot_samples} are linear/NaN. "
                f"Auto-quarantining {len(pg_cols_present)} pg_* feature(s) to prevent CatBoost nan_mode='Min' "
                f"from exploiting aligner provenance as a batch shortcut. Pass --allow-mixed-aligner-pg-features to override."
            )
        else:
            logging.warning(
                f"MIXED-ALIGNER OVERRIDE ACTIVE (--allow-mixed-aligner-pg-features): retaining pg_* features "
                f"across {n_pg_samples}/{n_tot_samples} pangenome samples."
            )

    logging.info(f"Ingested {X.shape[1]} orthogonal candidate features (chrom_encoded & exact duplicates excluded): {list(X.columns)}")
    tractability_cols = [c for c in X.columns if 'consensus' in c or 'poor_target' in c]
    if tractability_cols:
        logging.info(f"Target Tractability Penalisation active with features: {tractability_cols}")
    pg_active_cols = [c for c in X.columns if c.startswith('pg_') and X[c].dropna().nunique() > 1]
    if pg_active_cols:
        logging.info(f"Pangenome graph alignment features active ({len(pg_active_cols)}): {pg_active_cols}")

    calibrator_used_path = None
    evaluation_protocol_label = "Nested Patient-Grouped Out-of-Fold Cross-Validation"
    evaluation_mode_key = "nested_stratified_patient_grouped_oof_cv"
    if has_pretrained:
        # ---------------------------------------------------------------------
        # FROZEN PRETRAINED INFERENCE PATH (FEATURE-CONTRACT LOCK + PLATT SIDECAR)
        # ---------------------------------------------------------------------
        # Reconstructs the EXACT ordered feature matrix expected by the serialised
        # CatBoost .cbm model (filling any absent feature with NaN for native
        # nan_mode='Min' routing, and warning loudly if >90% of pangenome pg_*
        # columns are NaN on a linear-aligned target cohort).
        # Applies the companion OOF Platt calibrator sidecar (.calibration.json)
        # to raw log-odds margins when present; refuses to mislabel raw skewed
        # scale_pos_weight scores as calibrated if the sidecar is missing.
        # ---------------------------------------------------------------------
        logging.info(f"Inference-only deployment mode: loading frozen CatBoost model from {args.pretrained_model}")
        pretrained_model = CatBoostClassifier()
        pretrained_model.load_model(args.pretrained_model)
        model_features = list(pretrained_model.feature_names_ or [])
        if not model_features:
            model_features = list(X.columns)
        # Align inference columns strictly in the model's frozen feature order (feature-contract lock).
        X_infer = pd.DataFrame(index=merged.index)
        missing_feats = []
        for mf in model_features:
            if mf in merged.columns:
                X_infer[mf] = pd.to_numeric(merged[mf], errors='coerce')
            else:
                X_infer[mf] = np.nan
                missing_feats.append(mf)
        if missing_feats:
            logging.warning(
                f"Pretrained model expects {len(missing_feats)} feature(s) absent from cohort matrix "
                f"(filled with NaN for native CatBoost nan_mode handling): {missing_feats}"
            )
        # Cross-aligner domain-shift warning guard when a pangenome-trained model scores linear BAMs
        pg_model_feats = [mf for mf in model_features if mf.startswith('pg_')]
        if pg_model_feats:
            high_miss_pg = [mf for mf in pg_model_feats if len(X_infer) > 0 and float(X_infer[mf].isna().mean()) > 0.90]
            if high_miss_pg:
                logging.warning(
                    f"CROSS-ALIGNER DOMAIN SHIFT WARNING: Pretrained model relies on {len(pg_model_feats)} pangenome "
                    f"pg_* feature(s), of which {len(high_miss_pg)} exceed 90% NaN in this inference cohort ({high_miss_pg}). "
                    f"Realign this cohort with --enable_pangenome_realign true or deploy a linear-trained .cbm model."
                )

        raw_margins = pretrained_model.predict(X_infer, prediction_type='RawFormulaVal')
        raw_probs = pretrained_model.predict_proba(X_infer)[:, 1]
        model_spw = _extract_model_scale_pos_weight(pretrained_model)

        cal_path = _resolve_calibrator_path(args.pretrained_model, args.calibrator_json)
        cal_meta = None
        if cal_path:
            try:
                with open(cal_path, 'r', encoding='utf-8') as cf:
                    cal_meta = json.load(cf)
                calibrator_used_path = cal_path
            except Exception as e:
                logging.warning(f"Failed to load companion calibrator sidecar {cal_path}: {e}")
                cal_meta = None

        if cal_meta and isinstance(cal_meta.get('platt_prevalence'), dict):
            pp = cal_meta['platt_prevalence']
            oof_probs_calibrated = _sigmoid_margins(float(pp['coef']) * raw_margins + float(pp['intercept']))
            if isinstance(cal_meta.get('platt_balanced'), dict):
                pb = cal_meta['platt_balanced']
                probs = _sigmoid_margins(float(pb['coef']) * raw_margins + float(pb['intercept']))
            else:
                probs = raw_probs
            if cal_meta.get('scale_pos_weight'):
                model_spw = float(cal_meta['scale_pos_weight'])
            logging.info(
                f"Applied companion Platt calibrator sidecar ({os.path.basename(cal_path)}): "
                f"scale_pos_weight={model_spw:.2f}, pi_train={cal_meta.get('pi_train')}"
            )
        else:
            probs = raw_probs
            # HIGH-05: Refuse to label raw scale_pos_weight-skewed probabilities as Platt-calibrated!
            oof_probs_calibrated = np.full(len(merged), np.nan, dtype=float)
            logging.warning(
                f"No companion Platt calibrator sidecar (.calibration.json) found for {os.path.basename(args.pretrained_model)} "
                f"(model scale_pos_weight={model_spw:.2f}). Leaving pred_prob_calibrated=NaN instead of mislabelling raw skewed scores."
            )

        selected_features = model_features
        n_pos = int((merged['truth_label'] == 1).sum()) if has_truth else 0
        n_neg = int((merged['truth_label'] == 0).sum()) if has_truth else 0
        scale_weight = model_spw if (not has_truth or n_pos == 0) else (float(n_neg) / float(n_pos))
        y = merged['truth_label'].fillna(0).astype(int) if has_truth else pd.Series(np.zeros(len(merged), dtype=int))
        oof_shap_full = np.zeros((len(merged), len(model_features)), dtype=float)
        col_to_idx = {c: i for i, c in enumerate(model_features)}
        try:
            from catboost import Pool
            shap_raw = pretrained_model.get_feature_importance(Pool(X_infer), type='ShapValues')
            oof_shap_full = shap_raw[:, :-1]
            shap_df = pd.DataFrame(oof_shap_full, columns=model_features)
            shap_df.insert(0, 'sample_id', merged['sample_id'].values)
            shap_df.to_csv(os.path.join(args.output_dir, 'catboost_shap_values.tsv'), sep='\t', index=False)
        except Exception as e:
            logging.warning(f"Pretrained-model SHAP export skipped: {e}")
    else:
        y = merged['truth_label'].astype(int)
        # Compute cohort-level class imbalance weight: W_pos = N_neg / N_pos (reported & used for deployment model)
        n_neg = int((y == 0).sum())
        n_pos = int((y == 1).sum())
        scale_weight = float(n_neg) / float(n_pos) if n_pos > 0 else 1.0
        logging.info(f"Cohort Distribution: Negatives={n_neg}, Positives={n_pos}. ScalePosWeight={scale_weight:.4f}")

        # -------------------------------------------------------------------------
        # STAGES 4 & 5: Nested Zero-Leakage Patient-Grouped Out-of-Fold Evaluation
        # -------------------------------------------------------------------------
        # Every adaptive preprocessing and tuning decision — dropping constant
        # columns, Recursive TreeSHAP feature pruning, Optuna Bayesian TPE
        # hyperparameter search, scale_pos_weight calculation, and inner-CV Platt
        # sigmoid calibration — is executed STRICTLY INSIDE each outer training
        # fold so held-out validation patients remain 100% unseen until scoring.
        # After all outer folds finish, a single deployment model (catboost_model.cbm)
        # and its OOF Platt sidecar (catboost_model.calibration.json) are fit on
        # the full cohort using consensus hyperparameters (median across folds)
        # strictly for downstream external-cohort inference (never evaluated in-sample).
        # -------------------------------------------------------------------------
        cb_threads = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else min(4, os.cpu_count() or 2)
        base_model_params = {
            'iterations': 150,
            'depth': 6,
            'learning_rate': 0.05,
            'l2_leaf_reg': 3.0,
            'nan_mode': 'Min',
            'thread_count': max(1, min(4, cb_threads)),
            'verbose': 0,
        }

        selected_features = list(X.columns)
        oof_shap_full = np.zeros((len(merged), X.shape[1]), dtype=float)
        oof_probs_calibrated = np.zeros(len(merged), dtype=float)
        col_to_idx = {c: i for i, c in enumerate(X.columns)}
        fold_records = []

        if n_pos == 0 or n_neg == 0:
            logging.warning("Single-class target partition. Assigning deterministic probability bounds (cannot fit binary classifier).")
            probs = np.ones(len(merged), dtype=float) if n_pos > 0 else np.zeros(len(merged), dtype=float)
            oof_probs_calibrated = probs.copy()
        else:
            unique_patients = np.unique(sample_ids)
            n_groups = len(unique_patients)
            outer_splits = _make_group_splitter(
                y, sample_ids, max_splits=5, random_seed=42,
                allow_single_sample_cv=args.allow_single_sample_cv,
            )
            from catboost import Pool

            if not outer_splits:
                evaluation_mode_key = "warning_non_grouped_fallback_direct_fit"
                evaluation_protocol_label = (
                    f"WARNING: NON-GROUPED FALLBACK (N={n_groups} patient(s); patient-grouped CV requires >= 2 patients)"
                )
                logging.warning(
                    f"Small-cohort fallback: insufficient patients/class counts for K>=2 patient-grouped CV "
                    f"(n_groups={n_groups}, n_pos={n_pos}, n_neg={n_neg}). Fitting direct model on full dataset."
                )
                active_global_cols = _drop_constant_columns(X)
                selected_features = active_global_cols
                deploy_params = dict(base_model_params)
                deploy_params['scale_pos_weight'] = scale_weight
                deploy_params['random_seed'] = 42
                if len(y) < 10:
                    deploy_params['bootstrap_type'] = 'No'
                    deploy_params['depth'] = min(deploy_params.get('depth', 6), 3)
                deploy_model = CatBoostClassifier(**deploy_params)
                deploy_model.fit(X[selected_features], y)
                deploy_model.save_model(os.path.join(args.output_dir, 'catboost_model.cbm'))
                probs = deploy_model.predict_proba(X[selected_features])[:, 1]
                oof_probs_calibrated = probs.copy()
                try:
                    full_pool = Pool(X[selected_features], y)
                    shap_raw = deploy_model.get_feature_importance(full_pool, type='ShapValues')
                    feat_indices = [col_to_idx[c] for c in selected_features]
                    oof_shap_full[:, feat_indices] = shap_raw[:, :-1]
                except Exception as e:
                    logging.warning(f"Small-cohort SHAP computation skipped: {e}")
            else:
                if n_groups < 2:
                    evaluation_mode_key = "warning_non_grouped_single_sample_cv"
                    evaluation_protocol_label = (
                        f"WARNING: NON-GROUPED FALLBACK (N={n_groups} patient; --allow-single-sample-cv StratifiedKFold)"
                    )
                    logging.warning(
                        f"NON-GROUPED SINGLE-SAMPLE CV ACTIVE (N={n_groups} patient): StratifiedKFold splits observations "
                        f"within the same patient and does NOT prevent patient leakage."
                    )
                else:
                    logging.info(f"Executing nested {len(outer_splits)}-fold patient-grouped Out-of-Fold CV across {n_groups} patients...")

                oof_probs = np.zeros(len(merged), dtype=float)
                oof_raw_margins = np.full(len(merged), np.nan, dtype=float)
                feature_votes = {c: 0 for c in X.columns}

                for fold_idx, (tr_idx, va_idx) in enumerate(outer_splits):
                    X_tr_raw, y_tr, g_tr = X.iloc[tr_idx], y.iloc[tr_idx], sample_ids.iloc[tr_idx]
                    X_va_raw, y_va = X.iloc[va_idx], y.iloc[va_idx]

                    # Guard invariant: strict patient disjointness between train and validation folds
                    if n_groups >= 2:
                        overlap_pts = set(g_tr.unique()).intersection(set(sample_ids.iloc[va_idx].unique()))
                        if overlap_pts:
                            raise RuntimeError(f"Patient leakage detected in fold {fold_idx}: {overlap_pts}")

                    n_pos_tr = int((y_tr == 1).sum())
                    n_neg_tr = int((y_tr == 0).sum())
                    if n_pos_tr == 0 or n_neg_tr == 0:
                        logging.warning(f"Fold {fold_idx}: single-class training split (pos={n_pos_tr}, neg={n_neg_tr}).")
                        fill_v = 1.0 if n_pos_tr > 0 else 0.0
                        oof_probs[va_idx] = fill_v
                        oof_probs_calibrated[va_idx] = fill_v
                        continue

                    # Drop dead / constant / all-NaN columns strictly inside training fold (AUD-034)
                    active_fold_cols = _drop_constant_columns(X_tr_raw)
                    X_tr = X_tr_raw[active_fold_cols]
                    X_va = X_va_raw[active_fold_cols]

                    # Nested Stage 4: Recursive SHAP feature pruning strictly inside training fold
                    if args.select_features:
                        fold_feats, _ = run_recursive_shap_feature_selection(
                            X_tr, y_tr, g_tr,
                            n_features=args.n_features,
                            eval_metric=args.eval_metric,
                            random_seed=42 + fold_idx,
                        )
                    else:
                        fold_feats = list(active_fold_cols)

                    for f_name in fold_feats:
                        feature_votes[f_name] = feature_votes.get(f_name, 0) + 1

                    # Nested Stage 5: Zero-leakage Bayesian Optuna tuning strictly inside training fold
                    fold_hp = dict(base_model_params)
                    fold_inner_score = 0.0
                    if args.tune_hyperparameters:
                        best_bp, fold_inner_score = run_group_aware_optuna_tuning(
                            X_tr[fold_feats], y_tr, g_tr,
                            n_trials=args.n_trials,
                            eval_metric=args.eval_metric,
                            random_seed=42 + fold_idx,
                        )
                        fold_hp.update(best_bp)

                    # Compute fold-specific inverse-prevalence weight: w_fold = N_neg_tr / N_pos_tr.
                    # Recomputing inside each fold guarantees zero label-prevalence leakage from X_va.
                    fold_scale_weight = float(n_neg_tr) / float(n_pos_tr)
                    fold_hp['scale_pos_weight'] = fold_scale_weight
                    fold_hp['random_seed'] = 42 + fold_idx

                    fold_model = CatBoostClassifier(**fold_hp)
                    fold_model.fit(X_tr[fold_feats], y_tr)

                    # Out-of-fold margins calibrated via fold-nested Platt scaling so pooled
                    # OOF scores share a uniform calibrated 50/50 balanced decision scale
                    # across folds (va_probs_bal) alongside prevalence posteriors (va_probs_prev).
                    va_margins = fold_model.predict(X_va[fold_feats], prediction_type='RawFormulaVal')
                    oof_raw_margins[va_idx] = va_margins
                    va_probs_bal, va_probs_prev = _calibrate_fold_scores_platt(
                        fold_hp, X_tr[fold_feats], y_tr, g_tr, va_margins, random_seed=42 + fold_idx
                    )
                    oof_probs[va_idx] = va_probs_bal
                    oof_probs_calibrated[va_idx] = va_probs_prev

                    # Out-of-fold TreeSHAP attributions on held-out validation patients
                    try:
                        va_pool = Pool(X_va[fold_feats], y_va)
                        shap_raw = fold_model.get_feature_importance(va_pool, type='ShapValues')
                        shap_vals = shap_raw[:, :-1]
                        feat_indices = [col_to_idx[c] for c in fold_feats]
                        oof_shap_full[np.ix_(va_idx, feat_indices)] = shap_vals
                    except Exception as e:
                        logging.warning(f"Fold {fold_idx}: OOF SHAP computation skipped: {e}")

                    fold_prauc = float(average_precision_score(y_va, va_probs_bal)) if len(np.unique(y_va)) > 1 else float('nan')
                    fold_records.append({
                        'fold': fold_idx,
                        'n_train': int(len(tr_idx)),
                        'n_val': int(len(va_idx)),
                        'n_pos_val': int((y_va == 1).sum()),
                        'val_prauc': None if math.isnan(fold_prauc) else round(fold_prauc, 4),
                        'inner_cv_score': round(float(fold_inner_score), 4),
                        'hyperparameters': {k: v for k, v in fold_hp.items() if k in ('iterations', 'depth', 'learning_rate', 'l2_leaf_reg', 'border_count', 'rsm')},
                        'selected_features': fold_feats,
                    })

                probs = oof_probs

                # Consensus selected features ranked by outer-fold stability then mean |OOF SHAP|
                active_global_cols = _drop_constant_columns(X)
                if args.select_features:
                    mean_abs_oof_shap = np.mean(np.abs(oof_shap_full), axis=0)
                    ranked_cols = sorted(
                        active_global_cols,
                        key=lambda c: (feature_votes.get(c, 0), float(mean_abs_oof_shap[col_to_idx[c]])),
                        reverse=True,
                    )
                    selected_features = ranked_cols[:args.n_features]
                    feat_path = os.path.join(args.output_dir, 'selected_features.txt')
                    with open(feat_path, 'w') as f:
                        for feat in selected_features:
                            f.write(f"{feat}\n")
                    logging.info(f"Recorded {len(selected_features)} consensus nested-CV features in {feat_path}")
                else:
                    selected_features = active_global_cols

                # Fit final deployment model on full cohort strictly for external-cohort serialization
                deploy_params = dict(base_model_params)
                if fold_records:
                    hp_keys = ('iterations', 'depth', 'learning_rate', 'l2_leaf_reg', 'rsm')
                    for k in hp_keys:
                        vals = [r['hyperparameters'][k] for r in fold_records if k in r['hyperparameters']]
                        if vals:
                            deploy_params[k] = int(round(float(np.median(vals)))) if k in ('iterations', 'depth') else float(np.median(vals))
                    bc_vals = [r['hyperparameters']['border_count'] for r in fold_records if 'border_count' in r['hyperparameters']]
                    if bc_vals:
                        deploy_params['border_count'] = int(max(set(bc_vals), key=bc_vals.count))
                deploy_params['scale_pos_weight'] = scale_weight
                deploy_params['random_seed'] = 42

                deploy_model = CatBoostClassifier(**deploy_params)
                deploy_model.fit(X[selected_features], y)
                deploy_model_path = os.path.join(args.output_dir, 'catboost_model.cbm')
                deploy_model.save_model(deploy_model_path)

                # HIGH-05: Serialize companion OOF Platt calibrator sidecar alongside catboost_model.cbm
                deploy_pg_active = [c for c in selected_features if c.startswith('pg_')]
                cal_payload = _fit_deploy_platt_calibrator(
                    oof_raw_margins, y, selected_features, scale_weight, deploy_pg_active
                )
                cal_sidecar_path = os.path.join(args.output_dir, 'catboost_model.calibration.json')
                if cal_payload is not None:
                    with open(cal_sidecar_path, 'w', encoding='utf-8') as cf:
                        json.dump(cal_payload, cf, indent=2)
                    calibrator_used_path = cal_sidecar_path
                    logging.info(f"Serialized companion Platt calibrator sidecar to {cal_sidecar_path}")

                hp_path = os.path.join(args.output_dir, 'best_hyperparameters.json')
                with open(hp_path, 'w') as f:
                    json.dump({
                        'evaluation_mode': evaluation_mode_key,
                        'platt_fold_calibration': True,
                        'platt_calibrator_sidecar': os.path.basename(cal_sidecar_path) if cal_payload is not None else None,
                        'chrom_encoded_excluded': True,
                        'pangenome_features_active': deploy_pg_active,
                        'pangenome_sample_coverage': pangenome_sample_coverage,
                        'mixed_aligner_quarantined': mixed_aligner_quarantined,
                        'metric': args.eval_metric,
                        'consensus_hyperparameters': deploy_params,
                        'consensus_features': selected_features,
                        'feature_fold_votes': feature_votes,
                        'per_fold_results': fold_records,
                    }, f, indent=2)
                logging.info(f"Recorded nested-CV hyperparameter & stability metadata in {hp_path}")

    merged['pred_prob'] = probs
    merged['pred_prob_calibrated'] = oof_probs_calibrated
    mb_rescue_enabled = bool(getattr(args, 'clinical_mb_rescue', False))
    mb_rescue_min_bp = int(getattr(args, 'clinical_mb_rescue_min_bp', 1000000))
    mb_rescue_min_callers = int(getattr(args, 'clinical_mb_rescue_min_callers', 2))
    if mb_rescue_enabled:
        k_col = next(
            (c for c in ('num_tools', 'concordance', 'caller_count', 'n_callers', 'caller_votes') if c in merged.columns),
            None,
        )
        k_vals = pd.to_numeric(merged[k_col], errors='coerce').fillna(0).astype(int) if k_col else pd.Series(0, index=merged.index)
        span_vals = (pd.to_numeric(merged['end'], errors='coerce').fillna(0) - pd.to_numeric(merged['start'], errors='coerce').fillna(0)).clip(lower=0)
        merged['mb_rescued'] = (
            (probs < args.threshold)
            & (span_vals >= mb_rescue_min_bp)
            & (k_vals >= mb_rescue_min_callers)
        ).astype(int)
        merged['pred_label'] = ((probs >= args.threshold) | (merged['mb_rescued'] == 1)).astype(int)
        logging.info(
            f"Hybrid Clinical Mb-Scale Rescue active (>= {mb_rescue_min_bp:,} bp & k >= {mb_rescue_min_callers}): "
            f"rescued {int(merged['mb_rescued'].sum()):,} candidate rows below P < {args.threshold}."
        )
    else:
        merged['mb_rescued'] = 0
        merged['pred_label'] = (probs >= args.threshold).astype(int)

    # -------------------------------------------------------------------------
    # STAGE 6: Out-of-Fold Diagnostic Discrimination Curves & SHAP Value Export
    # -------------------------------------------------------------------------
    # Computes strictly out-of-fold AU-ROC and step-function Precision-Recall AUC
    # (Average Precision, preferred under strong class imbalance because ROC-AUC
    # can appear inflated when true negatives vastly outnumber true positives).
    # Also exports variant-level TreeSHAP attributions computed strictly on held-out
    # validation folds so feature-importance plots reflect true generalisation.
    # -------------------------------------------------------------------------
    auroc = 0.0
    prauc = 0.0
    if n_pos > 0 and n_neg > 0:
        try:
            # AU-ROC Curve Calculation (Out-of-Fold)
            fpr, tpr, _ = roc_curve(y, probs)
            auroc = float(auc(fpr, tpr))
            roc_df = pd.DataFrame({'FPR': fpr, 'TPR': tpr})
            roc_df.to_csv(os.path.join(args.output_dir, 'catboost_roc_data.tsv'), sep='\t', index=False)

            # Exact Step-Function Precision-Recall AUC (Average Precision, Out-of-Fold)
            prec, rec, _ = precision_recall_curve(y, probs)
            prauc = float(average_precision_score(y, probs))
            pr_df = pd.DataFrame({'Recall': rec, 'Precision': prec})
            pr_df.to_csv(os.path.join(args.output_dir, 'catboost_pr_data.tsv'), sep='\t', index=False)
            logging.info(f"Out-of-Fold Analytical Model Performance - AU-ROC: {auroc:.4f} | PR-AUC (AP): {prauc:.4f}")
        except Exception as e:
            logging.warning(f"Failed to generate AU-ROC / PR-AUC curves: {e}")

        # Export out-of-fold / inference variant-level TreeSHAP attribution matrix
        if not has_pretrained:
            try:
                export_cols = selected_features if args.select_features else list(X.columns)
                export_indices = [col_to_idx[c] for c in export_cols]
                shap_df = pd.DataFrame(oof_shap_full[:, export_indices], columns=export_cols)
                shap_df.insert(0, 'sample_id', merged['sample_id'].values)
                shap_df.to_csv(os.path.join(args.output_dir, 'catboost_shap_values.tsv'), sep='\t', index=False)
                logging.info("Exported out-of-fold variant-level SHAP attributions to catboost_shap_values.tsv")
            except Exception as e:
                logging.warning(f"Could not export OOF SHAP attribution matrices: {e}")

    # -------------------------------------------------------------------------
    # STAGE 7: 1,000-Iteration Patient-Clustered Block Bootstrap (95% CI)
    # -------------------------------------------------------------------------
    # Why patient-clustered block bootstrap replaces row-level resampling:
    #   Calls from the same patient are statistically correlated (shared capture
    #   library, depth variance, and QC tier). Resampling individual variant rows
    #   treats correlated observations as independent and underestimates variance,
    #   yielding artificially narrow confidence intervals.
    #   Instead, we partition patients into positive-carrier patients and
    #   negative-only patients, resample WHOLE PATIENT BLOCKS with replacement
    #   within each stratum (1,000 iterations), and extract empirical 2.5th and
    #   97.5th percentiles comparing:
    #     Condition A: Baseline Workflow (Without CatBoost: all consensus calls accepted)
    #     Condition B: Pathway B (With CatBoost In Silico Validation: score >= threshold)
    # -------------------------------------------------------------------------
    def run_bootstrap_resampling(y_true, y_pred, groups=None, n_bootstraps=1000, seed=42):
        """Stratified patient-clustered block bootstrap preserving positive-patient count (AUD-113)."""
        rng = np.random.RandomState(seed)
        n = len(y_true)
        yt_arr = np.asarray(y_true, dtype=int)
        yp_arr = np.asarray(y_pred, dtype=int)
        sens_list, prec_list, spec_list, f2_list, mcc_list = [], [], [], [], []
        n_iters = n_bootstraps if (n >= 10 and n_pos > 0 and n_neg > 0) else 1

        # Partition patient blocks into positive-carrying vs negative-only strata so
        # every bootstrap replicate preserves the cohort's positive-patient count.
        use_strat_block = False
        use_block = False
        pos_group_indices, neg_group_indices, group_indices = [], [], []
        if groups is not None:
            g_arr = np.asarray(groups)
            uniq_g = np.unique(g_arr)
            if len(uniq_g) >= 2:
                use_block = True
                for g in uniq_g:
                    g_idx = np.flatnonzero(g_arr == g)
                    group_indices.append(g_idx)
                    if np.any(yt_arr[g_idx] == 1):
                        pos_group_indices.append(g_idx)
                    else:
                        neg_group_indices.append(g_idx)
                if len(pos_group_indices) >= 1 and len(neg_group_indices) >= 1:
                    use_strat_block = True

        pos_idx_flat = np.flatnonzero(yt_arr == 1)
        neg_idx_flat = np.flatnonzero(yt_arr == 0)

        for _ in range(n_iters):
            if n_iters == 1:
                idx = np.arange(n)
            elif use_strat_block:
                s_pos = rng.randint(0, len(pos_group_indices), len(pos_group_indices))
                s_neg = rng.randint(0, len(neg_group_indices), len(neg_group_indices))
                parts = [pos_group_indices[gi] for gi in s_pos] + [neg_group_indices[gi] for gi in s_neg]
                idx = np.concatenate(parts)
            elif use_block:
                sampled_g = rng.randint(0, len(group_indices), len(group_indices))
                idx = np.concatenate([group_indices[gi] for gi in sampled_g])
            else:
                # Stratified row-level bootstrap preserving positive/negative counts
                s_pos = pos_idx_flat[rng.randint(0, len(pos_idx_flat), len(pos_idx_flat))]
                s_neg = neg_idx_flat[rng.randint(0, len(neg_idx_flat), len(neg_idx_flat))]
                idx = np.concatenate([s_pos, s_neg])
            yt_b = yt_arr[idx]
            yp_b = yp_arr[idx]
            cm = confusion_matrix(yt_b, yp_b, labels=[0, 1])
            tn, fp, fn, tp = cm.ravel()

            # Compute per-replicate Sensitivity, Precision, Specificity, F2 (beta=2), and MCC.
            sens = tp / (tp + fn) if (tp + fn) > 0 else np.nan
            prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
            spec = tn / (tn + fp) if (tn + fp) > 0 else np.nan
            f2 = (5.0 * prec * sens) / (4.0 * prec + sens) if (not math.isnan(sens) and (4.0 * prec + sens) > 0) else 0.0
            mcc = matthews_corrcoef(yt_b, yp_b) if len(np.unique(yt_b)) > 1 and len(np.unique(yp_b)) > 1 else 0.0

            if not math.isnan(sens):
                sens_list.append(sens)
            prec_list.append(prec)
            if not math.isnan(spec):
                spec_list.append(spec)
            f2_list.append(f2)
            mcc_list.append(mcc)

        def _ci(vals):
            """Return (mean, 2.5th percentile, 97.5th percentile) across bootstrap replicates."""
            if not vals:
                return (0.0, 0.0, 0.0)
            return (float(np.mean(vals)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)))

        return {
            'Sensitivity': _ci(sens_list),
            'Precision': _ci(prec_list),
            'Specificity': _ci(spec_list),
            'F2_Score': _ci(f2_list),
            'MCC': _ci(mcc_list),
        }

    if has_truth and n_pos > 0 and n_neg > 0:
        try:
            baseline_boot = run_bootstrap_resampling(y, np.ones(len(y), dtype=int), groups=sample_ids.to_numpy())
            catboost_boot = run_bootstrap_resampling(y, merged['pred_label'].to_numpy(), groups=sample_ids.to_numpy())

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
    # Export complete candidate-level OOF scoring table for downstream dual-track benchmarking
    scored_base_cols = ['sample_id', 'chrom', 'start', 'end', 'cnv_type', 'cnv_type_norm', 'truth_label', 'pred_prob', 'pred_prob_calibrated', 'pred_label']
    if mb_rescue_enabled:
        scored_base_cols.append('mb_rescued')
    scored_cols = [c for c in scored_base_cols if c in merged.columns]
    merged[scored_cols].to_csv(os.path.join(args.output_dir, 'catboost_scored_candidates.tsv'), sep='\t', index=False)
    logging.info(f"Exported {len(merged):,} scored candidate predictions to catboost_scored_candidates.tsv")

    if args.train_only or not args.vcf_dir:
        vcf_files = []
        logging.info("Train-only mode active (or --vcf-dir omitted): skipping Stage 8 VCF annotation/filtering.")
    else:
        vcf_files = glob.glob(os.path.join(args.vcf_dir, '**/*.vcf*'), recursive=True)
        if not vcf_files:
            vcf_files = glob.glob(os.path.join(args.vcf_dir, '*.vcf*'))

        # Purge index files (.tbi / .csi), output directory files, legacy aliases, and already predicted VCFs
        out_dir_abs = os.path.abspath(args.output_dir)
        vcf_files = [
            f for f in vcf_files
            if not f.endswith('.tbi') and not f.endswith('.csi')
            and not f.endswith('_predicted.vcf.gz') and not f.endswith('_predicted.vcf')
            and 'legacy_aliases' not in os.path.abspath(f).split(os.sep)
            and os.path.abspath(f) != out_dir_abs
            and not os.path.abspath(f).startswith(out_dir_abs + os.sep)
        ]
        logging.info(f"Identified {len(vcf_files)} candidate VCF files to annotate and filter.")

    # Build SVTYPE-concordant lookup maps supporting raw/mapped IDs & Stage 7 ORIG_POS/ORIG_END (AUD-003).
    # Because breakpoint refinement can shift coordinates into flanking introns after feature extraction,
    # lookup_prob queries both refined (POS, END) and pre-refinement (ORIG_POS, ORIG_END) keys cleanly.
    active_id_map = id_map if ('id_map' in locals() and id_map) else {}
    def _norm_sample(sid):
        """Translate a sample identifier through active_id_map when a sample crosswalk is loaded."""
        s_clean = str(sid).strip()
        return active_id_map.get(s_clean, s_clean)

    pred_map = {}
    pred_by_sample_chrom_type = {}
    for _, row in merged.iterrows():
        s_id = _norm_sample(row['sample_id'])
        chrom = str(row['chrom']).strip().replace('chr', '').replace('CHR', '')
        start = int(row['start'])
        end = int(row['end'])
        svt = _normalise_cnv_type(row.get('cnv_type_norm', row.get('cnv_type', 'CNV')))
        prob = float(row['pred_prob'])
        pred_map[(s_id, chrom, svt, start, end)] = prob
        pred_by_sample_chrom_type.setdefault((s_id, chrom, svt), []).append((start, end, prob))

    def _record_svtype_cb(rec):
        """Extract canonical DEL, DUP, or CNV copy-state from a pysam VCF record."""
        try:
            svt = rec.info.get('SVTYPE') if 'SVTYPE' in rec.info else None
        except Exception:
            svt = None
        if svt is not None:
            if isinstance(svt, (tuple, list)):
                svt = svt[0] if svt else ''
            nt = _normalise_cnv_type(svt)
            if nt in ('DEL', 'DUP'):
                return nt
        if rec.alts:
            for alt in rec.alts:
                nt = _normalise_cnv_type(alt)
                if nt in ('DEL', 'DUP'):
                    return nt
        return 'CNV'

    def lookup_prob(s_id, chrom, svtype, pos, stop, orig_pos=None, orig_end=None):
        """
        Retrieves SVTYPE-concordant CatBoost OOF score for a VCF record, checking:
        1. Exact (sample, chrom, svtype, pos, stop) and (orig_pos, orig_end) (+/-1 bp),
        2. Best reciprocal overlap (>=0.50) or +/-50 bp match on current or ORIG coordinates (AUD-003).
        """
        s_norm = _norm_sample(s_id)
        coord_pairs = [(pos, stop)]
        if orig_pos is not None and orig_end is not None and (orig_pos != pos or orig_end != stop):
            coord_pairs.append((orig_pos, orig_end))
        type_candidates = [svtype] if svtype != 'CNV' else ['CNV', 'DEL', 'DUP']
        if svtype != 'CNV':
            type_candidates.append('CNV')

        for cand_s in dict.fromkeys((s_norm, str(s_id).strip())):
            for cand_t in type_candidates:
                for cp_s, cp_e in coord_pairs:
                    for shift in (0, -1, 1):
                        hit = pred_map.get((cand_s, chrom, cand_t, cp_s + shift, cp_e))
                        if hit is not None:
                            return hit
                candidates = pred_by_sample_chrom_type.get((cand_s, chrom, cand_t), [])
                if not candidates:
                    continue
                best_prob = None
                best_rank = (-1.0, -10**12)
                for m_start, m_end, prob in candidates:
                    m_s0, m_e0 = max(0, m_start - 1), max(m_start, m_end)
                    for cp_s, cp_e in coord_pairs:
                        q_s0, q_e0 = max(0, cp_s - 1), max(cp_s, cp_e)
                        ro = _reciprocal_overlap(q_s0, q_e0, m_s0, m_e0)
                        near = (abs(m_start - cp_s) <= 50 or abs(m_start - (cp_s - 1)) <= 50) and abs(m_end - cp_e) <= 50
                        if ro >= 0.50 or near:
                            dist = abs(m_start - cp_s) + abs(m_end - cp_e)
                            rank = (ro, -dist)
                            if rank > best_rank:
                                best_rank = rank
                                best_prob = prob
                if best_prob is not None:
                    return best_prob
        return 0.0

    for vcf_path in sorted(vcf_files):
        filename = os.path.basename(vcf_path)
        sample_id = filename.split('_')[0].split('.')[0]

        is_gz_input = filename.endswith('.vcf.gz')
        if "catboost-validated." in filename:
            output_vcf_name = filename
        elif "cohort.inter-sample-merged." in filename:
            output_vcf_name = filename.replace("cohort.inter-sample-merged.", "cohort.catboost-validated.inter-sample-merged.")
        elif filename.startswith("cohort."):
            output_vcf_name = filename.replace("cohort.", "cohort.catboost-validated.", 1)
        elif is_gz_input:
            output_vcf_name = filename.replace('.vcf.gz', '_predicted.vcf.gz')
        elif filename.endswith('.vcf'):
            output_vcf_name = filename.replace('.vcf', '_predicted.vcf')
        else:
            output_vcf_name = filename + '_predicted.vcf.gz'

        write_gz = output_vcf_name.endswith('.vcf.gz')
        output_vcf_path = os.path.join(args.output_dir, output_vcf_name)
        logging.info(f"Annotating and filtering VCF: {filename} -> {output_vcf_name}")

        try:
            vcf_in = pysam.VariantFile(vcf_path)
            vcf_samples = list(vcf_in.header.samples)
            if len(vcf_samples) == 1:
                sample_id = vcf_samples[0]

            header_out = vcf_in.header
            if "CATBOOST_SCORE" not in header_out.info:
                header_out.info.add("CATBOOST_SCORE", "1", "Float",
                                    "CatBoost out-of-fold calibrated balanced analytical validity decision score")
            if "IN_SILICO_VALIDATED" not in header_out.info:
                header_out.info.add("IN_SILICO_VALIDATED", "1", "String",
                                    "Analytical in silico validation status: PASS (score >= threshold), PASS_MB_RESCUE (hybrid >=1Mb multi-caller rescue), or FAIL")

            vcf_out = pysam.VariantFile(output_vcf_path, 'wz' if write_gz else 'w', header=header_out)

            written_count = 0
            mb_rescued_vcf_count = 0
            total_count = 0
            for record in vcf_in:
                total_count += 1
                r_chrom = str(record.chrom).strip().replace('chr', '').replace('CHR', '')
                r_start = record.pos
                r_end = record.stop
                r_svtype = _record_svtype_cb(record)
                if 'END' in record.info:
                    try:
                        r_end = int(record.info['END'])
                    except Exception as _exc:
                        _cnv_log_suppressed("train_predict_catboost.py:1043", _exc)
                if r_end <= r_start and 'SVLEN' in record.info:
                    try:
                        svlen_val = record.info['SVLEN']
                        if isinstance(svlen_val, (list, tuple)):
                            svlen_val = svlen_val[0]
                        r_end = r_start + abs(int(svlen_val))
                    except Exception as _exc:
                        _cnv_log_suppressed("train_predict_catboost.py:1051", _exc)
                r_end = max(r_start + 1, r_end)

                # Extract pre-refinement Stage 7 ORIG_POS / ORIG_END when present (AUD-003)
                orig_pos, orig_end = None, None
                try:
                    if 'ORIG_POS' in record.info and record.info['ORIG_POS'] is not None:
                        orig_pos = int(record.info['ORIG_POS'])
                    if 'ORIG_END' in record.info and record.info['ORIG_END'] is not None:
                        orig_end = int(record.info['ORIG_END'])
                except (ValueError, TypeError):
                    orig_pos, orig_end = None, None

                # -------------------------------------------------------------
                # STRICT CARRIER-ONLY SCORE EVALUATION (AUD-003 / D3-08)
                # -------------------------------------------------------------
                # On multi-sample cohort VCFs, evaluating scores across non-carrier
                # (0/0 or ./.) samples would return 0.0 or pull unrelated intervals.
                # We isolate strictly the samples carrying an alternate allele on
                # this record — supporting BOTH standard diploid/haploid GT calls
                # AND legacy SURVIVOR VCFs whose GT is './.' while carrier polarity
                # is stored in FORMAT/TY — and score the site by max carrier score.
                # -------------------------------------------------------------
                if len(vcf_samples) > 1:
                    carrier_samples = []
                    has_any_called_gt = False
                    has_any_ty_carrier = False
                    for s in vcf_samples:
                        call = record.samples[s]
                        gt = call.get('GT', None)
                        gt_has_called_allele = (gt is not None) and any(a is not None for a in gt)
                        if gt_has_called_allele:
                            has_any_called_gt = True
                            if any(a not in (0, None) for a in gt):
                                carrier_samples.append(s)
                        else:
                            ty_raw = call.get('TY', None)
                            ty_str = str(ty_raw).strip().upper() if ty_raw is not None else ''
                            if ty_str in ('DEL', 'DUP', 'LOSS', 'GAIN', 'CNV'):
                                has_any_ty_carrier = True
                                carrier_samples.append(s)
                    # Only fall back to all VCF samples if the site lacks any GT or TY carrier tags.
                    eval_samples = carrier_samples if (has_any_called_gt or has_any_ty_carrier) else vcf_samples
                    max_prob = max(
                        (lookup_prob(s, r_chrom, r_svtype, r_start, r_end, orig_pos, orig_end) for s in eval_samples),
                        default=0.0,
                    )
                    keep = max_prob >= args.threshold
                    prob = max_prob
                    rescue_eval_samples = eval_samples
                elif len(vcf_samples) == 1:
                    # Single-sample VCF fast path: direct score lookup for the sole patient.
                    prob = lookup_prob(sample_id, r_chrom, r_svtype, r_start, r_end, orig_pos, orig_end)
                    keep = prob >= args.threshold
                    rescue_eval_samples = [vcf_samples[0]]
                else:
                    # Sites-only VCF fallback (0 sample columns): match by SVTYPE + >=50% RO or +/-50 bp.
                    site_candidates = []
                    for (s, c, t), cand in pred_by_sample_chrom_type.items():
                        if c != r_chrom or (r_svtype != 'CNV' and t != 'CNV' and t != r_svtype):
                            continue
                        for m_start, m_end, p in cand:
                            if _reciprocal_overlap(max(0, r_start - 1), r_end, max(0, m_start - 1), m_end) >= 0.50 or (
                                (abs(m_start - r_start) <= 50 or abs(m_start - (r_start - 1)) <= 50) and abs(m_end - r_end) <= 50
                            ):
                                site_candidates.append(p)
                    prob = max(site_candidates, default=0.0)
                    keep = prob >= args.threshold
                    rescue_eval_samples = None

                # -------------------------------------------------------------
                # PER-CARRIER HYBRID CLINICAL MEGABASE RESCUE (PASS_MB_RESCUE)
                # -------------------------------------------------------------
                # When a site scores below the CatBoost threshold (keep == False)
                # yet --clinical-mb-rescue is active:
                #   1. First test whether ANY carrier on the VCF record satisfies
                #      span >= 1.0 Mb AND k >= 2 supporting callers.
                #   2. On multi-sample cohort VCFs, strictly re-verify EVERY
                #      individual carrier with info_k=0 (ignoring site-wide max k):
                #        * Qualifying carriers (carrier_span >= 1.0 Mb AND
                #          carrier_k >= 2) remain genotyped on the rescued record.
                #        * Non-qualifying k = 1 single-caller bystanders (e.g.
                #          chromosome-arm coverage drift in a noisy library) have
                #          their genotype masked to (None, None) ('./.') so
                #          singleton artefact noise can NEVER leak into a
                #          PASS_MB_RESCUE site via another patient's rescue!
                #   3. Only emit the record (tagged IN_SILICO_VALIDATED=PASS_MB_RESCUE)
                #      if at least one qualifying carrier survives per-carrier gating.
                # -------------------------------------------------------------
                rescued_here = False
                if not keep and mb_rescue_enabled:
                    rec_span, rec_k = _extract_record_caller_count_and_span(
                        record,
                        eval_samples=rescue_eval_samples,
                        default_span=max(0, r_end - r_start),
                    )
                    if should_rescue_large_clinical_cnv(
                        rec_span, rec_k, enabled=True, min_bp=mb_rescue_min_bp, min_callers=mb_rescue_min_callers
                    ):
                        # In multi-sample cohort VCFs, enforce strict per-carrier k >= min_callers & span >= min_bp
                        # so k=1 single-caller arm-drift bystanders cannot piggyback on another carrier's k>=2 rescue.
                        if len(vcf_samples) > 1 and rescue_eval_samples:
                            qualifying_carriers = 0
                            for s in rescue_eval_samples:
                                s_span, sk = _carrier_rescue_span_and_k(
                                    record, s, default_span=max(0, r_end - r_start), info_k=0
                                )
                                if should_rescue_large_clinical_cnv(
                                    s_span, sk, enabled=True, min_bp=mb_rescue_min_bp, min_callers=mb_rescue_min_callers
                                ):
                                    qualifying_carriers += 1
                                else:
                                    # Mask non-qualifying k=1 bystander genotype to missing './.' so singleton
                                    # noise cannot propagate downstream into IAF filtering or clinical sign-out.
                                    try:
                                        record.samples[s]['GT'] = (None, None)
                                    except Exception:
                                        pass
                            if qualifying_carriers > 0:
                                keep = True
                                rescued_here = True
                                mb_rescued_vcf_count += 1
                        else:
                            keep = True
                            rescued_here = True
                            mb_rescued_vcf_count += 1

                if keep:
                    try:
                        record.info["CATBOOST_SCORE"] = round(prob, 4)
                        record.info["IN_SILICO_VALIDATED"] = "PASS_MB_RESCUE" if rescued_here else "PASS"
                    except Exception as _exc:
                        _cnv_log_suppressed("train_predict_catboost.py:1078", _exc)
                    vcf_out.write(record)
                    written_count += 1

            vcf_in.close()
            vcf_out.close()

            if write_gz:
                pysam.tabix_index(output_vcf_path, force=True, preset='vcf')
            logging.info(
                f"Sample {sample_id}: Validated {written_count} / {total_count} candidate calls "
                f"({written_count/max(1,total_count)*100:.1f}%; mb_rescued={mb_rescued_vcf_count})."
            )
        except Exception as e:
            logging.error(f"Error filtering VCF {vcf_path}: {e}")
            raise

    # -------------------------------------------------------------------------
    # STAGE 9: Analytical Validation Summary Report & Implied Bayes Posterior
    # -------------------------------------------------------------------------
    # Note on evaluation granularity: Stage 9 reports CANDIDATE-LEVEL out-of-fold
    # confusion counts (distinct from Stage 10 probe-level benchmarking) both
    # overall and stratified across Small (<10 kb), Mid-size (10-100 kb), and
    # Large (>=100 kb) CNV regimes.
    # Below, implied_post translates the class-weighted decision threshold t
    # back onto the true prevalence scale via Bayes' rule under weight w = N_neg / N_pos:
    #     p_posterior = t / (t + w * (1 - t))
    # making the exact class-imbalance operating point transparent in the report.
    # -------------------------------------------------------------------------
    if has_truth:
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
                pf.write("# Evaluation Unit: Candidate-Level Out-of-Fold Calls (NOT probe-level)\n")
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

    implied_post = args.threshold / (args.threshold + scale_weight * (1.0 - args.threshold)) if scale_weight > 0 else args.threshold
    report_path = os.path.join(args.output_dir, 'catboost_prediction_summary.txt')
    with open(report_path, 'w') as f:
        f.write("========================================================================\n")
        if has_pretrained:
            f.write(" CATBOOST IN SILICO ANALYTICAL VALIDATION REPORT (PRETRAINED INFERENCE)\n")
        else:
            f.write(" CATBOOST IN SILICO ANALYTICAL VALIDATION REPORT (PATHWAY B - OOF CV)\n")
        f.write("========================================================================\n")
        if has_pretrained:
            f.write(f"Evaluation Protocol: Frozen Pretrained Model Inference ({os.path.basename(args.pretrained_model)})\n")
        else:
            f.write(f"Evaluation Protocol: {evaluation_protocol_label}\n")
        f.write("Leakage Safeguards: chrom_encoded excluded; patient-clustered bootstrap\n")
        f.write(f"Total Call Candidates Assessed: {len(merged)}\n")
        f.write(f"Analytically Validated (Score >= {args.threshold}): {merged['pred_label'].sum()}\n")
        if mb_rescue_enabled:
            f.write(f"Hybrid Clinical Mb-Scale Rescue (>= {mb_rescue_min_bp:,} bp & k >= {mb_rescue_min_callers}): {int(merged['mb_rescued'].sum())} rescued\n")
        f.write(f"Analytically Rejected (Score < {args.threshold}): {(merged['pred_label'] == 0).sum()}\n")
        f.write(f"Class-Weighted Decision Threshold: {args.threshold} (scale_pos_weight={scale_weight:.2f}; implied Bayes posterior={implied_post:.6f})\n")
        f.write(f"Platt Calibrator Sidecar: {os.path.basename(calibrator_used_path) if calibrator_used_path else 'NONE (pred_prob_calibrated left NaN for uncalibrated pretrained inference)'}\n")
        f.write(f"Active Pangenome Features ({len([c for c in selected_features if c.startswith('pg_')])}): {[c for c in selected_features if c.startswith('pg_')]}\n")
        if has_truth:
            f.write(f"Out-of-Fold AU-ROC: {auroc:.4f}\n")
            f.write(f"Out-of-Fold PR-AUC (Average Precision): {prauc:.4f}\n")
        else:
            f.write("Out-of-Fold AU-ROC: N/A (unlabelled clinical inference cohort)\n")
            f.write("Out-of-Fold PR-AUC (Average Precision): N/A (unlabelled clinical inference cohort)\n")
        f.write("========================================================================\n")

    logging.info(f"Analytical validation sequence completed successfully. Summary exported to {report_path}")


if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "train_predict_catboost.py"))