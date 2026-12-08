#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: normalise_cnv_caller_quality_scores.py
# Purpose: Standardizes CNV quality scores across 6 different callers
#   (CANOES, CLAMMS, XHMM, GATK, DRAGEN, CNVKIT) onto a common
#   scale to support downstream multi-caller merging (e.g., Truvari/SURVIVOR).
# Inputs:
#   - --input_vcf: Path to the input VCF file (plain or bgzipped).
#   - --output_vcf: Path to write the standardized output VCF file.
#   - --caller: Name of the CNV caller that produced the input VCF.
# Outputs:
#   - A VCF file with standardized quality scores in the QUAL column,
#     original quality scores saved in the FORMAT OQ tag, and original
#     algorithm metric identifier stored in the FORMAT OAS tag.
# Operational notes:
#   - Replaces colons in record IDs with underscores to prevent parsing
#     errors during SURVIVOR merge step.
#   - Employs caller-specific heuristic formulas to normalize metrics (Q_SOME,
#     Q_EXACT, SQ, QS, CNQ, GQ, etc.) to a universal baseline (default 100.0).
# =============================================================================

import os
import sys
import argparse
import math
import pysam


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        return fn() or 0
# ---------------------------------------------------------------------------

def _finite_float(val):
    """Convert val to a finite Python float, returning None on missing or NaN/Inf."""
    if val is None:
        return None
    try:
        fv = float(val)
    except (ValueError, TypeError, OverflowError):
        return None
    return fv if math.isfinite(fv) else None


def compute_gatk_divisor(
    n_probes,
    cn=None,
    is_explicit_del=False,
    is_explicit_dup=False,
    is_sex_chrom=False,
    sample_sex=None,
    chrom=None,
):
    """
    Compute the unified, copy-state-invariant GATK-gCNV quality divisor T_GATK(NP).

    Historical versions divided homozygous deletions (CN=0) by T=400 vs T=100 for
    CN=1 deletions and T=50 for duplications, imposing an 8-fold penalty against
    clear homozygous deletions relative to identical-QS duplications. Because
    GATK-gCNV's QS is already a calibrated Phred-scaled posterior log-odds score
    across copy-number states (Babadi et al., 2023), a unified divisor anchored
    at the balanced filter entry threshold (T_min = 50.0, scaling gently as
    4.0 * NP up to 400.0) eliminates copy-state inversion so that CN=0 calls are
    never penalised below CN=1 or DUP calls of identical raw QS and NP.

    Sex-aware reference-segment exclusion is preserved: diploid female chrX
    (CN=2), normal female chrY (CN=0), and hemizygous male chrX/chrY (CN=1)
    segments lacking explicit <DEL>/<DUP> tags return None rather than being
    misclassified as copy-number variants.
    """
    n_int = max(1.0, float(n_probes))
    unified_divisor = min(400.0, max(50.0, 4.0 * n_int))

    chrom_clean = (
        str(chrom).replace('chr', '').replace('CHR', '').strip().upper()
        if chrom is not None
        else ""
    )

    # Normal biological reference state for 46,XX females on chrY is CN=0 — must guard BEFORE
    # explicit <DEL> short-circuit so female chrY CN=0 deletions are never scored as true CNVs (D2-15).
    if sample_sex == "F" and chrom_clean == "Y" and cn is not None and int(cn) == 0:
        return None

    if is_explicit_dup or is_explicit_del:
        return unified_divisor

    if cn is None:
        return None

    cn_int = int(cn)
    if cn_int == 0:
        return unified_divisor
    if is_sex_chrom and sample_sex == "M":
        return unified_divisor if cn_int >= 2 else None
    if is_sex_chrom and sample_sex == "F":
        return unified_divisor if (cn_int == 1 or cn_int >= 3) else None
    if cn_int == 1 and not is_sex_chrom:
        return unified_divisor
    if cn_int > 2:
        return unified_divisor
    return None


def compute_probe_length_phi_raw(
    n_probes,
    record_length,
    ref_exon_length=300.0,
    min_lw_factor=0.50,
    max_lw_factor=2.00,
):
    """
    Compute non-saturating, strictly monotonic probe-multiplicity factor Phi_raw in [0.50, 2.00].

    Historical versions multiplied min(sqrt(N_probes), 5.0) by a span-per-probe ratio
    up to 2.0 (Phi_raw <= 10.0), which saturated almost all passing multi-exon CNVs
    (QUAL_base >= 100) into the 1,000.0 ceiling because intronic spans push L_span/N_probes
    above 1,200 bp. Decoupling single-exon length scaling from multi-probe logarithmic
    multiplicity keeps Phi_raw strictly bounded in [0.50, 2.00] and guarantees strict
    monotonicity across N_probes = 1 -> 2 for all record lengths (single_cap <= 1.00):
      - N_probes == 1: clip(sqrt(L_span / L_ref), min_lw_factor, min(1.00, max_lw_factor))
      - N_probes >= 2: min(max_lw_factor, 1.00 + 0.20 * log2(N_probes))
    This preserves dynamic range across [100, 1000], eliminates intronic inflation,
    and retains strict C^1 continuity at QUAL_base = 100.0 via apply_probe_length_harmonisation.
    """
    n_p = max(1.0, float(n_probes))
    rec_len = max(1.0, float(record_length))
    if n_p < 2.0:
        single_cap = min(1.00, float(max_lw_factor))
        return min(
            single_cap,
            max(float(min_lw_factor), math.sqrt(rec_len / max(1e-6, float(ref_exon_length)))),
        )
    return min(float(max_lw_factor), 1.0 + 0.20 * math.log2(n_p))


def apply_probe_length_harmonisation(
    qual_base,
    n_probes,
    record_length,
    ref_exon_length=300.0,
    min_lw_factor=0.50,
    max_lw_factor=2.00,
    universal_baseline=100.0,
):
    """
    Apply C^1-smooth, strictly monotonic target-aware probe-length harmonisation.

    Replaces the legacy discontinuous PASS-preservation step at QUAL_base = 100
    (which caused a 2x cliff from 49.995 to 100.0 when Phi_raw = 0.50) with a
    continuous quadratic blending curve:
      - If Phi_raw >= 1.0: Phi_eff = Phi_raw
      - If Phi_raw <  1.0: Phi_eff(q) = 1 - (1 - Phi_raw) * (1 - min(1, q / U))^2
      - QUAL_norm = min(1000.0, q * Phi_eff(q))

    Guarantees C^1 continuity at q = U = 100.0 (left/right value = 100.0,
    left/right derivative = 1.0), strict monotonicity everywhere on [0, 1000],
    non-decreasing monotonicity in Phi_raw, and zero sub-baseline degradation
    for threshold-passing focal calls (q >= 100.0 => QUAL_norm >= 100.0).
    """
    q = max(0.0, float(qual_base))
    phi_raw = compute_probe_length_phi_raw(
        n_probes=n_probes,
        record_length=record_length,
        ref_exon_length=ref_exon_length,
        min_lw_factor=min_lw_factor,
        max_lw_factor=max_lw_factor,
    )
    if phi_raw < 1.0:
        u = min(1.0, q / max(1e-6, float(universal_baseline)))
        phi_eff = 1.0 - (1.0 - phi_raw) * ((1.0 - u) ** 2)
    else:
        phi_eff = phi_raw
    qual_norm = min(1000.0, q * phi_eff)
    return qual_norm, phi_eff, phi_raw


def standardize_cnv_qual(
    input_vcf,
    output_vcf,
    caller,
    canoes_baseline=65.0,
    clamms_baseline=50.0,
    xhmm_baseline=50.0,
    cnvkit_baseline_cnq=15.0,
    cnvkit_baseline_log2=0.5,
    dragen_baseline=30.0,
    exomedepth_baseline=10.0,
    enable_probe_length_harmonisation=False,
    ref_exon_length=300.0,
    min_lw_factor=0.50,
    max_lw_factor=2.00,
    sample_qc_penalties=None,
    sexinfo=None,
    clamms_q_exact_del_min=-1.0,
    clamms_q_exact_dup_min=-1.0,
):
    """
    Standardizes CNV quality scores across 7 different callers to a unified scale.
    
    Different CNV calling algorithms output quality metrics using entirely different
    definitions, ranges, and scales. To facilitate down-stream merging and comparison
    (e.g., using Truvari or SURVIVOR), this function normalizes all quality scores
    to a common scale where a 'PASS'-level quality event generally maps to a score 
    of 100.0, with a hard cap at 1000.0.
    
    The function also saves the original quality value in a new sample FORMAT tag 'OQ'
    and records the name of the original quality metric used in sample FORMAT tag 'OAS'.

    ====================================================================================
    MATHEMATICAL FORMULATIONS AND CALIBRATED BASELINES BY CALLER
    ====================================================================================

    1. CANOES
       - Source metric: 'Q_SOME' (Phred-scaled likelihood of a CNV event).
       - Baseline threshold: 65.0 (default `canoes_baseline`).
       - Formula: QUAL_norm = min(1000.0, 100.0 * (max(0, Q_SOME) / 65.0))

    2. CLAMMS
       - Source metrics: 'Q_SOME' and 'Q_EXACT' (boundary quality).
       - Baseline threshold: 50.0 (default `clamms_baseline`).
       - Prerequisite: Q_EXACT >= 0.0 (DEL) or >= -0.5 (DUP).
       - Formula: QUAL_norm = min(1000.0, 100.0 * (max(0, Q_SOME) / 50.0))

    3. XHMM
       - Source metric: 'SQ' (Phred-scaled genotype quality score from Viterbi HMM).
       - Baseline threshold: 50.0 (default `xhmm_baseline`).
       - Piecewise scaling: [0, 50] -> [0, 100]; (50, 99] -> (100, 1000].

    4. GATK-gCNV
       - Source metrics: 'QS' (Quality Score from hybrid Variational Inference), 'CN', 'NP'.
       - Unified, copy-state-invariant divisor with sex-aware reference exclusion:
           * Any valid <DEL> (CN=0 or CN>=1) or <DUP>: T_GATK = min(400.0, max(50.0, 4.0 * NP))
       - Eliminates the historical 8-fold penalty against homozygous deletions (CN=0).
       - Formula: QUAL_base = min(1000.0, 100.0 * (max(0, QS) / T_GATK))

    5. CNVKIT
       - Source metrics: 'CNQ' (or 'GQ'), fallback '|log2|'.
       - Baseline thresholds: 15.0 for CNQ/GQ, 0.5 for |log2|.

    6. DRAGEN
       - Source metric: VCF QUAL column (PASS or unfiltered).
       - Baseline threshold: 30.0 (default `dragen_baseline`); piecewise [0, 30] -> [0, 100], (30, 300] -> (100, 1000].

    7. EXOMEDEPTH
       - Source metric: 'BF' (log10 Bayes Factor).
       - Baseline threshold: 10.0 (default `exomedepth_baseline`, aligned with balanced filter BF >= 10).
       - Formula: QUAL_base = min(1000.0, 100.0 * (max(0, BF) / 10.0))
    """
    # Map caller names to standard uppercase keys to support aliases and case-insensitivity
    caller = caller.upper()
    if caller in ['GATK-GCNV', 'GCNV']:
        caller = 'GATK'
    elif caller in ['CNV-KIT']:
        caller = 'CNVKIT'
    elif caller in ['DRAGEN_GERMLINE', 'DRAGEN-GERMLINE']:
        caller = 'DRAGEN'
    elif caller in ['EXOMEDEPTH', 'EXOME_DEPTH', 'EXOME-DEPTH']:
        caller = 'EXOMEDEPTH'

    # Open the input VCF using PySam VariantFile
    vcf = pysam.VariantFile(input_vcf, "r")

    # Load optional sample sex mapping (dict or SAMPLE\tM|F file) for allosomal CN disambiguation
    sex_map = {}
    if isinstance(sexinfo, dict):
        for k, v in sexinfo.items():
            sex_code = str(v).strip().upper()
            if sex_code in ('M', 'MALE', '1', 'XY'):
                sex_map[str(k).strip()] = 'M'
            elif sex_code in ('F', 'FEMALE', '2', 'XX'):
                sex_map[str(k).strip()] = 'F'
    elif sexinfo and os.path.exists(sexinfo):
        try:
            with open(sexinfo, 'r', encoding='utf-8') as sf:
                for line in sf:
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        sex_code = parts[1].strip().upper()
                        if sex_code in ('M', 'MALE', '1', 'XY'):
                            sex_map[parts[0].strip()] = 'M'
                        elif sex_code in ('F', 'FEMALE', '2', 'XX'):
                            sex_map[parts[0].strip()] = 'F'
        except Exception as e:
            print(f"Warning: could not parse sexinfo file {sexinfo}: {e}")

    # Load sample QC penalties mapping if supplied
    penalties = {}
    if sample_qc_penalties and os.path.exists(sample_qc_penalties):
        try:
            with open(sample_qc_penalties, 'r', encoding='utf-8') as pf:
                header = pf.readline().strip().split('\t')
                col_idx = {h.lower(): i for i, h in enumerate(header)}
                s_i = col_idx.get('sampleid', 0)
                o_i = col_idx.get('omega', 1)
                t_i = col_idx.get('qualitytier', 2)
                d_i = col_idx.get('meandepth', -1)
                u_i = col_idx.get('duplicationrate', -1)
                c_i = col_idx.get('meancorrelation', -1)
                b_i = col_idx.get('targetbreadth10x', col_idx.get('breadth', -1))
                m_i = col_idx.get('mappingrate', col_idx.get('mapping', -1))
                for line in pf:
                    parts = line.rstrip('\r\n').split('\t')
                    if len(parts) > max(s_i, o_i, t_i):
                        sid = parts[s_i].strip()
                        if not sid:
                            continue
                        omega_v = _finite_float(parts[o_i])
                        tier_f = _finite_float(parts[t_i])
                        if omega_v is None or tier_f is None:
                            omega_v, tier_i = 0.10, 3
                        else:
                            omega_v = max(0.10, min(1.00, omega_v))
                            tier_i = int(tier_f)
                        raw_dup = _finite_float(parts[u_i]) if u_i >= 0 and len(parts) > u_i else 0.10
                        raw_breadth = _finite_float(parts[b_i]) if b_i >= 0 and len(parts) > b_i else 0.85
                        raw_map = _finite_float(parts[m_i]) if m_i >= 0 and len(parts) > m_i else 0.98
                        raw_depth = _finite_float(parts[d_i]) if d_i >= 0 and len(parts) > d_i else 35.0
                        raw_corr = _finite_float(parts[c_i]) if c_i >= 0 and len(parts) > c_i else 0.90
                        if raw_dup is None:
                            raw_dup = 1.0
                        if raw_breadth is None:
                            raw_breadth = 0.0
                        if raw_map is None:
                            raw_map = 0.0
                        if raw_depth is None:
                            raw_depth = 0.0
                        if raw_corr is None:
                            raw_corr = 0.0
                        penalties[sid] = {
                            'omega': omega_v,
                            'tier': tier_i,
                            'depth': raw_depth,
                            'dup': raw_dup / 100.0 if raw_dup > 1.0 else raw_dup,
                            'corr': raw_corr,
                            'breadth': raw_breadth / 100.0 if raw_breadth > 1.0 else raw_breadth,
                            'map_rate': raw_map / 100.0 if raw_map > 1.0 else raw_map,
                        }
        except Exception as e:
            print(f"[normalise_cnv_caller_quality_scores WARNING] Could not parse penalties TSV: {e}")

    # Add INFO/TOOL provenance header and FORMAT headers (guard against duplicate definitions)
    canonical_tool = "GATK_GCNV" if caller == "GATK" else caller
    if "TOOL" not in vcf.header.info:
        vcf.header.info.add("TOOL", 1, "String", "CNV calling algorithm provenance")
    if "OQ" not in vcf.header.formats:
        vcf.header.formats.add("OQ", "1", "Float", "Original Quality Score")
    if "OAS" not in vcf.header.formats:
        vcf.header.formats.add("OAS", "1", "String", "Original Algorithm Score Metric Used")
    if "OMEGA" not in vcf.header.formats:
        vcf.header.formats.add("OMEGA", "1", "Float", "Sample Library Integrity Attenuation Factor")
    if "QC_TIER" not in vcf.header.formats:
        vcf.header.formats.add("QC_TIER", "1", "Integer", "Sample Library Diagnostic Quality Tier")
    for f_id, f_desc in [
        ("QC_CORRELATION_WARN", "Call identified in library with low autosomal depth correlation (r < 0.85)"),
        ("QC_HIGH_DUPLICATION", "Call identified in library with elevated PCR duplication rate (>20%)"),
        ("QC_LOW_DEPTH", "Call identified in library with suboptimal mean on-target read depth (<30x)"),
        ("QC_LOW_BREADTH", "Call identified in library with low target breadth of coverage at >=10x (<75%)"),
        ("QC_LOW_MAPPING", "Call identified in library with low high-quality read mapping rate (<95%)")
    ]:
        if f_id not in vcf.header.filters:
            vcf.header.filters.add(f_id, None, None, f_desc)
    if enable_probe_length_harmonisation:
        if "LWF" not in vcf.header.formats:
            vcf.header.formats.add("LWF", "1", "Float", "Target-Aware Lander-Waterman Probe-Length Harmonisation Factor")
        if "NPEFF" not in vcf.header.formats:
            vcf.header.formats.add("NPEFF", "1", "Float", "Effective Probe Density Used for Harmonisation")

    # Open the output VCF for writing
    out = pysam.VariantFile(output_vcf, "w", header=vcf.header)
    universal_baseline = 100.0

    for record in vcf:
        # Clean up record ID if it contains colons to prevent SURVIVOR merge format field parse error
        if record.id and ":" in record.id:
            record.id = record.id.replace(":", "_")

        # Get the first sample's FORMAT fields (single-sample pipeline assumption)
        sample = next(iter(record.samples.values()), None)

        # Preserve existing QUAL for fallback only; prefer uncapped raw_metric in FORMAT/OQ below
        orig_qual = record.qual
        record.qual = None  # Clear QUAL field to prepare for normalized score

        qual_norm = None
        metric_used = "UNKNOWN"
        raw_metric = None

        try:
            # -------------------------------------------------------------------------
            # 1. CANOES Normalization:
            # - Metric: Q_SOME (Phred likelihood capped at 99 by CANOES.R:376).
            # - Baseline: 65.0 (clinically validated high-confidence threshold).
            # - Piecewise scaling matching XHMM: [0, baseline] -> [0, 100];
            #   (baseline, 99] -> (100, 1000] so max-confidence CANOES reaches 1000.0.
            # -------------------------------------------------------------------------
            if caller == "CANOES":
                if sample is not None and "Q_SOME" in sample and sample["Q_SOME"] is not None:
                    q_some = _finite_float(sample["Q_SOME"])
                    if q_some is not None:
                        raw_metric = q_some
                        q_pos = max(0.0, q_some)
                        if q_pos <= canoes_baseline:
                            qual_norm = universal_baseline * (q_pos / max(1e-6, canoes_baseline))
                        else:
                            denom = max(1.0, 99.0 - canoes_baseline)
                            qual_norm = universal_baseline + (q_pos - canoes_baseline) * (900.0 / denom)
                        qual_norm = min(1000.0, max(0.0, qual_norm))
                        metric_used = "Q_SOME"

            # -------------------------------------------------------------------------
            # 2. CLAMMS Normalization:
            # - Metric: Q_SOME (overall event confidence) gated by Q_EXACT (boundary fit).
            # - Baseline: 50.0 for Q_SOME.
            # - Multi-allelic safe: only inspect "<DUP>" in alts when len(alts) == 1;
            #   resolve multi-allelic <DEL>,<DUP> strictly from GT or INFO/SVTYPE.
            # -------------------------------------------------------------------------
            elif caller == "CLAMMS":
                if sample is not None and "Q_SOME" in sample and "Q_EXACT" in sample:
                    q_exact = _finite_float(sample["Q_EXACT"])
                    q_some = _finite_float(sample["Q_SOME"])
                    if q_exact is not None and q_some is not None:
                        raw_metric = q_some
                        alts = record.alts or ()
                        gt = sample.get("GT", (None,))
                        svtype_info = str(record.info["SVTYPE"]).upper() if "SVTYPE" in record.info and record.info["SVTYPE"] is not None else ""
                        if len(alts) == 1:
                            is_dup = "DUP" in alts[0].upper()
                        elif len(alts) > 1:
                            called_idx = next((g for g in (gt or ()) if g is not None and g > 0), None)
                            if called_idx is not None and 1 <= called_idx <= len(alts):
                                is_dup = "DUP" in alts[called_idx - 1].upper()
                            else:
                                is_dup = (svtype_info == "DUP")
                        else:
                            is_dup = (svtype_info == "DUP")
                        # Use configurable Q_EXACT floor (default -1.0 for both DEL/DUP) so calls passing
                        # max_sensitivity Stage 4 filtering (Q_EXACT >= -1.0) are never zeroed out (D2-05).
                        min_q_exact = clamms_q_exact_dup_min if is_dup else clamms_q_exact_del_min
                        if q_exact >= min_q_exact:
                            qual_norm = min(1000.0, max(0.0, universal_baseline * (max(0.0, q_some) / max(1e-6, clamms_baseline))))
                        else:
                            qual_norm = 0.0
                        metric_used = "Q_SOME"

            # -------------------------------------------------------------------------
            # 3. XHMM Normalization (Atomic Contract: supports 1-element compliant SQ
            #    AND legacy 2-element SQ on both single-ALT and multi-allelic <DEL>,<DUP>):
            # - Metric: SQ (Phred-scaled genotype quality score from Viterbi HMM).
            # - Baseline: 50.0; piecewise [0, 50] -> [0, 100], (50, 99] -> (100, 1000].
            # -------------------------------------------------------------------------
            elif caller == "XHMM":
                if sample is not None and "SQ" in sample:
                    gt = sample.get("GT", (None,))
                    alts = record.alts or ()
                    svtype_info = str(record.info["SVTYPE"]).upper() if "SVTYPE" in record.info and record.info["SVTYPE"] is not None else ""
                    sq_val = sample["SQ"]
                    if sq_val is not None:
                        if isinstance(sq_val, (tuple, list)):
                            if len(sq_val) == 0:
                                sq = None
                            elif len(sq_val) == 1:
                                sq = _finite_float(sq_val[0])
                            else:
                                idx = 0
                                if len(alts) == 1:
                                    # Legacy single-ALT <DUP> carrying unsliced 2-element SQ=(del_sq, dup_sq)
                                    if "DUP" in alts[0].upper() or svtype_info == "DUP":
                                        idx = 1
                                else:
                                    # Multi-allelic <DEL>,<DUP>: infer allele index strictly from GT (1->0, 2->1)
                                    called_idx = next((g for g in (gt or ()) if g is not None and g > 0), None)
                                    if called_idx is not None:
                                        idx = called_idx - 1
                                    elif svtype_info == "DUP":
                                        idx = 1
                                sq = _finite_float(sq_val[idx] if 0 <= idx < len(sq_val) else sq_val[0])
                        else:
                            sq = _finite_float(sq_val)
                        if sq is not None:
                            raw_metric = sq
                            sq_pos = max(0.0, sq)
                            if sq_pos <= xhmm_baseline:
                                qual_norm = universal_baseline * (sq_pos / max(1e-6, xhmm_baseline))
                            else:
                                denom = max(1.0, 99.0 - xhmm_baseline)
                                qual_norm = universal_baseline + (sq_pos - xhmm_baseline) * (900.0 / denom)
                            qual_norm = min(1000.0, max(0.0, qual_norm))
                            metric_used = "SQ"

            # -------------------------------------------------------------------------
            # 4. GATK-gCNV Normalization:
            # - Metric: QS (Phred-scaled Quality Score from hybrid Variational Inference).
            # - Baseline: Unified copy-state-invariant divisor T_GATK(NP) = min(400, max(50, 4*NP))
            #   with sex-aware female chrY CN=0 / chrX CN=2 / male chrX CN=1 reference exclusion.
            # -------------------------------------------------------------------------
            elif caller == "GATK":
                if sample is not None and "QS" in sample and "CN" in sample and "NP" in sample:
                    qs = _finite_float(sample["QS"])
                    cn_f = _finite_float(sample["CN"])
                    n_int = _finite_float(sample["NP"])
                    if qs is not None and cn_f is not None and n_int is not None:
                        cn = int(cn_f)
                        raw_metric = qs

                        chrom_clean = str(record.chrom).replace('chr', '').replace('CHR', '').strip().upper()
                        is_sex_chrom = chrom_clean in ['X', 'Y']
                        alts_set = set(record.alts) if record.alts else set()
                        svtype = str(record.info["SVTYPE"]).upper() if "SVTYPE" in record.info and record.info["SVTYPE"] is not None else ""
                        is_explicit_del = ("<DEL>" in alts_set) or (svtype == "DEL")
                        is_explicit_dup = ("<DUP>" in alts_set) or (svtype == "DUP")

                        s_key = list(record.samples.keys())[0] if len(record.samples) > 0 else None
                        sample_sex = sex_map.get(s_key) if s_key else None

                        t_gatk = compute_gatk_divisor(
                            n_probes=n_int,
                            cn=cn,
                            is_explicit_del=is_explicit_del,
                            is_explicit_dup=is_explicit_dup,
                            is_sex_chrom=is_sex_chrom,
                            sample_sex=sample_sex,
                            chrom=chrom_clean,
                        )

                        if t_gatk is not None:
                            qual_norm = min(1000.0, max(0.0, universal_baseline * (max(0.0, qs) / t_gatk)))
                            metric_used = "QS"

            # -------------------------------------------------------------------------
            # 5. CNVkit Normalization:
            # - Metric: CNQ / GQ if available; fallback to |FOLD_CHANGE_LOG| (cnvkit.py export vcf)
            #   or legacy |log2| depth ratio.
            # - Baseline: 15.0 for CNQ/GQ; 0.5 for |FOLD_CHANGE_LOG| / |log2|.
            # -------------------------------------------------------------------------
            elif caller == "CNVKIT":
                if sample is not None:
                    if "CNQ" in sample and sample["CNQ"] is not None:
                        cnq = _finite_float(sample["CNQ"])
                        if cnq is not None:
                            raw_metric = cnq
                            qual_norm = min(1000.0, max(0.0, universal_baseline * (max(0.0, cnq) / max(1e-6, cnvkit_baseline_cnq))))
                            metric_used = "CNQ"
                    elif "GQ" in sample and sample["GQ"] is not None:
                        gq = _finite_float(sample["GQ"])
                        if gq is not None:
                            raw_metric = gq
                            qual_norm = min(1000.0, max(0.0, universal_baseline * (max(0.0, gq) / max(1e-6, cnvkit_baseline_cnq))))
                            metric_used = "GQ"
                    elif "FOLD_CHANGE_LOG" in record.info and record.info["FOLD_CHANGE_LOG"] is not None:
                        fcl_raw = record.info["FOLD_CHANGE_LOG"]
                        if isinstance(fcl_raw, (list, tuple)):
                            fcl_raw = fcl_raw[0] if fcl_raw else None
                        fcl_f = _finite_float(fcl_raw)
                        if fcl_f is not None:
                            log2_val = abs(fcl_f)
                            raw_metric = log2_val
                            qual_norm = min(1000.0, max(0.0, universal_baseline * (log2_val / max(1e-6, cnvkit_baseline_log2))))
                            metric_used = "FOLD_CHANGE_LOG"
                    elif "log2" in record.info and record.info["log2"] is not None:
                        l2_raw = record.info["log2"]
                        if isinstance(l2_raw, (list, tuple)):
                            l2_raw = l2_raw[0] if l2_raw else None
                        l2_f = _finite_float(l2_raw)
                        if l2_f is not None:
                            log2_val = abs(l2_f)
                            raw_metric = log2_val
                            qual_norm = min(1000.0, max(0.0, universal_baseline * (log2_val / max(1e-6, cnvkit_baseline_log2))))
                            metric_used = "log2"

            # -------------------------------------------------------------------------
            # 6. DRAGEN Germline Normalization:
            # - Metric: Standard VCF QUAL score emitted by Illumina FPGA pipeline.
            # - Permits PASS, '.', cnvLength, and cnvQual when profile thresholds allow.
            # - Baseline: 30.0; piecewise [0, 30] -> [0, 100], (30, 300] -> (100, 1000].
            # -------------------------------------------------------------------------
            elif caller == "DRAGEN":
                dragen_allowed_filters = {"PASS", ".", "cnvLength", "cnvQual", "cnvBinCount"}
                filt_keys = set(record.filter.keys())
                if orig_qual is not None and (not filt_keys or filt_keys.issubset(dragen_allowed_filters)):
                    dragen_qual = _finite_float(orig_qual)
                    if dragen_qual is not None:
                        raw_metric = dragen_qual
                        dq_pos = max(0.0, dragen_qual)
                        if dq_pos <= dragen_baseline:
                            qual_norm = universal_baseline * (dq_pos / max(1e-6, dragen_baseline))
                        else:
                            denom = max(1.0, 300.0 - dragen_baseline)
                            qual_norm = universal_baseline + (dq_pos - dragen_baseline) * (900.0 / denom)
                        qual_norm = min(1000.0, max(0.0, qual_norm))
                        metric_used = "QUAL"

            # -------------------------------------------------------------------------
            # 7. ExomeDepth Normalization:
            # - Metric: BF (Bayes Factor: log10 ratio of CNV likelihood to diploid).
            # - Baseline: 10.0 (aligned with balanced quality-filter gate BF >= 10.0).
            # - Formula: QUAL_base = min(1000.0, 100.0 * (max(0, BF) / exomedepth_baseline))
            # -------------------------------------------------------------------------
            elif caller == "EXOMEDEPTH":
                bf_val = None
                if sample is not None and "BF" in sample and sample["BF"] is not None:
                    bf_val = _finite_float(sample["BF"])
                if bf_val is None and "BF" in record.info and record.info["BF"] is not None:
                    bf_raw = record.info["BF"]
                    if isinstance(bf_raw, (list, tuple)):
                        bf_raw = bf_raw[0] if bf_raw else None
                    bf_val = _finite_float(bf_raw)
                if bf_val is None and orig_qual is not None:
                    bf_val = _finite_float(orig_qual)

                if bf_val is not None:
                    raw_metric = bf_val
                    qual_norm = min(1000.0, max(0.0, universal_baseline * (max(0.0, bf_val) / max(1e-6, exomedepth_baseline))))
                    metric_used = "BF"

        except (ValueError, TypeError, IndexError) as e:
            print(f"Warning: processing record {record.chrom}:{record.pos} {record.id}: {e}")

        # -----------------------------------------------------------------------------
        # TARGET-AWARE PROBE-LENGTH HARMONISATION (HYBRID CAPTURE LANDER-WATERMAN)
        # -----------------------------------------------------------------------------
        if qual_norm is not None and enable_probe_length_harmonisation:
            record_length = max(1, record.stop - record.pos)

            # Probe multiplicity: include GATK (NP), DRAGEN (BC), XHMM (NUMT), CNVkit (PROBES), etc.
            probe_tags = ["NP", "BC", "NUMT", "PROBES", "N_TARGETS", "NUM_TARG", "TARGETS", "NEXONS", "NUM_POINTS"]
            n_probes = None
            if sample is not None:
                for probe_tag in probe_tags:
                    if probe_tag in sample and sample[probe_tag] is not None:
                        try:
                            val = _finite_float(sample[probe_tag])
                            if val is not None and val > 0:
                                n_probes = val
                                break
                        except (ValueError, TypeError) as _exc:
                            _cnv_log_suppressed("normalise_cnv_caller_quality_scores.py:433", _exc)
            if n_probes is None:
                for probe_tag in probe_tags:
                    if probe_tag in record.info and record.info[probe_tag] is not None:
                        try:
                            val = _finite_float(record.info[probe_tag])
                            if val is not None and val > 0:
                                n_probes = val
                                break
                        except (ValueError, TypeError) as _exc:
                            _cnv_log_suppressed("normalise_cnv_caller_quality_scores.py:443", _exc)

            if n_probes is None or n_probes <= 0:
                n_probes = 1.0

            qual_norm, phi_eff, _phi_raw = apply_probe_length_harmonisation(
                qual_base=qual_norm,
                n_probes=n_probes,
                record_length=record_length,
                ref_exon_length=ref_exon_length,
                min_lw_factor=min_lw_factor,
                max_lw_factor=max_lw_factor,
                universal_baseline=universal_baseline,
            )

            if sample is not None:
                sample["LWF"] = round(float(phi_eff), 3)
                sample["NPEFF"] = round(float(n_probes), 1)

        # -----------------------------------------------------------------------------
        # CONTINUOUS SAMPLE QC INTEGRITY PENALTY (ASYMMETRIC QUERY ATTENUATION)
        # -----------------------------------------------------------------------------
        sample_name = list(record.samples.keys())[0] if len(record.samples) > 0 else None
        if sample_name and sample_name in penalties:
            p_info = penalties[sample_name]
            omega = p_info['omega']
            tier = p_info['tier']
            if sample is not None:
                sample["OMEGA"] = round(float(omega), 3)
                sample["QC_TIER"] = int(tier)
            if qual_norm is not None:
                qual_norm = min(1000.0, max(0.0, qual_norm * omega))

            # Apply transparent quality triage warning filters across all 5 Cohort QC gates
            if p_info['corr'] < 0.85:
                record.filter.add("QC_CORRELATION_WARN")
            if p_info['dup'] > 0.20:
                record.filter.add("QC_HIGH_DUPLICATION")
            if p_info['depth'] < 30.0:
                record.filter.add("QC_LOW_DEPTH")
            if p_info.get('breadth', 1.0) < 0.75:
                record.filter.add("QC_LOW_BREADTH")
            if p_info.get('map_rate', 1.0) < 0.95:
                record.filter.add("QC_LOW_MAPPING")

        # Set the normalized quality score in the QUAL field (clamped [0, 1000], None if missing/non-finite)
        if qual_norm is not None and math.isfinite(float(qual_norm)):
            qual_norm = float(qual_norm)
            record.qual = round(max(0.0, min(1000.0, qual_norm)), 2)
        else:
            record.qual = None

        if sample is not None:
            # Always prefer uncapped caller raw_metric in FORMAT/OQ; fall back to orig_qual only if None
            if raw_metric is not None and math.isfinite(float(raw_metric)):
                sample["OQ"] = round(float(raw_metric), 2)
            elif orig_qual is not None and math.isfinite(float(orig_qual)):
                sample["OQ"] = round(float(orig_qual), 2)
            elif "OQ" in sample:
                sample["OQ"] = None
            sample["OAS"] = metric_used  # Store original metric identifier in format metadata
            # Explicitly initialise String FORMAT/OAS on secondary samples in multi-sample VCFs
            # so htslib does not leak raw BCF vector-end ASCII BEL (0x07) padding bytes.
            for _s_idx, _s_obj in enumerate(record.samples.values()):
                if _s_idx > 0:
                    _s_obj["OAS"] = "."

        # Stamp canonical INFO/TOOL provenance for downstream Truvari/SURVIVOR concordance attribution
        try:
            tool_num = vcf.header.info["TOOL"].number
            record.info["TOOL"] = canonical_tool if tool_num == 1 else (canonical_tool,)
        except Exception as _exc:
            _cnv_log_suppressed("normalise_cnv_caller_quality_scores.py:stamp_tool", _exc)

        # Guard against hostile/corrupted coordinates (POS<1, END<POS) or non-finite INFO/FORMAT floats
        try:
            if record.pos is not None and record.pos < 1:
                record.pos = 1
            if record.stop is not None and record.pos is not None and record.stop < record.pos:
                record.stop = record.pos
            if "END" in record.info and record.info["END"] is not None:
                try:
                    if int(record.info["END"]) < int(record.pos):
                        record.info["END"] = int(record.pos)
                except (TypeError, ValueError):
                    pass
            if record.qual is None and "QUAL_NORM" in record.info:
                del record.info["QUAL_NORM"]
            for _ik in list(record.info.keys()):
                if _ik == "END":
                    continue
                _iv = record.info[_ik]
                if isinstance(_iv, float) and not math.isfinite(_iv):
                    del record.info[_ik]
                elif isinstance(_iv, (tuple, list)) and any(isinstance(_x, float) and not math.isfinite(_x) for _x in _iv):
                    _cleaned_iv = tuple(None if (isinstance(_x, float) and not math.isfinite(_x)) else _x for _x in _iv)
                    if all(_x is None for _x in _cleaned_iv):
                        del record.info[_ik]
                    else:
                        record.info[_ik] = _cleaned_iv
            for _s_obj in record.samples.values():
                for _k in list(_s_obj.keys()):
                    _v = _s_obj[_k]
                    if isinstance(_v, float) and not math.isfinite(_v):
                        _s_obj[_k] = None
                    elif isinstance(_v, (tuple, list)) and any(isinstance(_x, float) and not math.isfinite(_x) for _x in _v):
                        _s_obj[_k] = tuple(None if (isinstance(_x, float) and not math.isfinite(_x)) else _x for _x in _v)
        except Exception as _exc:
            _cnv_log_suppressed("normalise_cnv_caller_quality_scores.py:sanitise_record", _exc)

        try:
            out.write(record)
        except (OSError, ValueError) as _write_exc:
            sys.stderr.write(
                f"WARNING: Skipping malformed VCF record at {record.chrom}:{record.pos} "
                f"that htslib rejected during write: {_write_exc}\n"
            )

    vcf.close()
    out.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Normalise CNV caller quality scores to a common scale.'
    )
    parser.add_argument(
        '--input_vcf', required=True,
        help='Input VCF file (plain or bgzipped)'
    )
    parser.add_argument(
        '--output_vcf', required=True,
        help='Output VCF file path'
    )
    parser.add_argument(
        '--caller', required=True,
        help='Name of the CNV caller that produced the input VCF'
    )
    parser.add_argument(
        '--sample_qc_penalties', default=None,
        help='Path to TSV containing sample-level QC penalty factors (sample_qc_penalties.tsv)'
    )
    parser.add_argument(
        '--sexinfo', default=None,
        help='Optional path to sample sex TSV (SAMPLE\\tM|F) for allosomal CN disambiguation'
    )
    parser.add_argument(
        '--canoes_baseline', type=float, default=65.0,
        help='CANOES Q_SOME baseline mapping to 100.0 (default: 65.0)'
    )
    parser.add_argument(
        '--clamms_baseline', type=float, default=50.0,
        help='CLAMMS Q_SOME baseline mapping to 100.0 (default: 50.0)'
    )
    parser.add_argument(
        '--clamms_q_exact_del_min', type=float, default=-1.0,
        help='CLAMMS minimum Q_EXACT floor for DEL normalisation (default: -1.0, compatible with all profiles)'
    )
    parser.add_argument(
        '--clamms_q_exact_dup_min', type=float, default=-1.0,
        help='CLAMMS minimum Q_EXACT floor for DUP normalisation (default: -1.0, compatible with all profiles)'
    )
    parser.add_argument(
        '--xhmm_baseline', type=float, default=50.0,
        help='XHMM SQ baseline mapping to 100.0 (default: 50.0)'
    )
    parser.add_argument(
        '--cnvkit_baseline_cnq', type=float, default=15.0,
        help='CNVkit CNQ baseline mapping to 100.0 (default: 15.0)'
    )
    parser.add_argument(
        '--cnvkit_baseline_log2', type=float, default=0.5,
        help='CNVkit log2 baseline mapping to 100.0 (default: 0.5)'
    )
    parser.add_argument(
        '--dragen_baseline', type=float, default=30.0,
        help='DRAGEN QUAL baseline mapping to 100.0 (default: 30.0)'
    )
    parser.add_argument(
        '--exomedepth_baseline', type=float, default=10.0,
        help='ExomeDepth Bayes Factor baseline mapping to 100.0 (default: 10.0, aligned with balanced BF >= 10 gate)'
    )
    parser.add_argument(
        '--enable_probe_length_harmonisation', action='store_true', default=False,
        help='Enable Target-Aware Probe-Length Harmonisation (Hybrid Capture Lander-Waterman)'
    )
    parser.add_argument(
        '--enable_lander_waterman', action='store_true', default=False,
        help='Alias for --enable_probe_length_harmonisation'
    )
    parser.add_argument(
        '--ref_exon_length', type=float, default=300.0,
        help='Reference median exon target length in bp (default: 300.0)'
    )
    parser.add_argument(
        '--min_lw_factor', type=float, default=0.50,
        help='Minimum bounds for Lander-Waterman length clipping (default: 0.50)'
    )
    parser.add_argument(
        '--max_lw_factor', type=float, default=2.00,
        help='Maximum bounds for Lander-Waterman length clipping (default: 2.00)'
    )
    args = parser.parse_args()

    enable_lw = args.enable_probe_length_harmonisation or args.enable_lander_waterman

    standardize_cnv_qual(
        args.input_vcf,
        args.output_vcf,
        args.caller,
        sample_qc_penalties=args.sample_qc_penalties,
        sexinfo=args.sexinfo,
        canoes_baseline=args.canoes_baseline,
        clamms_baseline=args.clamms_baseline,
        clamms_q_exact_del_min=args.clamms_q_exact_del_min,
        clamms_q_exact_dup_min=args.clamms_q_exact_dup_min,
        xhmm_baseline=args.xhmm_baseline,
        cnvkit_baseline_cnq=args.cnvkit_baseline_cnq,
        cnvkit_baseline_log2=args.cnvkit_baseline_log2,
        dragen_baseline=args.dragen_baseline,
        exomedepth_baseline=args.exomedepth_baseline,
        enable_probe_length_harmonisation=enable_lw,
        ref_exon_length=args.ref_exon_length,
        min_lw_factor=args.min_lw_factor,
        max_lw_factor=args.max_lw_factor
    )
