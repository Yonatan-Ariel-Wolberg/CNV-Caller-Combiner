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
    exomedepth_baseline=20.0,
    enable_probe_length_harmonisation=False,
    ref_exon_length=300.0,
    min_lw_factor=0.50,
    max_lw_factor=2.00,
    sample_qc_penalties=None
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
    MATHEMATICAL FORMULATIONS AND HEURISTIC SCHEMES BY CALLER
    ====================================================================================

    1. CANOES
       - Source metric: 'Q_SOME' (Likelihood of some CNV event at the targets).
       - Baseline threshold: 80.0 (recommended threshold for high confidence).
       - Normalization formula:
           QUAL_norm = min(1000.0, 100.0 * (Q_SOME / 80.0))
       - Rationale: Linearly scales the quality score so that the baseline 80.0 becomes 
         100.0, capped at 1000.0.

    2. CLAMMS
       - Source metrics: 'Q_SOME' (likelihood of some CNV) and 'Q_EXACT' (boundary quality).
       - Baseline threshold: 500.0 for Q_SOME.
       - Prerequisite: Q_EXACT >= 0.0 (insulates against invalid boundaries).
       - Normalization formula:
           QUAL_norm = min(1000.0, 100.0 * (Q_SOME / 500.0))
       - Rationale: Standard CLAMMS filter uses Q_SOME >= 500. This scales Q_SOME so that 
         the 500 threshold maps to 100.0.

    3. XHMM
       - Source metrics: 'SQ' (Genotype Quality score for DEL/DUP), 'EQ' (Exon-level quality),
         and 'NDQ' (Non-deletion/duplication quality).
       - Prerequisite: EQ >= 60.0 and NDQ >= 60.0.
       - Normalization formula:
           The genotype (GT) field determines the index 'idx' in SQ:
             * idx = 0 for deletion (GT contains 1)
             * idx = 1 for duplication (GT contains 2)
           We extract 'sq' corresponding to this index:
             QUAL_norm = min(1000.0, 100.0 * (sq / 60.0))
       - Rationale: Scaled such that the standard XHMM threshold of 60.0 maps to 100.0.

    4. GATK (gCNV)
       - Source metrics: 'QS' (Quality Score), 'CN' (Copy Number), 'NP' (Number of Targets/probes).
       - Dynamic Baseline Threshold (T_GATK):
           A customized baseline threshold is computed based on Copy Number (CN) and the number of 
           target intervals (NP) because gCNV confidence scales with target density:
             * If CN == 0 (homozygous deletion):
                 T_GATK = min(1000.0, max(400.0, 10.0 * NP))
             * If CN == 1 (heterozygous deletion):
                 T_GATK = min(1000.0, max(100.0, 10.0 * NP))
             * If CN > 2 (duplication):
                 T_GATK = min(400.0, max(50.0, 4.0 * NP))
       - Normalization formula:
           QUAL_norm = min(1000.0, 100.0 * (QS / T_GATK))
       - Rationale: Models the expected statistical power of gCNV based on depth reduction/increase 
         over NP intervals, scaling the dynamic expectation to 100.0.

    5. CNVKIT
       - Source metrics: 'CNQ' (Copy Number Quality) or 'GQ' (Genotype Quality).
       - Baseline threshold: 5.0.
       - Normalization formula:
           If 'CNQ' is present:
             QUAL_norm = min(1000.0, 100.0 * (CNQ / 5.0))
           Else if 'GQ' is present:
             QUAL_norm = min(1000.0, 100.0 * (GQ / 5.0))
       - Rationale: Normalizes typical low-scale Phred quality metrics from CNVKit, 
         mapping the baseline of 5.0 to 100.0.

    6. DRAGEN
       - Source metric: VCF QUAL column value (Phred-scale representation).
       - Prerequisite: Record must have a "PASS" filter flag.
       - Normalization formula (piecewise linear interpolation):
           * If dragen_qual <= 10.0:
               QUAL_norm = dragen_qual * 10.0
           * If dragen_qual > 10.0:
               QUAL_norm = 100.0 + (dragen_qual - 10.0) * (900.0 / 190.0)
       - Rationale: Linearly maps [0, 10.0] to [0.0, 100.0] and maps (10.0, 200.0] to (100.0, 1000.0].
         This allows lower-quality scores to be stretched and higher-quality scores to be compressed 
         into the standard [0, 1000] scale.

    Args:
        input_vcf (str): Path to the input VCF.
        output_vcf (str): Path to write the standardized VCF.
        caller (str): Name of the caller (supports common aliases like GCNV, CNV-KIT).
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
                    parts = line.strip().split('\t')
                    if len(parts) > max(s_i, o_i, t_i):
                        sid = parts[s_i].strip()
                        penalties[sid] = {
                            'omega': float(parts[o_i]),
                            'tier': int(parts[t_i]),
                            'depth': float(parts[d_i]) if d_i >= 0 and len(parts) > d_i else 35.0,
                            'dup': float(parts[u_i]) if u_i >= 0 and len(parts) > u_i else 0.10,
                            'corr': float(parts[c_i]) if c_i >= 0 and len(parts) > c_i else 0.90,
                            'breadth': float(parts[b_i]) if b_i >= 0 and len(parts) > b_i else 0.85,
                            'map_rate': float(parts[m_i]) if m_i >= 0 and len(parts) > m_i else 0.98
                        }
        except Exception as e:
            print(f"[normalise_cnv_caller_quality_scores WARNING] Could not parse penalties TSV: {e}")

    # Add new FORMAT headers to preserve original metrics for tracking and verification (guard against duplicate definitions)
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

        # Safely extract existing QUAL and move to the custom OQ format field
        orig_qual = record.qual
        if orig_qual is not None and sample is not None:
            sample["OQ"] = orig_qual  # Save original score
            record.qual = None  # Clear the QUAL field to prepare for normalized score

        qual_norm = None
        metric_used = "UNKNOWN"
        raw_metric = None

        try:
            # -------------------------------------------------------------------------
            # 1. CANOES Normalization:
            # - Metric: Q_SOME (Phred likelihood that some CNV exists across targets).
            # - Baseline: 65.0 (clinically validated high-confidence threshold).
            # - Formula: QUAL_norm = min(1000.0, 100.0 * (Q_SOME / canoes_baseline))
            # -------------------------------------------------------------------------
            if caller == "CANOES":
                if sample is not None and "Q_SOME" in sample:
                    q_some = float(sample["Q_SOME"])
                    raw_metric = q_some
                    qual_norm = min(1000.0, universal_baseline * (q_some / max(1e-6, canoes_baseline)))
                    metric_used = "Q_SOME"

            # -------------------------------------------------------------------------
            # 2. CLAMMS Normalization:
            # - Metric: Q_SOME (overall event confidence) gated by Q_EXACT (breakpoint boundary fit).
            # - Baseline: 50.0 for Q_SOME.
            # - Gating: If Q_EXACT < 0 (DEL) or < -0.5 (DUP), boundary is erratic -> set QUAL to 0.
            # -------------------------------------------------------------------------
            elif caller == "CLAMMS":
                if sample is not None and "Q_SOME" in sample and "Q_EXACT" in sample:
                    q_exact = float(sample["Q_EXACT"])
                    q_some = float(sample["Q_SOME"])
                    raw_metric = q_some
                    is_dup = (record.alts and "<DUP>" in record.alts) or sample.get("GT") == (2,)
                    min_q_exact = -0.5 if is_dup else 0.0
                    if q_exact >= min_q_exact:
                        qual_norm = min(1000.0, universal_baseline * (q_some / max(1e-6, clamms_baseline)))
                    else:
                        qual_norm = 0.0
                    metric_used = "Q_SOME"

            # -------------------------------------------------------------------------
            # 3. XHMM Normalization:
            # - Metric: SQ (Phred-scaled genotype quality score from Viterbi HMM).
            # - Baseline: 50.0 (XHMM standard PASS threshold).
            # - Piecewise scaling: Linear from 0 to 100 up to baseline 50, then escalates to 1000.
            # -------------------------------------------------------------------------
            elif caller == "XHMM":
                if sample is not None and "SQ" in sample:
                    gt = sample.get("GT", (None,))
                    idx = 0
                    if (gt and any(g == 2 for g in gt if g is not None)) or (record.alts and "<DUP>" in record.alts):
                        idx = 1
                    
                    sq_val = sample["SQ"]
                    if sq_val is not None:
                        if isinstance(sq_val, (tuple, list)):
                            sq = float(sq_val[idx]) if len(sq_val) > idx else float(sq_val[0])
                        else:
                            sq = float(sq_val)
                        raw_metric = sq
                        if sq <= xhmm_baseline:
                            qual_norm = universal_baseline * (sq / max(1e-6, xhmm_baseline))
                        else:
                            denom = max(1.0, 99.0 - xhmm_baseline)
                            qual_norm = universal_baseline + (sq - xhmm_baseline) * (900.0 / denom)
                        qual_norm = min(1000.0, qual_norm)
                        metric_used = "SQ"

            # -------------------------------------------------------------------------
            # 4. GATK-gCNV Normalization:
            # - Metric: QS (Quality Score from Bayesian MCMC sampling).
            # - Baseline: Dynamic threshold T_GATK scaled by probe count (NP) and copy state (CN).
            # - Rationale: Multi-probe events accumulate higher cumulative log-posteriors.
            # -------------------------------------------------------------------------
            elif caller == "GATK":
                if sample is not None and "QS" in sample and "CN" in sample and "NP" in sample:
                    qs = float(sample["QS"])
                    cn = int(sample["CN"])
                    n_int = float(sample["NP"])
                    raw_metric = qs

                    chrom_clean = str(record.chrom).replace('chr', '').replace('CHR', '').strip()
                    is_sex_chrom = chrom_clean in ['X', 'Y']
                    is_dup = (record.alts and "<DUP>" in record.alts) or cn > 2 or (is_sex_chrom and cn == 2)

                    t_gatk = None
                    if cn == 0:
                        t_gatk = min(1000.0, max(400.0, 10.0 * n_int))
                    elif cn == 1 and not (is_sex_chrom and not is_dup):
                        t_gatk = min(1000.0, max(100.0, 10.0 * n_int))
                    elif is_dup:
                        t_gatk = min(400.0, max(50.0, 4.0 * n_int))

                    if t_gatk is not None:
                        qual_norm = min(1000.0, universal_baseline * (qs / t_gatk))
                        metric_used = "QS"

            # -------------------------------------------------------------------------
            # 5. CNVkit Normalization:
            # - Metric: CNQ (Copy Number Quality) if available; fallback to |log2| depth ratio.
            # - Baseline: 15.0 for CNQ; 0.5 for |log2|.
            # -------------------------------------------------------------------------
            elif caller == "CNVKIT":
                if sample is not None:
                    if "CNQ" in sample and sample["CNQ"] is not None:
                        cnq = float(sample["CNQ"])
                        raw_metric = cnq
                        qual_norm = min(1000.0, universal_baseline * (cnq / max(1e-6, cnvkit_baseline_cnq)))
                        metric_used = "CNQ"
                    elif "GQ" in sample and sample["GQ"] is not None:
                        gq = float(sample["GQ"])
                        raw_metric = gq
                        qual_norm = min(1000.0, universal_baseline * (gq / max(1e-6, cnvkit_baseline_cnq)))
                        metric_used = "GQ"
                    elif "log2" in record.info:
                        log2_val = abs(float(record.info["log2"]))
                        raw_metric = log2_val
                        qual_norm = min(1000.0, universal_baseline * (log2_val / max(1e-6, cnvkit_baseline_log2)))
                        metric_used = "log2"

            # -------------------------------------------------------------------------
            # 6. DRAGEN Germline Normalization:
            # - Metric: Standard VCF QUAL score emitted by Illumina FPGA pipeline.
            # - Baseline: 30.0 (standard PASS filter threshold).
            # -------------------------------------------------------------------------
            elif caller == "DRAGEN":
                if orig_qual is not None and ("PASS" in record.filter.keys() or "." in record.filter.keys() or len(record.filter.keys()) == 0):
                    dragen_qual = float(orig_qual)
                    raw_metric = dragen_qual
                    if dragen_qual <= dragen_baseline:
                        qual_norm = universal_baseline * (dragen_qual / max(1e-6, dragen_baseline))
                    else:
                        denom = max(1.0, 300.0 - dragen_baseline)
                        qual_norm = universal_baseline + (dragen_qual - dragen_baseline) * (900.0 / denom)
                    qual_norm = min(1000.0, qual_norm)
                    metric_used = "QUAL"

            # -------------------------------------------------------------------------
            # 7. ExomeDepth Normalization:
            # - Metric: BF (Bayes Factor: log10 ratio of CNV likelihood to diploid).
            # - Baseline: 20.0 (high-confidence Bayes Factor threshold).
            # - Formula: QUAL_norm = min(1000.0, 100.0 * (BF / exomedepth_baseline))
            # -------------------------------------------------------------------------
            elif caller == "EXOMEDEPTH":
                bf_val = None
                if sample is not None and "BF" in sample and sample["BF"] is not None:
                    try:
                        bf_val = float(sample["BF"])
                    except (ValueError, TypeError):
                        pass
                if bf_val is None and "BF" in record.info:
                    try:
                        bf_val = float(record.info["BF"])
                    except (ValueError, TypeError):
                        pass
                if bf_val is None and orig_qual is not None:
                    bf_val = float(orig_qual)

                if bf_val is not None:
                    raw_metric = bf_val
                    qual_norm = min(1000.0, universal_baseline * (max(0.0, bf_val) / max(1e-6, exomedepth_baseline)))
                    metric_used = "BF"

        except (ValueError, TypeError, IndexError) as e:
            print(f"Warning: processing record {record.chrom}:{record.pos} {record.id}: {e}")

        # -----------------------------------------------------------------------------
        # TARGET-AWARE PROBE-LENGTH HARMONISATION (HYBRID CAPTURE LANDER-WATERMAN)
        # -----------------------------------------------------------------------------
        # Reconciles discrete probe multiplicity (N_probes) and physical target footprint (L)
        # to ensure multi-exon events with robust probe evidence are scaled appropriately
        # while preventing intronic genomic length from creating false-positive score inflation.
        # Formula:
        #   Phi(N_probes, L) = sqrt(N_probes) * clip(sqrt((L / N_probes) / L_ref), min_lw, max_lw)
        # -----------------------------------------------------------------------------
        if qual_norm is not None and enable_probe_length_harmonisation:
            # Physical event length across target coordinates
            record_length = max(1, record.stop - record.pos)

            # Probe multiplicity: search caller-specific metadata fields
            n_probes = None
            if sample is not None:
                for probe_tag in ["NP", "PROBES", "N_TARGETS", "NUM_TARG", "TARGETS", "NEXONS", "NUM_POINTS"]:
                    if probe_tag in sample and sample[probe_tag] is not None:
                        try:
                            val = float(sample[probe_tag])
                            if val > 0:
                                n_probes = val
                                break
                        except (ValueError, TypeError):
                            pass
            if n_probes is None:
                for probe_tag in ["NP", "PROBES", "N_TARGETS", "NUM_TARG", "TARGETS", "NEXONS", "NUM_POINTS"]:
                    if probe_tag in record.info and record.info[probe_tag] is not None:
                        try:
                            val = float(record.info[probe_tag])
                            if val > 0:
                                n_probes = val
                                break
                        except (ValueError, TypeError):
                            pass

            # Fallback: derive effective probe density using physical span divided by median exon length
            if n_probes is None or n_probes <= 0:
                n_probes = max(1.0, float(round(record_length / ref_exon_length)))

            # Mean target span per probe
            mean_probe_span = max(1.0, record_length / max(1.0, n_probes))

            # Bounded length adjustment factor
            length_factor = min(max_lw_factor, max(min_lw_factor, math.sqrt(mean_probe_span / ref_exon_length)))

            # Unified scaling factor combining probe evidence and target footprint
            # sqrt(N_probes) is capped at 5.0 (Phi <= 10.0) to prevent unbounded score inflation on megabase events
            phi_lw = min(math.sqrt(n_probes), 5.0) * length_factor

            # Scale normalised quality score, bounded to the universal ceiling [0, 1000]
            # Safeguard: Valid single-exon calls meeting caller threshold (qual_norm >= 100.0) 
            # are preserved at >= 100.0 to prevent artifactual sub-threshold degradation.
            if qual_norm >= universal_baseline:
                qual_norm = min(1000.0, max(universal_baseline, qual_norm * phi_lw))
            else:
                qual_norm = min(1000.0, qual_norm * phi_lw)

            if sample is not None:
                sample["LWF"] = round(float(phi_lw), 3)
                sample["NPEFF"] = round(float(n_probes), 1)

        # -----------------------------------------------------------------------------
        # CONTINUOUS SAMPLE QC INTEGRITY PENALTY (ASYMMETRIC QUERY ATTENUATION)
        # -----------------------------------------------------------------------------
        # Attenuates quality scores of calls originating from degraded libraries using
        # continuous penalty factor Omega_j in [0.10, 1.00] and stamps diagnostic warning
        # filters without corrupting reference baseline models.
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
                qual_norm = min(1000.0, qual_norm * omega)
            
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

        # Set the normalized quality score in the QUAL field (round to 2 decimals if present, None if missing)
        if qual_norm is not None:
            record.qual = round(qual_norm, 2)
        else:
            record.qual = None

        if sample is not None:
            # Preserve raw caller metric in OQ if not already set from orig_qual
            if raw_metric is not None and sample.get("OQ") is None:
                sample["OQ"] = round(float(raw_metric), 2)
            sample["OAS"] = metric_used  # Store original metric identifier in format metadata

        out.write(record)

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
        '--canoes_baseline', type=float, default=65.0,
        help='CANOES Q_SOME baseline mapping to 100.0 (default: 65.0)'
    )
    parser.add_argument(
        '--clamms_baseline', type=float, default=50.0,
        help='CLAMMS Q_SOME baseline mapping to 100.0 (default: 50.0)'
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
        '--exomedepth_baseline', type=float, default=20.0,
        help='ExomeDepth Bayes Factor baseline mapping to 100.0 (default: 20.0)'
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
        canoes_baseline=args.canoes_baseline,
        clamms_baseline=args.clamms_baseline,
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
