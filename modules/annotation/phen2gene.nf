#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// MODULE: phen2gene.nf
// Purpose:
//   Prioritizes patient CNVs using patient-specific Human Phenotype Ontology (HPO)
//   clinical manifestations via Phen2Gene (Zhao et al., Nucleic Acids Res 2020).
// =====================================================================================

params.outdir = './results'
params.p2g_kb = null

// Process 1: Generate gene priority weights from an entire cohort manifest
/**
 * Computes per-patient Phen2Gene gene-priority weight tables (`*.gene_weights.tsv`) from a
 * cohort HPO phenotype manifest and optional local Phen2Gene knowledgebase directory.
 * Emits: optional `gene_weights` (`weights/*.gene_weights.tsv`).
 */
process PHEN2GENE_FROM_MANIFEST {
    tag "cohort_manifest"
    label 'phen2gene'
    publishDir "${params.outdir}/phen2gene/weights", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Cohort HPO manifest file and optional offline Phen2Gene knowledgebase directory
    path hpo_manifest
    path p2g_kb_dir

    output:
    path "weights/*.gene_weights.tsv", emit: gene_weights, optional: true

    script:
    // Forward local knowledgebase path when staged so HPC jobs run without external internet access
    def kb_arg = p2g_kb_dir ? "--p2g-kb \"${p2g_kb_dir}\"" : ""
    """
    # Generate one gene-weight TSV per HPO-profiled sample in the manifest
    python3 "${projectDir}/bin/run_phen2gene_wrapper.py" \\
        --manifest "${hpo_manifest}" \\
        --output-dir weights \\
        ${kb_arg}
    """
}

// Process 2: Annotate CNV candidates with patient-specific HPO gene match scores
/**
 * Attaches patient-specific Phen2Gene score, rank, matched HPO terms, and scoring source to
 * a single-sample CNV TSV/CSV table by selecting the highest-scoring overlapped gene per CNV.
 * Emits: `hpo_annotated_tsv` tuple `(sample_id, <sample_id>.hpo_annotated.tsv)`.
 */
process ANNOTATE_CNVS_WITH_HPO {
    tag "${sample_id}"
    label 'phen2gene'
    publishDir "${params.outdir}/phen2gene/annotated", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Sample identifier paired with its CNV table and patient-specific gene-weights TSV
    tuple val(sample_id), path(cnv_tsv), path(gene_weights_tsv)

    output:
    tuple val(sample_id), path("${sample_id}.hpo_annotated.tsv"), emit: hpo_annotated_tsv

    script:
    """
    # Map each CNV's overlapped genes against this patient's Phen2Gene weight table
    python3 - "${cnv_tsv}" "${gene_weights_tsv}" "${sample_id}.hpo_annotated.tsv" << 'EOF'
import math
import os
import sys
import pandas as pd
import numpy as np

cnv_file, weights_file, out_file = sys.argv[1], sys.argv[2], sys.argv[3]

# Auto-detect TSV vs CSV delimiter so both AnnotSV TSVs and cohort CSVs are accepted
sep = "\\t" if cnv_file.endswith(".tsv") or ".tsv." in cnv_file else ","
df_cnv = pd.read_csv(cnv_file, sep=sep, low_memory=False)

# Preserve schema on empty CNV tables by appending empty Phen2Gene columns
if df_cnv.empty:
    df_cnv["Phen2Gene_Score"] = []
    df_cnv["Phen2Gene_Rank"] = []
    df_cnv["Matched_HPO_Terms"] = []
    df_cnv["Scoring_Source"] = []
    df_cnv.to_csv(out_file, sep="\\t", index=False)
    sys.exit(0)

# Load non-empty per-sample Phen2Gene weights safely (handles missing/empty weight files)
df_w = pd.DataFrame()
if weights_file and os.path.exists(weights_file) and os.path.getsize(weights_file) > 0:
    with open(weights_file, encoding="utf-8") as fh:
        if fh.read().strip():
            df_w = pd.read_csv(weights_file, sep="\\t")

# Build an upper-cased gene symbol lookup rejecting NaN and non-finite scores
gene_map = {}
if not df_w.empty and "Gene_name" in df_w.columns:
    for _, r in df_w.iterrows():
        gene = str(r["Gene_name"]).strip().upper()
        try:
            sc = float(r.get("Phen2Gene_Score", np.nan))
            if not math.isfinite(sc):
                sc = np.nan
        except (ValueError, TypeError):
            sc = np.nan
        if np.isnan(sc):
            continue
        gene_map[gene] = {
            "score": sc,
            "rank": r.get("Rank", np.nan),
            "hpo": str(r.get("Matched_HPO_Terms", "")),
            "source": str(r.get("Scoring_Source", "")),
        }

# Locate the overlapped-genes column across AnnotSV and custom CNV table schemas
gene_col = next((c for c in ["Gene_name", "OVERLAPPED_GENES", "gene", "GENE", "SYMBOL"] if c in df_cnv.columns), None)

# Retain the maximum-scoring overlapped gene's Phen2Gene metadata for every CNV row
p2g_scores, p2g_ranks, p2g_hpos, p2g_sources = [], [], [], []
for _, row in df_cnv.iterrows():
    val_score = np.nan
    val_rank = np.nan
    val_hpo = ""
    val_src = ""
    if gene_col and pd.notna(row[gene_col]):
        raw_genes = str(row[gene_col]).replace(";", ",").replace("|", ",")
        genes = [g.strip().upper() for g in raw_genes.split(",") if g.strip() and g.strip() not in (".", "NA")]
        for g in genes:
            if g in gene_map:
                s = gene_map[g]["score"]
                if np.isnan(val_score) or s > val_score:
                    val_score = s
                    val_rank = gene_map[g]["rank"]
                    val_hpo = gene_map[g]["hpo"]
                    val_src = gene_map[g]["source"]
    p2g_scores.append(val_score)
    p2g_ranks.append(val_rank)
    p2g_hpos.append(val_hpo)
    p2g_sources.append(val_src)

# Write the HPO-prioritised CNV table
df_cnv["Phen2Gene_Score"] = p2g_scores
df_cnv["Phen2Gene_Rank"] = p2g_ranks
df_cnv["Matched_HPO_Terms"] = p2g_hpos
df_cnv["Scoring_Source"] = p2g_sources
df_cnv.to_csv(out_file, sep="\\t", index=False)
print(f"Annotated {len(df_cnv)} CNVs with Phen2Gene scores.")
EOF
    """
}

// Process 3: Cohort-aware HPO prioritisation for multi-sample AnnotSV / prioritized TSVs
// Matches each CNV row's carrier Samples_ID against each carrier's individual Phen2Gene weights.
/**
 * Annotates a multi-sample cohort CNV table (such as AnnotSV output) with carrier-specific
 * Phen2Gene scores by matching each row's `Samples_ID` carriers against their individual
 * staged `*.gene_weights.tsv` files and recording the highest-scoring `(gene, carrier)` match.
 * Emits: `hpo_annotated_tsv` tuple `(run_name, <run_name>.cohort_hpo_prioritized.tsv)`.
 */
process ANNOTATE_COHORT_CNVS_WITH_HPO {
    tag "${run_name}"
    label 'phen2gene'
    publishDir "${params.outdir}/phen2gene/cohort_annotated", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Cohort CNV table tuple plus all staged per-sample Phen2Gene weight files
    tuple val(run_name), path(cnv_tsv)
    path gene_weights_files

    output:
    tuple val(run_name), path("${run_name}.cohort_hpo_prioritized.tsv"), emit: hpo_annotated_tsv

    script:
    """
    # Join carrier-specific Phen2Gene weights across all cohort CNV rows
    python3 - "${cnv_tsv}" "${run_name}.cohort_hpo_prioritized.tsv" << 'EOF'
import glob
import math
import os
import re
import sys
import numpy as np
import pandas as pd

cnv_file, out_file = sys.argv[1], sys.argv[2]
sep = "\\t" if cnv_file.endswith(".tsv") or ".tsv." in cnv_file else ","
df_cnv = pd.read_csv(cnv_file, sep=sep, low_memory=False)

# Extra phenotype-prioritisation columns appended to the cohort CNV table
out_extra = [
    "Phen2Gene_Score",
    "Phen2Gene_Rank",
    "Phen2Gene_Top_Gene",
    "Phen2Gene_Top_Carrier",
    "Matched_HPO_Terms",
    "Scoring_Source",
]
if df_cnv.empty:
    for col in out_extra:
        df_cnv[col] = []
    df_cnv.to_csv(out_file, sep="\\t", index=False)
    sys.exit(0)

# Load per-sample gene weight tables: sample_id -> {UPPER_GENE: {score, rank, hpo, source}}
sample_weights = {}
for wf in sorted(glob.glob("*.gene_weights.tsv")):
    sid = os.path.basename(wf).replace(".gene_weights.tsv", "")
    if os.path.getsize(wf) == 0:
        continue
    df_w = pd.read_csv(wf, sep="\\t")
    if df_w.empty or "Gene_name" not in df_w.columns:
        continue
    gmap = {}
    for _, r in df_w.iterrows():
        gene = str(r["Gene_name"]).strip().upper()
        try:
            sc = float(r.get("Phen2Gene_Score", np.nan))
            if not math.isfinite(sc):
                continue
        except (ValueError, TypeError):
            continue
        gmap[gene] = {
            "score": sc,
            "rank": r.get("Rank", np.nan),
            "hpo": str(r.get("Matched_HPO_Terms", "")),
            "source": str(r.get("Scoring_Source", "")),
        }
    if gmap:
        sample_weights[sid] = gmap

# Identify gene-list and carrier-sample columns across AnnotSV or custom table formats
gene_col = next((c for c in ["Gene_name", "OVERLAPPED_GENES", "gene", "GENE", "SYMBOL"] if c in df_cnv.columns), None)
sample_col = next((c for c in ["Samples_ID", "Sample_ID", "sample_id", "SAMPLE", "SAMPLES"] if c in df_cnv.columns), None)

# Score every CNV strictly against its own carriers so phenotypes never bleed across patients
scores, ranks, top_genes, top_carriers, hpos, sources = [], [], [], [], [], []
for _, row in df_cnv.iterrows():
    best_sc = np.nan
    best_rk = np.nan
    best_g = ""
    best_s = ""
    best_h = ""
    best_src = ""

    genes = []
    if gene_col and pd.notna(row[gene_col]):
        raw_g = str(row[gene_col]).replace(";", ",").replace("|", ",")
        genes = [g.strip().upper() for g in raw_g.split(",") if g.strip() and g.strip() not in (".", "NA")]

    # Parse carrier IDs while ignoring AnnotSV overflow placeholders such as '+5more'
    carriers = []
    if sample_col and pd.notna(row[sample_col]):
        for tok in re.split(r"[,;|]+", str(row[sample_col])):
            st = tok.strip()
            if st and st != "." and not st.startswith("+"):
                carriers.append(st)
    elif len(sample_weights) == 1:
        carriers = list(sample_weights.keys())

    if genes and carriers:
        for sid in carriers:
            gmap = sample_weights.get(sid)
            if not gmap:
                continue
            for g in genes:
                hit = gmap.get(g)
                if hit is not None and (np.isnan(best_sc) or hit["score"] > best_sc):
                    best_sc = hit["score"]
                    best_rk = hit["rank"]
                    best_g = g
                    best_s = sid
                    best_h = hit["hpo"]
                    best_src = hit["source"]

    scores.append(best_sc)
    ranks.append(best_rk)
    top_genes.append(best_g)
    top_carriers.append(best_s)
    hpos.append(best_h)
    sources.append(best_src)

# Emit the cohort-wide HPO-prioritised TSV
df_cnv["Phen2Gene_Score"] = scores
df_cnv["Phen2Gene_Rank"] = ranks
df_cnv["Phen2Gene_Top_Gene"] = top_genes
df_cnv["Phen2Gene_Top_Carrier"] = top_carriers
df_cnv["Matched_HPO_Terms"] = hpos
df_cnv["Scoring_Source"] = sources
df_cnv.to_csv(out_file, sep="\\t", index=False)
print(f"[SUCCESS] Annotated {len(df_cnv)} cohort CNVs across {len(sample_weights)} HPO-profiled samples.")
EOF
    """
}

/**
 * Per-sample Phen2Gene subworkflow: generates patient gene weights from the HPO manifest,
 * left-joins them onto per-sample CNV tables, and annotates each sample's CNVs.
 */
workflow PHEN2GENE_PRIORITIZATION {
    take:
        manifest_ch // path(manifest)
        cnv_tsv_ch  // tuple(sample_id, path(cnv_tsv))

    main:
        // Stage optional offline Phen2Gene knowledgebase and compute per-sample gene weights
        def kb_ch = Channel.value(params.get('p2g_kb', null) ? file(params.p2g_kb, checkIfExists: true) : [])
        PHEN2GENE_FROM_MANIFEST(manifest_ch, kb_ch)

        // Key emitted weight files by sample ID extracted from '<sample_id>.gene_weights.tsv'
        weights_by_sample = PHEN2GENE_FROM_MANIFEST.out.gene_weights
            .flatten()
            .map { file -> tuple(file.name.replace('.gene_weights.tsv', ''), file) }

        // Keep all samples with CNV tables even if a sample had no HPO weight file (left join)
        joined_ch = cnv_tsv_ch
            .join(weights_by_sample, remainder: true)
            .filter { item -> item[1] != null }
            .map { item -> tuple(item[0], item[1], item[2] ?: []) }

        ANNOTATE_CNVS_WITH_HPO(joined_ch)

    emit:
        hpo_annotated = ANNOTATE_CNVS_WITH_HPO.out.hpo_annotated_tsv
}

/**
 * Cohort-level Phen2Gene subworkflow: generates per-patient gene weights from the HPO manifest
 * and collects them into ANNOTATE_COHORT_CNVS_WITH_HPO for carrier-matched cohort prioritisation.
 */
workflow PHEN2GENE_COHORT_PRIORITIZATION {
    take:
        manifest_ch   // path(manifest)
        cohort_tsv_ch // tuple(run_name, path(cohort_cnv_tsv))

    main:
        // Compute all patient weight files, collect them, and annotate the cohort table
        def kb_ch = Channel.value(params.get('p2g_kb', null) ? file(params.p2g_kb, checkIfExists: true) : [])
        PHEN2GENE_FROM_MANIFEST(manifest_ch, kb_ch)
        def weights_all = PHEN2GENE_FROM_MANIFEST.out.gene_weights.collect().ifEmpty([])
        ANNOTATE_COHORT_CNVS_WITH_HPO(cohort_tsv_ch, weights_all)

    emit:
        hpo_annotated = ANNOTATE_COHORT_CNVS_WITH_HPO.out.hpo_annotated_tsv
}
