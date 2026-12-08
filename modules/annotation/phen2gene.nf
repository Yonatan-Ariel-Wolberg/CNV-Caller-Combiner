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
process PHEN2GENE_FROM_MANIFEST {
    tag "cohort_manifest"
    label 'pysam'
    publishDir "${params.outdir}/phen2gene/weights", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path hpo_manifest
    path p2g_kb_dir

    output:
    path "weights/*.gene_weights.tsv", emit: gene_weights, optional: true

    script:
    def kb_arg = p2g_kb_dir ? "--p2g-kb \"${p2g_kb_dir}\"" : ""
    """
    python3 "${projectDir}/bin/run_phen2gene_wrapper.py" \\
        --manifest "${hpo_manifest}" \\
        --output-dir weights \\
        ${kb_arg}
    """
}

// Process 2: Annotate CNV candidates with patient-specific HPO gene match scores
process ANNOTATE_CNVS_WITH_HPO {
    tag "${sample_id}"
    label 'pysam'
    publishDir "${params.outdir}/phen2gene/annotated", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(cnv_tsv), path(gene_weights_tsv)

    output:
    tuple val(sample_id), path("${sample_id}.hpo_annotated.tsv"), emit: hpo_annotated_tsv

    script:
    """
    python3 - "${cnv_tsv}" "${gene_weights_tsv}" "${sample_id}.hpo_annotated.tsv" << 'EOF'
import math
import os
import sys
import pandas as pd
import numpy as np

cnv_file, weights_file, out_file = sys.argv[1], sys.argv[2], sys.argv[3]

sep = "\\t" if cnv_file.endswith(".tsv") or ".tsv." in cnv_file else ","
df_cnv = pd.read_csv(cnv_file, sep=sep, low_memory=False)

if df_cnv.empty:
    df_cnv["Phen2Gene_Score"] = []
    df_cnv["Phen2Gene_Rank"] = []
    df_cnv["Matched_HPO_Terms"] = []
    df_cnv["Scoring_Source"] = []
    df_cnv.to_csv(out_file, sep="\\t", index=False)
    sys.exit(0)

df_w = pd.DataFrame()
if weights_file and os.path.exists(weights_file) and os.path.getsize(weights_file) > 0:
    with open(weights_file, encoding="utf-8") as fh:
        if fh.read().strip():
            df_w = pd.read_csv(weights_file, sep="\\t")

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

gene_col = next((c for c in ["Gene_name", "OVERLAPPED_GENES", "gene", "GENE", "SYMBOL"] if c in df_cnv.columns), None)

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

df_cnv["Phen2Gene_Score"] = p2g_scores
df_cnv["Phen2Gene_Rank"] = p2g_ranks
df_cnv["Matched_HPO_Terms"] = p2g_hpos
df_cnv["Scoring_Source"] = p2g_sources
df_cnv.to_csv(out_file, sep="\\t", index=False)
print(f"Annotated {len(df_cnv)} CNVs with Phen2Gene scores.")
EOF
    """
}

workflow PHEN2GENE_PRIORITIZATION {
    take:
        manifest_ch // path(manifest)
        cnv_tsv_ch  // tuple(sample_id, path(cnv_tsv))

    main:
        def kb_ch = Channel.value(params.get('p2g_kb', null) ? file(params.p2g_kb, checkIfExists: true) : [])
        PHEN2GENE_FROM_MANIFEST(manifest_ch, kb_ch)

        weights_by_sample = PHEN2GENE_FROM_MANIFEST.out.gene_weights
            .flatten()
            .map { file -> tuple(file.name.replace('.gene_weights.tsv', ''), file) }

        joined_ch = cnv_tsv_ch
            .join(weights_by_sample, remainder: true)
            .filter { item -> item[1] != null }
            .map { item -> tuple(item[0], item[1], item[2] ?: []) }

        ANNOTATE_CNVS_WITH_HPO(joined_ch)

    emit:
        hpo_annotated = ANNOTATE_CNVS_WITH_HPO.out.hpo_annotated_tsv
}
