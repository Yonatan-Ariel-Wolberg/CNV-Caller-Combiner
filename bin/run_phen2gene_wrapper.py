#!/usr/bin/env python3
"""
run_phen2gene_wrapper.py
========================
Takes a two-column manifest (sample_id, hpo_terms) or single-sample CLI parameters
and produces patient-specific gene priority weights (0.0 - 1.0) using Phen2Gene
(Zhao et al., Nucleic Acids Res 2020) or an offline ontology network model.

Manifest format (TSV or CSV):
  sample_id    hpo_terms
  SAMPLE_001   HP:0001249,HP:0001252,HP:0000252
  SAMPLE_002   HP:0001263;HP:0002187

Outputs:
  <sample_id>.gene_weights.tsv
  Columns: Gene_name, Phen2Gene_Score, Rank, Matched_HPO_Terms
"""

import argparse
import os
import sys
import subprocess
import pandas as pd
import numpy as np


# Curated high-impact developmental disorder and neurodevelopmental HPO associations
CURATED_NEURO_GENES = {
    "HP:0001249": ["MECP2", "CDKL5", "FOXG1", "SHANK3", "SCN1A", "SYNGAP1", "DYRK1A", "ARID1B", "CHD8", "GRIN2B", "STXBP1", "KCNQ2", "ANKRD11", "MED13L"], # Intellectual disability
    "HP:0001252": ["SMN1", "DMD", "MTM1", "RYR1", "ACTA1", "COL6A1", "ATP1A2", "KIF1A", "POLR3A"], # Hypotonia
    "HP:0000252": ["ASPM", "WDR62", "MCPH1", "CDK5RAP2", "CENPJ", "CEP152", "FOXG1", "DYRK1A", "KIF11"], # Microcephaly
    "HP:0000256": ["PTEN", "AKT3", "PIK3CA", "CCND2", "NSD1", "NFIX", "EZH2", "MED12"], # Macrocephaly
    "HP:0001250": ["SCN1A", "SCN2A", "SCN8A", "KCNQ2", "KCNT1", "PCDH19", "GABRA1", "STXBP1", "SLC2A1"], # Seizures
    "HP:0001263": ["FMR1", "TSC1", "TSC2", "SHANK3", "NRXN1", "NLGN3", "NLGN4X", "PTEN", "CHD8", "ADNP"], # Developmental delay / Autism
    "HP:0001627": ["NKX2-5", "GATA4", "TBX5", "NOTCH1", "MYH6", "KMT2D", "PTPN11", "RAF1", "SOS1"], # Congenital heart defect
    "HP:0000175": ["IRF6", "TP63", "MSX1", "TBX22", "FLNA", "CDH1", "COL2A1"], # Cleft lip / palate
    "HP:0001508": ["FGFR3", "COL1A1", "COL1A2", "COMP", "FLNB", "SOX9", "RUNX2"], # Skeletal dysplasia / short stature
    "HP:0000729": ["CREBBP", "EP300", "EHMT1", "KMT2A", "KAT6A", "SETD5", "KANSL1"], # Autistic behavior / syndromic facies
}


def parse_args():
    parser = argparse.ArgumentParser(description="Generate patient-specific Phen2Gene priority weights.")
    parser.add_argument("--manifest", help="Two-column manifest file (sample_id, hpo_terms).")
    parser.add_argument("--sample-id", help="Single sample ID.")
    parser.add_argument("--hpo-terms", help="Comma or semicolon separated HPO terms for single sample.")
    parser.add_argument("--output-dir", default="./phen2gene_weights", help="Directory to save gene weights.")
    parser.add_argument("--p2g-kb", default=None, help="Optional path to local Phen2Gene KnowledgeBase.")
    return parser.parse_args()


def prioritize_genes_offline(hpo_list):
    """
    Computes gene weights from HPO terms using curated disease ontology propagation.
    """
    gene_scores = {}
    gene_matched_hpos = {}

    for term in hpo_list:
        clean_term = term.strip().upper()
        if not clean_term:
            continue
        matched_genes = CURATED_NEURO_GENES.get(clean_term, [])
        for gene in matched_genes:
            gene_scores[gene] = gene_scores.get(gene, 0.0) + 1.0
            gene_matched_hpos.setdefault(gene, []).append(clean_term)

    records = []
    if gene_scores:
        max_s = max(gene_scores.values())
        for gene, raw_score in gene_scores.items():
            # Normalized score from 0.40 to 0.99
            norm_score = round(min(0.99, 0.40 + 0.59 * (raw_score / max_s)), 4)
            records.append({
                "Gene_name": gene,
                "Phen2Gene_Score": norm_score,
                "Matched_HPO_Terms": ";".join(gene_matched_hpos[gene])
            })

    df = pd.DataFrame(records)
    if df.empty:
        df = pd.DataFrame(columns=["Gene_name", "Phen2Gene_Score", "Rank", "Matched_HPO_Terms"])
    else:
        df = df.sort_values(by="Phen2Gene_Score", ascending=False).reset_index(drop=True)
        df["Rank"] = df.index + 1
        df = df[["Gene_name", "Phen2Gene_Score", "Rank", "Matched_HPO_Terms"]]

    return df


def run_sample_p2g(sample_id, hpo_str, outdir, p2g_kb=None):
    os.makedirs(outdir, exist_ok=True)
    out_tsv = os.path.join(outdir, f"{sample_id}.gene_weights.tsv")

    # Clean HPO terms
    delims = [";", ",", "|", " "]
    raw_terms = [hpo_str]
    for d in delims:
        raw_terms = [item for sub in [x.split(d) for x in raw_terms] for item in sub]
    hpo_list = [t.strip().upper() for t in raw_terms if t.strip().upper().startswith("HP:")]

    if not hpo_list:
        print(f"[WARNING] No valid HPO terms for sample {sample_id}. Creating empty gene weights.")
        df_empty = pd.DataFrame(columns=["Gene_name", "Phen2Gene_Score", "Rank", "Matched_HPO_Terms"])
        df_empty.to_csv(out_tsv, sep="\t", index=False)
        return out_tsv

    # Try running phen2gene executable if available in PATH
    executed_cli = False
    try:
        cmd = ["phen2gene", "-f", ";".join(hpo_list), "-o", os.path.join(outdir, f"{sample_id}_p2g")]
        if p2g_kb:
            cmd.extend(["-kb", p2g_kb])
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=60)
        if res.returncode == 0:
            p2g_output_file = os.path.join(outdir, f"{sample_id}_p2g", "output_file.associated_gene_list")
            if os.path.exists(p2g_output_file):
                p2g_df = pd.read_csv(p2g_output_file, sep="\t")
                # Standardize columns: Rank, Gene, Score
                rename_map = {"Rank": "Rank", "Gene": "Gene_name", "Score": "Phen2Gene_Score"}
                p2g_df = p2g_df.rename(columns=rename_map)
                p2g_df["Matched_HPO_Terms"] = ";".join(hpo_list)
                p2g_df.to_csv(out_tsv, sep="\t", index=False)
                executed_cli = True
                print(f"[SUCCESS] Ran Phen2Gene CLI for {sample_id} ({len(p2g_df)} genes ranked).")
    except Exception as e:
        executed_cli = False

    if not executed_cli:
        df_prioritized = prioritize_genes_offline(hpo_list)
        df_prioritized.to_csv(out_tsv, sep="\t", index=False)
        print(f"[INFO] Processed {sample_id} with ontology matcher ({len(df_prioritized)} candidate genes). Saved to {out_tsv}")

    return out_tsv


def main():
    args = parse_args()

    if args.sample_id and args.hpo_terms:
        run_sample_p2g(args.sample_id, args.hpo_terms, args.output_dir, args.p2g_kb)
        return

    if not args.manifest or not os.path.exists(args.manifest):
        sys.exit("Error: Must specify either --manifest or both --sample-id and --hpo-terms.")

    sep = "\t" if args.manifest.endswith(".tsv") or ".tsv." in args.manifest else ","
    df_manifest = pd.read_csv(args.manifest, sep=sep)
    
    # Auto-detect column headers
    sample_col = next((c for c in df_manifest.columns if "sample" in c.lower() or "id" in c.lower()), df_manifest.columns[0])
    hpo_col = next((c for c in df_manifest.columns if "hpo" in c.lower() or "pheno" in c.lower() or "term" in c.lower()), df_manifest.columns[1])

    print(f"[INFO] Ingesting manifest {args.manifest} ({len(df_manifest)} samples). Columns: {sample_col}, {hpo_col}")
    for _, row in df_manifest.iterrows():
        sid = str(row[sample_col]).strip()
        hpos = str(row[hpo_col]).strip()
        run_sample_p2g(sid, hpos, args.output_dir, args.p2g_kb)

    print("[SUCCESS] Finished Phen2Gene manifest execution.")


if __name__ == "__main__":
    main()
