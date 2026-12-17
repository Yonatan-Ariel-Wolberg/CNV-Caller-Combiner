#!/usr/bin/env python3
"""
run_phen2gene_wrapper.py
========================
Takes a two-column manifest (sample_id, hpo_terms) or single-sample CLI parameters
and produces patient-specific gene priority weights (0.0 - 1.0) using Phen2Gene
(Zhao et al., Nucleic Acids Res 2020), passing HPO terms via a temporary newline-delimited
file (`phen2gene -f <hpo_file> -out <dir>`) as required by the Phen2Gene CLI.

Outputs:
  <sample_id>.gene_weights.tsv
  Columns: Gene_name, Phen2Gene_Score, Rank, Matched_HPO_Terms, Scoring_Source
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import pandas as pd

# Allow only filename-safe sample identifiers starting with an alphanumeric character.
_SAFE_SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def _validate_sample_id(sample_id):
    """Validate sample_id to block path traversal, path separators, NUL bytes, and flag-like names."""
    if sample_id is None:
        raise ValueError("Invalid --sample-id: cannot be None.")
    sid = str(sample_id).strip()
    # Reject directory traversal tokens, separators, NUL bytes, and leading dashes.
    if (
        not sid
        or sid in (".", "..")
        or ".." in sid
        or "/" in sid
        or "\\" in sid
        or "\x00" in sid
        or not _SAFE_SAMPLE_ID_RE.fullmatch(sid)
    ):
        raise ValueError(
            f"Invalid --sample-id {sample_id!r}: must match [A-Za-z0-9][A-Za-z0-9._-]* without path traversal."
        )
    return sid


# Curated fallback neurodevelopmental HPO associations (used ONLY when phen2gene CLI is absent
# unless --strict-cli is set; tagged explicitly as Offline_Curated_Fallback_10_HPO).
CURATED_NEURO_GENES = {
    "HP:0001249": ["MECP2", "CDKL5", "FOXG1", "SHANK3", "SCN1A", "SYNGAP1", "DYRK1A", "ARID1B", "CHD8", "GRIN2B", "STXBP1", "KCNQ2", "ANKRD11", "MED13L"],
    "HP:0001252": ["SMN1", "DMD", "MTM1", "RYR1", "ACTA1", "COL6A1", "ATP1A2", "KIF1A", "POLR3A"],
    "HP:0000252": ["ASPM", "WDR62", "MCPH1", "CDK5RAP2", "CENPJ", "CEP152", "FOXG1", "DYRK1A", "KIF11"],
    "HP:0000256": ["PTEN", "AKT3", "PIK3CA", "CCND2", "NSD1", "NFIX", "EZH2", "MED12"],
    "HP:0001250": ["SCN1A", "SCN2A", "SCN8A", "KCNQ2", "KCNT1", "PCDH19", "GABRA1", "STXBP1", "SLC2A1"],
    "HP:0001263": ["FMR1", "TSC1", "TSC2", "SHANK3", "NRXN1", "NLGN3", "NLGN4X", "PTEN", "CHD8", "ADNP"],
    "HP:0001627": ["NKX2-5", "GATA4", "TBX5", "NOTCH1", "MYH6", "KMT2D", "PTPN11", "RAF1", "SOS1"],
    "HP:0000175": ["IRF6", "TP63", "MSX1", "TBX22", "FLNA", "CDH1", "COL2A1"],
    "HP:0001508": ["FGFR3", "COL1A1", "COL1A2", "COMP", "FLNB", "SOX9", "RUNX2"],
    "HP:0000729": ["CREBBP", "EP300", "EHMT1", "KMT2A", "KAT6A", "SETD5", "KANSL1"],
}

# Standardised column ordering shared by Phen2Gene CLI and offline fallback outputs.
OUTPUT_COLS = ["Gene_name", "Phen2Gene_Score", "Rank", "Matched_HPO_Terms", "Scoring_Source"]


def parse_args():
    """Parse CLI arguments for single-sample or manifest-driven Phen2Gene execution."""
    parser = argparse.ArgumentParser(description="Generate patient-specific Phen2Gene priority weights.")
    parser.add_argument("--manifest", help="Two-column manifest file (sample_id, hpo_terms).")
    parser.add_argument("--sample-id", help="Single sample ID.")
    parser.add_argument("--hpo-terms", help="Comma or semicolon separated HPO terms for single sample.")
    parser.add_argument("--output-dir", default="./phen2gene_weights", help="Directory to save gene weights.")
    parser.add_argument("--p2g-kb", default=None, help="Optional path to local Phen2Gene KnowledgeBase directory (-w / -kb).")
    parser.add_argument("--strict-cli", action="store_true", default=False,
                        help="Fail non-zero if phen2gene CLI is unavailable or exits non-zero (disables offline fallback).")
    return parser.parse_args()


def normalize_hpo_terms(hpo_str):
    """Split, uppercase, validate HP: prefix, and deduplicate HPO IDs preserving order."""
    if hpo_str is None:
        return []
    # Tokenise across all common clinical manifest delimiters (semicolon, comma, pipe, whitespace).
    raw_terms = [str(hpo_str)]
    for d in (";", ",", "|", " ", "\t"):
        raw_terms = [item for sub in (x.split(d) for x in raw_terms) for item in sub]
    # Keep only valid HP:-prefixed identifiers in first-seen order without duplicates.
    seen = set()
    clean = []
    for t in raw_terms:
        tok = t.strip().upper()
        if tok.startswith("HP:") and tok not in seen:
            seen.add(tok)
            clean.append(tok)
    return clean


def prioritize_genes_offline(hpo_list):
    """
    Offline curated-dictionary fallback covering 10 high-level developmental disorder HPO IDs.
    """
    gene_scores = {}
    gene_matched_hpos = {}

    # Count how many supplied neurodevelopmental HPO terms map to each curated gene.
    for term in hpo_list:
        clean_term = term.strip().upper()
        if not clean_term:
            continue
        matched_genes = CURATED_NEURO_GENES.get(clean_term, [])
        for gene in matched_genes:
            gene_scores[gene] = gene_scores.get(gene, 0.0) + 1.0
            gene_matched_hpos.setdefault(gene, []).append(clean_term)

    # Rescale overlap counts linearly into [0.40, 0.99] so downstream score thresholds remain calibrated.
    records = []
    if gene_scores:
        max_s = max(gene_scores.values())
        for gene, raw_score in gene_scores.items():
            norm_score = round(min(0.99, 0.40 + 0.59 * (raw_score / max_s)), 4)
            records.append({
                "Gene_name": gene,
                "Phen2Gene_Score": norm_score,
                "Matched_HPO_Terms": ";".join(gene_matched_hpos[gene]),
                "Scoring_Source": "Offline_Curated_Fallback_10_HPO",
            })

    # Return an empty schema-preserving DataFrame when no curated HPO terms matched.
    df = pd.DataFrame(records)
    if df.empty:
        df = pd.DataFrame(columns=OUTPUT_COLS)
    else:
        # Sort deterministically by score descending, then gene symbol ascending, and assign 1-based ranks.
        df = df.sort_values(by=["Phen2Gene_Score", "Gene_name"], ascending=[False, True]).reset_index(drop=True)
        df["Rank"] = df.index + 1
        df = df[OUTPUT_COLS]

    return df


def run_sample_p2g(sample_id, hpo_str, outdir, p2g_kb=None, strict_cli=False):
    """Generate Phen2Gene gene weights for one sample using the CLI or guarded offline fallback."""
    # Sanitise sample_id and verify resolved output paths stay strictly within outdir.
    sample_id = _validate_sample_id(sample_id)
    os.makedirs(outdir, exist_ok=True)
    real_outdir = os.path.realpath(outdir)
    out_tsv = os.path.join(outdir, f"{sample_id}.gene_weights.tsv")
    if os.path.commonpath([real_outdir, os.path.realpath(out_tsv)]) != real_outdir:
        raise ValueError(f"Invalid --sample-id {sample_id!r}: resolved path escapes output directory.")
    hpo_list = normalize_hpo_terms(hpo_str)

    # Emit an empty header-only TSV when a sample has no valid HPO terms so downstream merges succeed.
    if not hpo_list:
        print(f"[WARNING] No valid HPO terms for sample {sample_id}. Creating empty gene weights.")
        pd.DataFrame(columns=OUTPUT_COLS).to_csv(out_tsv, sep="\t", index=False)
        return out_tsv

    # Prefer phen2gene on PATH, falling back to container-installed phen2gene.py locations.
    p2g_bin = shutil.which("phen2gene")
    p2g_py = None
    if not p2g_bin:
        for cand in (
            "/opt/Phen2Gene/phen2gene.py",
            os.path.join(os.environ.get("PHEN2GENE_HOME", ""), "phen2gene.py") if os.environ.get("PHEN2GENE_HOME") else None,
        ):
            if cand and os.path.isfile(cand):
                p2g_py = cand
                break
    if p2g_bin or p2g_py:
        # Isolate per-sample Phen2Gene scratch files in a dedicated subdirectory within outdir.
        p2g_out_dir = os.path.join(outdir, f"{sample_id}_p2g")
        if os.path.commonpath([real_outdir, os.path.realpath(p2g_out_dir)]) != real_outdir:
            raise ValueError(f"Invalid --sample-id {sample_id!r}: resolved working dir escapes output directory.")
        os.makedirs(p2g_out_dir, exist_ok=True)
        # Phen2Gene `-f` expects a FILE containing one HPO ID per line, and `-out` specifies output dir.
        fd, hpo_file = tempfile.mkstemp(prefix=f"{sample_id}_hpo_", suffix=".txt", dir=p2g_out_dir)
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write("\n".join(hpo_list) + "\n")

            cmd = ([p2g_bin] if p2g_bin else [sys.executable, p2g_py]) + ["-f", hpo_file, "-out", p2g_out_dir]
            run_env = os.environ.copy()
            if p2g_kb:
                # Phen2Gene `-d` / `--database` sets the custom H2GKB path (NEVER `-w`, which selects weighting model).
                cmd.extend(["-d", p2g_kb])
                run_env["PHEN2GENE_KB"] = p2g_kb
                run_env["PHEN2GENE_LIB"] = p2g_kb

            # Execute Phen2Gene with a bounded timeout so hung runs never stall HPC batch slots.
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=180, env=run_env)
            if res.returncode != 0:
                msg = (
                    f"[ERROR] phen2gene CLI exited with code {res.returncode} for {sample_id}: "
                    f"{res.stderr.strip() or res.stdout.strip()}"
                )
                print(msg, file=sys.stderr)
                raise RuntimeError(msg)

            # Verify Phen2Gene wrote its expected output file and harmonise its columns to OUTPUT_COLS.
            p2g_output_file = os.path.join(p2g_out_dir, "output_file.associated_gene_list")
            if not os.path.exists(p2g_output_file):
                raise FileNotFoundError(f"Phen2Gene CLI succeeded but did not create {p2g_output_file}")

            p2g_df = pd.read_csv(p2g_output_file, sep="\t")
            rename_map = {"Rank": "Rank", "Gene": "Gene_name", "Score": "Phen2Gene_Score"}
            p2g_df = p2g_df.rename(columns=rename_map)
            p2g_df["Matched_HPO_Terms"] = ";".join(hpo_list)
            p2g_df["Scoring_Source"] = "Phen2Gene_CLI"
            cols = [c for c in OUTPUT_COLS if c in p2g_df.columns] + [c for c in p2g_df.columns if c not in OUTPUT_COLS]
            p2g_df[cols].to_csv(out_tsv, sep="\t", index=False)
            print(f"[SUCCESS] Ran Phen2Gene CLI for {sample_id} ({len(p2g_df)} genes ranked).")
            return out_tsv
        finally:
            # Always clean up the temporary HPO term list even if Phen2Gene fails.
            if os.path.exists(hpo_file):
                os.remove(hpo_file)

    # Refuse to silently degrade when --strict-cli enforces genuine Phen2Gene execution.
    if strict_cli:
        sys.exit("ERROR: phen2gene executable not found in PATH and --strict-cli is set.")

    # Fall back transparently to the 10-HPO curated dictionary when running offline without CLI.
    print(
        f"[WARNING] phen2gene CLI not found in PATH; falling back to 10-HPO curated dictionary for {sample_id}.",
        file=sys.stderr,
    )
    df_prioritized = prioritize_genes_offline(hpo_list)
    df_prioritized.to_csv(out_tsv, sep="\t", index=False)
    print(f"[INFO] Processed {sample_id} with offline fallback ({len(df_prioritized)} candidate genes). Saved to {out_tsv}")
    return out_tsv


def detect_manifest_columns(columns):
    """Identify the sample-ID and HPO-term columns in a manifest table by header name or position."""
    cols = list(columns)
    if len(cols) < 2:
        raise ValueError(f"Manifest must have at least 2 columns (sample_id, hpo_terms), got: {cols}")
    # Detect the HPO column first so sample-column matching never selects the same column twice.
    hpo_col = next((c for c in cols if any(k in c.lower() for k in ("hpo", "pheno", "term"))), cols[1])
    remaining = [c for c in cols if c != hpo_col]
    sample_col = next((c for c in remaining if any(k in c.lower() for k in ("sample", "patient", "iid", "id"))), remaining[0])
    return sample_col, hpo_col


def main():
    """Run Phen2Gene prioritisation for either a single CLI sample or a multi-sample manifest."""
    args = parse_args()

    # Single-sample mode takes precedence when both --sample-id and --hpo-terms are provided.
    if args.sample_id is not None and args.hpo_terms is not None:
        run_sample_p2g(args.sample_id, args.hpo_terms, args.output_dir, args.p2g_kb, strict_cli=args.strict_cli)
        return

    # Otherwise validate and stream the two-column sample-to-HPO manifest file.
    if not args.manifest or not os.path.exists(args.manifest):
        sys.exit("Error: Must specify either --manifest or both --sample-id and --hpo-terms.")

    sep = "\t" if args.manifest.endswith(".tsv") or ".tsv." in args.manifest else ","
    df_manifest = pd.read_csv(args.manifest, sep=sep)
    if df_manifest.empty:
        print(f"[WARNING] Manifest {args.manifest} has 0 rows.")
        return

    # Resolve manifest column headers and run Phen2Gene independently for each patient row.
    sample_col, hpo_col = detect_manifest_columns(df_manifest.columns)
    print(f"[INFO] Ingesting manifest {args.manifest} ({len(df_manifest)} samples). Columns: {sample_col}, {hpo_col}")
    for _, row in df_manifest.iterrows():
        sid = str(row[sample_col]).strip()
        hpos = "" if pd.isna(row[hpo_col]) else str(row[hpo_col]).strip()
        run_sample_p2g(sid, hpos, args.output_dir, args.p2g_kb, strict_cli=args.strict_cli)

    print("[SUCCESS] Finished Phen2Gene manifest execution.")


if __name__ == "__main__":
    main()
