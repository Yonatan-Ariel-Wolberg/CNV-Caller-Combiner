#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: annotsv.nf (AnnotSV Clinical CNV Annotation & ACMG/ClinGen 5-Tier Stratification)
 * =================================================================================================
 * Purpose:
 *   Mandatory variant annotation engine for CNV-Caller-Combiner (local callers, consensus
 *   multi-caller runs, diagnostic, and standalone --workflow annotate). Illumina Nirvana is
 *   strictly reserved for Illumina DRAGEN Germline Enrichment (modules/callers/modules-icav2-dragen.nf)
 *   and never replaces AnnotSV inside CNV-Caller-Combiner.
 *
 *   Automates Part 2, Phase 6, Stage 14 clinical CNV annotation and 5-tier ACMG/ClinGen
 *   stratification (Riggs et al., 2020) using AnnotSV v3.5.10:
 *     1. DOWNLOAD_ANNOTSV_DB  : Downloads, tar/gzip-integrity verifies (plus optional SHA-256),
 *                               and caches AnnotSV human annotation databases into
 *                               params.annotsv_cache_dir (or ${projectDir}/annotsv_db).
 *     2. RUN_ANNOTSV          : Annotates cohort rare CNVs against RefSeq, Ensembl, ClinVar,
 *                               ClinGen HI/TS, OMIM, DGV, Decipher, and gnomAD-SV without
 *                               masking failures.
 *     3. ADD_ACMG_ANNOTATIONS : Merges AnnotSV ACMG classes, ranking scores, and overlapped genes
 *                               into tabular cohort CSV reports (${params.cohort_prefix}_Rare_CNVs*.csv).
 *     4. STRATIFY_VCF_BY_ACMG : Stamps INFO/ACMG_CLASS tags onto the cohort VCF with SVTYPE-keyed
 *                               joins and splits calls into advisory diagnostic tiers (Classes 1-5, NA).
 *
 * Usage:
 *   Included by main.nf and modules/workflows/workflows.nf.
 *   Note: Stage 15 ClassifyCNV rubric cross-validation is decoupled in modules/annotation/classifycnv.nf.
 * Author/Context: CNV-Caller-Combiner Nextflow DSL2 Pipeline (Part 2, Phase 6, Stage 14)
 * =================================================================================================
 */

// -----------------------------------------------------------------------------
// Stage 14a: Automated AnnotSV human annotation database download & verification
// -----------------------------------------------------------------------------
/**
 * Downloads, verifies (gzip/tar integrity plus optional SHA-256), and installs the AnnotSV
 * human annotation database into `AnnotSV_annotations` (cached in `params.annotsv_cache_dir`).
 * Prefers any pre-downloaded local archive before falling back to parallel HTTP download.
 * Emits: `db_dir` (`AnnotSV_annotations`).
 */
process DOWNLOAD_ANNOTSV_DB {
    label 'annotsv'
    publishDir { params.get('annotsv_cache_dir', '') ?: "${projectDir}/annotsv_db" }, mode: params.get('publish_dir_mode', 'copy')

    output:
    path "AnnotSV_annotations", emit: db_dir

    script:
    // Normalise AnnotSV version tag and derive the major.minor archive suffix (e.g. 3.5)
    def version_tag = params.annotsv_version.startsWith('v') ? params.annotsv_version : "v${params.annotsv_version}"
    def version_clean = params.annotsv_version.replaceAll(/^v/, '')
    def parts = version_clean.split('\\.')
    def major_minor = parts.size() >= 2 ? "${parts[0]}.${parts[1]}" : version_clean
    // Resolve optional checksum, repository URL, annotations mirror URL, and local archive path
    def sha_arg = params.get('annotsv_archive_sha256', '') ? "--sha256 \"${params.annotsv_archive_sha256}\"" : ""
    def repo_url = params.get('annotsv_repo_url', null) ?: 'https://github.com/lgmgeo/AnnotSV.git'
    def annot_base_url = (params.get('annotsv_annotations_base_url', null) ?: 'https://cstb-icube.fr/~geoffroy/Annotations').toString().replaceAll(/\/+$/, '')
    def local_archive = params.get('annotsv_archive_path', null) ?: ''
    """
    set -euo pipefail
    # Shallow-clone the exact pinned AnnotSV release tag to access its Makefile installer
    git clone --branch ${version_tag} --depth 1 "${repo_url}" AnnotSV
    cd AnnotSV

    # Use explicit pre-downloaded archive path if configured, else repo fallback, else parallel download
    if [ -n "${local_archive}" ] && [ -f "${local_archive}" ]; then
        echo "Using configured pre-downloaded archive: ${local_archive}"
        cp "${local_archive}" "Annotations_Human_${major_minor}.tar.gz"
    elif [ -f "${projectDir}/Annotations_Human_${major_minor}.tar.gz" ]; then
        echo "Using pre-downloaded file from ${projectDir}/Annotations_Human_${major_minor}.tar.gz"
        cp "${projectDir}/Annotations_Human_${major_minor}.tar.gz" .
    else
        echo "Downloading database in parallel from ${annot_base_url}..."
        python3 "${projectDir}/bin/parallel_download.py" \\
            "${annot_base_url}/Annotations_Human_${major_minor}.tar.gz" \\
            "Annotations_Human_${major_minor}.tar.gz" \\
            16 ${sha_arg}
    fi

    # Archive integrity verification
    echo "Verifying archive integrity..."
    if ! tar -tzf "Annotations_Human_${major_minor}.tar.gz" > /dev/null; then
        echo "Error: Downloaded AnnotSV annotations archive is corrupted." >&2
        exit 1
    fi
    echo "Archive integrity verified."

    # Duplicate the archive under the full patch version name if the Makefile expects patch-level naming
    if [ "Annotations_Human_${major_minor}.tar.gz" != "Annotations_Human_${version_clean}.tar.gz" ]; then
        cp "Annotations_Human_${major_minor}.tar.gz" "Annotations_Human_${version_clean}.tar.gz"
    fi

    # Install AnnotSV binaries and unpack human annotations into the output directory, then tidy source tree
    make PREFIX="\$(readlink -f "\$(pwd)/../AnnotSV_annotations")" install
    make PREFIX="\$(readlink -f "\$(pwd)/../AnnotSV_annotations")" install-human-annotation
    cd ..
    rm -rf AnnotSV
    """
}

// -----------------------------------------------------------------------------
// Stage 14b: Run AnnotSV v3.5.10 on rare cohort VCF
// -----------------------------------------------------------------------------
/**
 * Annotates rare cohort CNVs with AnnotSV (RefSeq, Ensembl, ClinVar, ClinGen HI/TS, OMIM,
 * DGV, DECIPHER, gnomAD-SV, and optional Exomiser HPO terms). Converts wide multi-sample VCFs
 * into compact 5-column 0-based BED to avoid bedtools 512-byte sniff-buffer errors, stages
 * intermediate I/O on node-local scratch, and exits 104 on transient storage I/O failures so
 * Nextflow retries cleanly.
 * Emits: `annotated_tsv` tuple `(run_name, cohort_rare.annotated.tsv)`.
 */
process RUN_ANNOTSV {
    tag "${run_name}"
    publishDir { (params.get('skip_cohort_merge', false) && run_name && run_name.toString() != 'full_cohort') ? "${params.outdir}/consensus_cohort/${run_name}" : "${params.outdir}/consensus_cohort" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Run label with rare cohort VCF plus the staged AnnotSV annotations directory
    tuple val(run_name), path(rare_vcf)
    path db_dir

    output:
    tuple val(run_name), path('cohort_rare.annotated.tsv'), emit: annotated_tsv

    script:
    // Resolve reference build (default GRCh38) and optional HPO term string or file path
    def genome_build = params.get('genome_build', params.get('build', 'GRCh38'))
    def raw_hpo = (params.get('annotsv_hpo', null) ?: '').toString().trim()
    """
    #!/bin/bash
    set -euo pipefail

    # Optional native AnnotSV Exomiser HPO prioritisation (-hpo HP:0001263,HP:0001249)
    # Sanitised strictly to canonical HP:NNNNNNN tokens (accepts direct string or path to HPO file).
    ANNOTSV_HPO_ARGS=()
    RAW_HPO='${raw_hpo.replace("'", "")}'
    if [ -n "\${RAW_HPO}" ]; then
        HPO_CSV="\$(python3 - "\${RAW_HPO}" << 'HPOEOF'
import os, re, sys
raw = sys.argv[1].strip()
# Read from file if the parameter points to an existing HPO text file
if os.path.isfile(raw):
    with open(raw, encoding="utf-8", errors="replace") as fh:
        raw = fh.read()
# Deduplicate canonical HP:NNNNNNN identifiers while preserving input order
tokens = []
seen = set()
for m in re.findall(r"HP:[0-9]{7}", raw.upper()):
    if m not in seen:
        seen.add(m)
        tokens.append(m)
print(",".join(tokens))
HPOEOF
)"
        if [ -n "\${HPO_CSV}" ]; then
            echo "[RUN_ANNOTSV] Enabling native AnnotSV/Exomiser HPO prioritisation: \${HPO_CSV}" >&2
            ANNOTSV_HPO_ARGS=(-hpo "\${HPO_CSV}")
        else
            echo "[RUN_ANNOTSV] WARNING: annotsv_hpo supplied but contained no valid HP:NNNNNNN tokens; skipping -hpo." >&2
        fi
    fi

    # Count non-header variant records in input VCF (supports both .vcf and .vcf.gz)
    if [[ "${rare_vcf}" == *.gz ]]; then
        n_variants=\$(gzip -dc "${rare_vcf}" | grep -vc '^#' || true)
    else
        n_variants=\$(grep -vc '^#' "${rare_vcf}" || true)
    fi

    # Short-circuit empty rare VCFs with a valid header-only TSV so downstream joins stay intact
    if [ "\${n_variants}" -eq 0 ]; then
        echo "[RUN_ANNOTSV] Input VCF contains 0 variants; emitting header-only cohort_rare.annotated.tsv." >&2
        printf "Annotation_mode\\tSV_chrom\\tSV_start\\tSV_end\\tSV_type\\tACMG_class\\tAnnotSV_ranking_score\\tAnnotSV_ranking_criteria\\tGene_name\\n" > cohort_rare.annotated.tsv
        exit 0
    fi

    # Resolve AnnotSV annotations directory cleanly without double-nesting share/AnnotSV
    DB_RESOLVED="\$(readlink -f "${db_dir}")"
    ANNOT_DIR=""
    if [ -d "\${DB_RESOLVED}/share/AnnotSV/Annotations_Human" ]; then
        ANNOT_DIR="\${DB_RESOLVED}/share/AnnotSV"
    elif [ -d "\${DB_RESOLVED}/Annotations_Human" ]; then
        ANNOT_DIR="\${DB_RESOLVED}"
    elif [ "\$(basename "\${DB_RESOLVED}")" = "Annotations_Human" ]; then
        ANNOT_DIR="\$(dirname "\${DB_RESOLVED}")"
    elif [ -d "/usr/local/share/AnnotSV/Annotations_Human" ]; then
        ANNOT_DIR="/usr/local/share/AnnotSV"
    else
        echo "ERROR: Could not locate Annotations_Human directory under staged db_dir (\${DB_RESOLVED}) or /usr/local/share/AnnotSV." >&2
        exit 1
    fi

    # Convert cohort VCF into a compact 5-column 0-based BED (chrom, POS-1, END, SVTYPE, Samples_ID)
    # so every line stays strictly <200 bytes regardless of cohort size (20..5,000+ samples).
    # This avoids a bedtools v2.31.1 FileRecordTypeChecker 512-byte sniff-buffer bug triggered when
    # AnnotSV copies wide multi-sample VCF FORMAT columns into its intermediate formatted BED,
    # while AnnotSV restores exact 1-based SV_start = (POS - 1) + 1 = VCF POS for downstream joins.
    python3 - "${rare_vcf}" "annotsv_input.bed" << 'PYEOF'
import gzip
import re
import sys

vcf_path, bed_out = sys.argv[1], sys.argv[2]
opener = gzip.open if vcf_path.endswith(".gz") else open
n_written = 0

with opener(vcf_path, "rt", encoding="utf-8", errors="replace") as fin, open(bed_out, "w", encoding="utf-8") as fout:
    samples = []
    for line in fin:
        if line.startswith("#CHROM"):
            samples = line.rstrip("\\r\\n").split("\\t")[9:]
            continue
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\\r\\n").split("\\t")
        if len(cols) < 8:
            continue
        chrom = cols[0].strip()
        try:
            pos1 = int(cols[1])
        except ValueError:
            continue
        # Resolve END from INFO/END, falling back to INFO/SVLEN or REF length
        info = cols[7]
        m_end = re.search(r"(?:^|;)END=(\\d+)", info)
        if m_end:
            end = int(m_end.group(1))
        else:
            m_len = re.search(r"(?:^|;)SVLEN=(-?\\d+)", info)
            end = pos1 + abs(int(m_len.group(1))) if m_len else pos1 + max(1, len(cols[3]))
        m_svt = re.search(r"(?:^|;)SVTYPE=([^;]+)", info)
        svt = m_svt.group(1).strip() if m_svt else cols[4].strip("<>")
        if svt in ("", "."):
            svt = "CNV"
        # Collect carrier sample IDs and truncate long lists after 10 names to keep lines compact
        carriers = []
        if len(cols) > 9 and samples:
            for sname, sfield in zip(samples, cols[9:]):
                gt = sfield.split(":", 1)[0]
                if any(a not in (".", "0", "") for a in re.split(r"[/|]", gt)):
                    carriers.append(sname)
        if len(carriers) > 10:
            sid = ",".join(carriers[:10]) + f",+{len(carriers) - 10}more"
        elif carriers:
            sid = ",".join(carriers)
        else:
            sid = "."
        start0 = max(0, pos1 - 1)
        if end > start0:
            fout.write(f"{chrom}\\t{start0}\\t{end}\\t{svt}\\t{sid}\\n")
            n_written += 1

sys.stderr.write(f"[RUN_ANNOTSV] Prepared compact 5-col BED with {n_written} SV records from {vcf_path}\\n")
PYEOF

    # Guard against VCFs where no intervals produced valid start < end coordinates
    if [ ! -s annotsv_input.bed ]; then
        echo "[RUN_ANNOTSV] Converted BED contains 0 valid intervals; emitting header-only cohort_rare.annotated.tsv." >&2
        printf "Annotation_mode\\tSV_chrom\\tSV_start\\tSV_end\\tSV_type\\tACMG_class\\tAnnotSV_ranking_score\\tAnnotSV_ranking_criteria\\tGene_name\\n" > cohort_rare.annotated.tsv
        exit 0
    fi

    # Stage AnnotSV intermediate I/O on node-local scratch (TMPDIR or /tmp) to eliminate
    # BeeGFS/NFS metadata thrashing and transient ECOMM ('communication error on send') crashes.
    ANNOTSV_SCRATCH_BASE="."
    if [ -n "\${TMPDIR:-}" ] && [ -d "\${TMPDIR}" ] && [ -w "\${TMPDIR}" ]; then
        ANNOTSV_SCRATCH_BASE="\${TMPDIR}"
    elif [ -d "/tmp" ] && [ -w "/tmp" ]; then
        ANNOTSV_SCRATCH_BASE="/tmp"
    fi
    ANNOTSV_TMP="\$(mktemp -d "\${ANNOTSV_SCRATCH_BASE}/annotsv_XXXXXX")"
    cleanup_annotsv_tmp() {
        if [ -n "\${ANNOTSV_TMP:-}" ] && [ "\${ANNOTSV_TMP}" != "." ] && [ -d "\${ANNOTSV_TMP}" ]; then
            rm -rf "\${ANNOTSV_TMP}"
        fi
    }
    trap cleanup_annotsv_tmp EXIT

    cp annotsv_input.bed "\${ANNOTSV_TMP}/annotsv_input.bed"

    # Run AnnotSV without masking failures (no '|| true'); classify transient storage ECOMM/EIO
    # as exit 104 so Nextflow automatically retries on a fresh compute node.
    set +e
    TMPDIR="\${ANNOTSV_TMP}" AnnotSV \\
        -SVinputFile "\${ANNOTSV_TMP}/annotsv_input.bed" \\
        -svtBEDcol 4 \\
        -samplesidBEDcol 5 \\
        -annotationsDir "\${ANNOT_DIR}" \\
        -outputDir "\${ANNOTSV_TMP}" \\
        -outputFile cohort_rare.annotated \\
        -genomeBuild "${genome_build}" \\
        \${ANNOTSV_HPO_ARGS[@]+"\"\${ANNOTSV_HPO_ARGS[@]}\""} \\
        -overwrite 1 2> "\${ANNOTSV_TMP}/annotsv.stderr.log"
    annotsv_rc=\$?
    set -e
    if [ -s "\${ANNOTSV_TMP}/annotsv.stderr.log" ]; then
        cat "\${ANNOTSV_TMP}/annotsv.stderr.log" >&2
    fi
    if [ "\${annotsv_rc}" -ne 0 ]; then
        if grep -qiE "communication error on send|input/output error|stale file handle|transport endpoint is not connected|resource temporarily unavailable" "\${ANNOTSV_TMP}/annotsv.stderr.log"; then
            echo "[RUN_ANNOTSV] Transient distributed-storage I/O failure detected; exiting 104 for Nextflow retry." >&2
            exit 104
        fi
        exit "\${annotsv_rc}"
    fi

    # Verify AnnotSV wrote at least a header plus one annotated row, then stage out atomically
    if [ ! -s "\${ANNOTSV_TMP}/cohort_rare.annotated.tsv" ] || [ "\$(wc -l < "\${ANNOTSV_TMP}/cohort_rare.annotated.tsv")" -lt 2 ]; then
        echo "ERROR: AnnotSV produced empty or missing cohort_rare.annotated.tsv for \${n_variants} input variants." >&2
        exit 1
    fi
    cp "\${ANNOTSV_TMP}/cohort_rare.annotated.tsv" cohort_rare.annotated.tsv.tmp
    mv -f cohort_rare.annotated.tsv.tmp cohort_rare.annotated.tsv
    """
}

// -----------------------------------------------------------------------------
// Stage 14c-pre: Filter pre-CatBoost Rare_CNVs.csv to variants surviving CatBoost VCF (Pathway A; D3-06)
// -----------------------------------------------------------------------------
/**
 * Synchronises the cohort rare-CNV CSV table against the post-CatBoost validated VCF so
 * downstream ACMG CSV reports contain strictly variants (and carrier genotypes) retained in
 * the final validated VCF.
 * Emits: `synced_csv` tuple `(run_name, cohort_rare_synced.csv)`.
 */
process SYNC_RARE_CSV_WITH_VCF {
    tag "${run_name}"
    label 'pysam'

    input:
    // Run label with pre-CatBoost rare CSV and post-CatBoost validated cohort VCF
    tuple val(run_name), path(rare_cnvs_csv), path(validated_vcf)

    output:
    tuple val(run_name), path('cohort_rare_synced.csv'), emit: synced_csv

    script:
    """
    # Retain only CSV rows matching an exact (chrom, pos, end, svtype[, sample]) key in the validated VCF
    python3 - "${rare_cnvs_csv}" "${validated_vcf}" "cohort_rare_synced.csv" <<'EOF'
import sys
import pandas as pd
import pysam

csv_in, vcf_in, csv_out = sys.argv[1], sys.argv[2], sys.argv[3]
df = pd.read_csv(csv_in, keep_default_na=False)
# Pass empty tables straight through without failing
if df.empty:
    df.to_csv(csv_out, index=False)
    sys.exit(0)

def std_chr(c):
    # Strip optional 'chr' prefix and upper-case sex/mitochondrial contig names
    s = str(c).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return s.upper() if s.upper() in ("X", "Y", "M", "MT") else s

def norm_sv(v):
    # Canonicalise DEL/LOSS and DUP/GAIN labels for exact SVTYPE matching
    s = str(v or "").strip().upper().replace("<", "").replace(">", "")
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s or "CNV"

# Index surviving loci and per-carrier calls from the validated VCF
keep_sample_keys = set()
keep_locus_keys = set()
vcf_samples = set()
with pysam.VariantFile(vcf_in) as vf:
    samples = list(vf.header.samples)
    vcf_samples = {str(s) for s in samples}
    for rec in vf:
        chrom = std_chr(rec.chrom)
        pos = int(rec.pos)
        end = int(rec.stop)
        svt = norm_sv(rec.info.get("SVTYPE") or (rec.alts[0] if rec.alts else "CNV"))
        keep_locus_keys.add((chrom, pos, end, svt))
        for s in samples:
            call = rec.samples[s]
            gt = call.get("GT")
            is_alt = bool(gt) and any(a is not None and a > 0 for a in gt)
            ty = call.get("TY")
            is_ty = (not gt or all(a is None for a in gt)) and ty is not None and str(ty) not in ("NaN", ".", "", "0/0", "0")
            if is_alt or is_ty:
                keep_sample_keys.add((chrom, pos, end, svt, str(s)))

# Filter the CSV by sample-aware keys when SAMPLE is present, else by locus-level keys
has_sample_col = "SAMPLE" in df.columns
mask = []
for _, row in df.iterrows():
    c = std_chr(row.get("CHROM", ""))
    p = int(float(row.get("POS", 0)))
    e = int(float(row.get("END", 0)))
    t = norm_sv(row.get("SVTYPE", "CNV"))
    s = str(row.get("SAMPLE", "")) if has_sample_col else ""
    if has_sample_col and vcf_samples:
        if s not in vcf_samples:
            mask.append(False)
        elif keep_sample_keys:
            mask.append((c, p, e, t, s) in keep_sample_keys)
        else:
            mask.append((c, p, e, t) in keep_locus_keys)
    else:
        mask.append((c, p, e, t) in keep_locus_keys)

df.loc[mask].to_csv(csv_out, index=False)
EOF
    """
}

// -----------------------------------------------------------------------------
// Stage 14c: Merge AnnotSV ACMG tiers & genes into cohort rare CSV deliverables
// -----------------------------------------------------------------------------
/**
 * Joins AnnotSV ACMG classes, ranking scores, criteria, and overlapped gene lists onto the
 * rare-CNV cohort CSV report and emits both the master CSV and per-ACMG-tier split CSVs.
 * Emits: `rare_cnvs_annotated` and `score_separated_csvs`.
 */
process ADD_ACMG_ANNOTATIONS {
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_acmg_reports", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Run label, rare-CNV CSV table, and AnnotSV annotated TSV
    tuple val(run_name), path(rare_cnvs_csv), path(annotated_tsv)

    output:
    tuple val(run_name), path("${params.get('cohort_prefix', 'Cohort')}_Rare_CNVs.csv"), emit: rare_cnvs_annotated
    tuple val(run_name), path("${params.get('cohort_prefix', 'Cohort')}_Rare_CNVs_*.csv"), emit: score_separated_csvs

    script:
    // Use configured cohort prefix for final deliverable filenames
    def prefix = params.get('cohort_prefix', 'Cohort')
    """
    # Merge AnnotSV full-mode annotations into the cohort CSV and split by ACMG class
    python3 "${projectDir}/bin/add-acmg-annotations.py" \\
        --input-csv "${rare_cnvs_csv}" \\
        --annotsv-tsv "${annotated_tsv}" \\
        --output-csv "${prefix}_Rare_CNVs.csv"
    """
}

// -----------------------------------------------------------------------------
// Stage 14d: Stamp INFO/ACMG_CLASS onto cohort VCF and split by ACMG tier
// -----------------------------------------------------------------------------
/**
 * Stamps `INFO/ACMG_CLASS` (and AnnotSV ranking tags) onto the rare cohort VCF using
 * SVTYPE-keyed joins and splits variants into per-tier BGZF-compressed, tabix-indexed VCFs
 * (Classes 1-5 and NA) unless `--skip_acmg_stratification` is enabled.
 * Emits: `annotated_vcf`, `annotated_tbi`, optional legacy aliases, and optional `acmg_vcfs`/`acmg_tbis`.
 */
process STRATIFY_VCF_BY_ACMG {
    tag "${run_name}"
    label 'pysam'
    publishDir { (params.get('skip_cohort_merge', false) && run_name && run_name.toString() != 'full_cohort') ? "${params.outdir}/consensus_acmg_vcfs/${run_name}" : "${params.outdir}/consensus_acmg_vcfs" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Run label, rare cohort VCF, and AnnotSV annotated TSV
    tuple val(run_name), path(rare_vcf), path(annotated_tsv)

    output:
    tuple val(run_name), path('cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz'), emit: annotated_vcf
    tuple val(run_name), path('cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi'), emit: annotated_tbi
    tuple val(run_name), path('annotated.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz'), emit: legacy_annotated_vcf, optional: true
    tuple val(run_name), path('annotated.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz.tbi'), emit: legacy_annotated_tbi, optional: true
    tuple val(run_name), path('ACMG*.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz'), emit: acmg_vcfs, optional: true
    tuple val(run_name), path('ACMG*.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz.tbi'), emit: acmg_tbis, optional: true

    script:
    // Allow callers/benchmarks to disable per-tier VCF splitting while keeping the master annotated VCF
    def skip_strat = params.get('skip_acmg_stratification', false) ? "--skip-stratification" : ""
    def out_vcf = "cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    # Stamp INFO/ACMG_CLASS onto the cohort VCF and optionally emit per-ACMG-tier VCF splits
    python3 "${projectDir}/bin/stratify-vcf-by-acmg.py" \\
        --input-vcf "${rare_vcf}" \\
        --annotsv-tsv "${annotated_tsv}" \\
        --output-vcf "${out_vcf}" \\
        --output-pattern "ACMG{score}.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz" \\
        ${skip_strat}
    """
}

// Backward-compatibility subworkflow wrapper around RUN_ANNOTSV
workflow runAnnotSV {
    take: rare_vcf_ch; db_dir_ch
    main:
        RUN_ANNOTSV(rare_vcf_ch, db_dir_ch)
    emit:
        annotated_tsv = RUN_ANNOTSV.out.annotated_tsv
}

// Backward-compatibility subworkflow wrapper around ADD_ACMG_ANNOTATIONS
workflow addACMGAnnotations {
    take: acmg_input_ch
    main:
        ADD_ACMG_ANNOTATIONS(acmg_input_ch)
    emit:
        rare_cnvs_annotated = ADD_ACMG_ANNOTATIONS.out.rare_cnvs_annotated
        score_separated_csvs = ADD_ACMG_ANNOTATIONS.out.score_separated_csvs
}

// Backward-compatibility subworkflow wrapper around STRATIFY_VCF_BY_ACMG
workflow stratifyVcfByAcmg {
    take: vcf_acmg_ch
    main:
        STRATIFY_VCF_BY_ACMG(vcf_acmg_ch)
    emit:
        annotated_vcf = STRATIFY_VCF_BY_ACMG.out.annotated_vcf
        annotated_tbi = STRATIFY_VCF_BY_ACMG.out.annotated_tbi
        acmg_vcfs = STRATIFY_VCF_BY_ACMG.out.acmg_vcfs
        acmg_tbis = STRATIFY_VCF_BY_ACMG.out.acmg_tbis
}
