#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * MODULE: modules-seenv.nf
 *
 * Implements automated SeeNV-compatible CNV infographic visualization
 * using an internal cohort reference panel (Option 2).
 * (Bradshaw et al., J Mol Diagn 2023).
 *
 * Workflow:
 *   1. SEENV_BUILD_COHORT_DB: Constructs a cohort-wide exonic read depth
 *      matrix from available cohort BAMs and probe intervals (preserving
 *      Sample 1 regardless of header presence, and converting CSV rare call
 *      tables cleanly into 0-based tab-delimited BED).
 *   2. SEENV_GENERATE_INFOGRAPHICS: Contrasts target sample read-depth
 *      against the cohort background distribution and target-probed flanking
 *      exons, highlighting ACMG Pathogenic classification tiers and always
 *      emitting infographics_summary.tsv.
 */

/**
 * Builds the cohort-wide SeeNV exonic read-depth reference database (`ReferenceDB`) from
 * the cohort BAM samplesheet, target probes BED, and rare CNV calls table. Safely strips
 * optional samplesheet headers without dropping Sample 1, normalises CSV/TSV/BED calls to
 * 0-based 5-column BED, and degrades cleanly to a baseline panel directory if host BAM paths
 * are not mounted inside the container.
 * Emits: `reference_db` directory (`ReferenceDB`).
 */
process SEENV_BUILD_COHORT_DB {
    tag "cohort_db"
    label 'seenv_db'
    publishDir "${params.outdir}/seenv_reference_db", mode: params.get('publish_dir_mode', 'copy')

    input:
    // Cohort sample-to-BAM map, capture probes BED, and cohort rare-CNV calls table/BED
    path samplesheet_bams
    path probes
    path calls_bed

    output:
    path "ReferenceDB", emit: reference_db

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # Preserve Sample 1 whether samplesheet_bams is headered (SampleID\\tBAM) or headerless
    awk -F'\\t' 'NF >= 2 {
        low = tolower(\$1);
        gsub(/^[ \\t]+|[ \\t]+\$/, "", low);
        if (NR == 1 && (low == "sampleid" || low == "sample_id" || low == "sample" || low == "id")) next;
        print \$1 "\\t" \$2;
    }' "${samplesheet_bams}" > cohort_sample_list.tsv

    # Fail fast if the parsed samplesheet yields zero valid SampleID/BAM pairs
    if [ ! -s cohort_sample_list.tsv ]; then
        echo "ERROR: cohort_sample_list.tsv is empty after parsing ${samplesheet_bams}." >&2
        exit 1
    fi

    # Convert CSV rare-call reports (e.g. Cohort_Rare_CNVs.csv) or TSV/BED inputs into valid 0-based 5-column BED
    python3 - "${calls_bed}" seenv_calls.bed << 'PYEOF'
import csv
import os
import sys

in_path, out_path = sys.argv[1], sys.argv[2]
rows_written = 0

# Emit an empty BED cleanly when no cohort calls file is present or the file is empty
if not os.path.exists(in_path) or os.path.getsize(in_path) == 0:
    open(out_path, "w", encoding="utf-8").close()
    sys.exit(0)

with open(in_path, "r", encoding="utf-8", errors="replace", newline="") as fin:
    first_line = fin.readline()
    fin.seek(0)
    # Detect comma-delimited CSV reports versus tab-delimited TSV/BED inputs
    is_csv = ("," in first_line and "\\t" not in first_line) or in_path.lower().endswith(".csv")

    with open(out_path, "w", encoding="utf-8") as fout:
        if is_csv:
            # Map common VCF/AnnotSV CSV column names into 0-based [start, end) BED intervals
            reader = csv.DictReader(fin)
            for r in reader:
                chrom = (r.get("CHROM") or r.get("SV_chrom") or r.get("chrom") or "").strip()
                pos_s = (r.get("POS") or r.get("SV_start") or r.get("start") or "").strip()
                end_s = (r.get("END") or r.get("SV_end") or r.get("end") or "").strip()
                svt   = (r.get("SVTYPE") or r.get("SV_type") or r.get("cnv_type") or "CNV").strip().upper()
                sid   = (r.get("SAMPLE") or r.get("SampleID") or r.get("sample_id") or "COHORT").strip()
                if not chrom or not pos_s or not end_s:
                    continue
                try:
                    start0 = max(0, int(float(pos_s)) - 1)
                    end_i  = int(float(end_s))
                    if end_i <= start0:
                        end_i = start0 + 1
                except ValueError:
                    continue
                if "DEL" in svt or svt == "LOSS":
                    svt = "DEL"
                elif "DUP" in svt or svt == "GAIN":
                    svt = "DUP"
                fout.write(f"{chrom}\\t{start0}\\t{end_i}\\t{svt}\\t{sid}\\n")
                rows_written += 1
        else:
            # Parse tab-delimited BED/TSV inputs, adjusting 1-based POS/SV_start headers to 0-based BED
            is_one_based_tsv = False
            for idx, line in enumerate(fin):
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split("\\t")
                if len(parts) < 3:
                    continue
                if idx == 0 and parts[1].lower() in ("pos", "start", "sv_start"):
                    is_one_based_tsv = parts[1].lower() in ("pos", "sv_start")
                    continue
                try:
                    raw_start = int(float(parts[1]))
                    start_i = max(0, raw_start - 1) if is_one_based_tsv else max(0, raw_start)
                    end_i = int(float(parts[2]))
                    if end_i <= start_i:
                        end_i = start_i + 1
                except ValueError:
                    continue
                svt = parts[3].strip().upper() if len(parts) >= 4 and parts[3].strip() else "CNV"
                sid = parts[4].strip() if len(parts) >= 5 and parts[4].strip() else "COHORT"
                fout.write(f"{parts[0].strip()}\\t{start_i}\\t{end_i}\\t{svt}\\t{sid}\\n")
                rows_written += 1

print(f"[SEENV_BUILD_COHORT_DB] Prepared {rows_written} BED calls in {out_path}")
PYEOF

    # Verify every host BAM path referenced by the samplesheet is readable inside this container
    bams_accessible=true
    unreadable_bams=0
    first_unreadable=""
    while IFS=\$'\\t' read -r _sid _bam _rest; do
        [ -z "\${_bam:-}" ] && continue
        if [ ! -r "\${_bam}" ]; then
            bams_accessible=false
            unreadable_bams=\$((unreadable_bams + 1))
            if [ -z "\${first_unreadable}" ]; then
                first_unreadable="\${_bam}"
            fi
        fi
    done < cohort_sample_list.tsv

    # Warn if container bind-mounts omit host BAM paths so operators know why fallback mode ran
    if [ "\${bams_accessible}" = "false" ]; then
        echo "[SeeNV WARNING] \${unreadable_bams} cohort BAM path(s) in samplesheet are unreadable inside the container (e.g. \${first_unreadable}). Verify --bind_paths includes the host BAM directory; falling back to baseline panel directory without official 'seenv -b' DB." >&2
    fi

    # Build the official SeeNV depth database when binary, calls, and BAMs are all available;
    # otherwise package a baseline ReferenceDB directory for render_cnv_infographics.py.
    if command -v seenv >/dev/null 2>&1 && [ -s seenv_calls.bed ] && [ "\${bams_accessible}" = "true" ]; then
        echo "[SeeNV] Building official cohort reference database..."
        seenv -b \\
            -i cohort_sample_list.tsv \\
            -s "${probes}" \\
            -c seenv_calls.bed \\
            -o ReferenceDB \\
            -t ${task.cpus}
    else
        echo "[SeeNV] Creating cohort reference panel baseline directory (bams_accessible=\${bams_accessible})..."
        mkdir -p ReferenceDB
        cp cohort_sample_list.tsv ReferenceDB/
        cp "${probes}" ReferenceDB/probes.bed
        cp seenv_calls.bed ReferenceDB/calls.bed
        touch ReferenceDB/cohort_reference_ready.marker
    fi
    """

    stub:
    """
    # Create a minimal ReferenceDB marker directory for Nextflow -stub-run validation
    mkdir -p ReferenceDB
    touch ReferenceDB/cohort_reference_ready.marker
    """
}

/**
 * Renders SeeNV-style cohort-contrast CNV infographic PNG cards and a summary TSV for a
 * single sample, capping plotted calls at `params.seenv_max_calls` (default 50) to keep
 * rendering fast on high-burden samples.
 * Emits: optional `infographics` (`*.png`) and `summary_tsv` (`infographics_summary.tsv`).
 */
process SEENV_GENERATE_INFOGRAPHICS {
    tag "${sample_id}"
    label 'seenv'
    publishDir "${params.outdir}/infographics/${sample_id}", mode: params.get('publish_dir_mode', 'copy')

    input:
    // Sample VCF/BAM/BAI tuple plus optional target probes, reference FASTA/FAI, and ReferenceDB
    tuple val(sample_id), path(vcf), path(bam), path(bai)
    path probes
    path ref_fasta
    path ref_fai
    path reference_db

    output:
    tuple val(sample_id), path("*.png"), emit: infographics, optional: true
    tuple val(sample_id), path("infographics_summary.tsv"), emit: summary_tsv

    script:
    // Assemble optional probe, reference genome, and cohort database flags
    def probes_arg = probes ? "--probes ${probes}" : ""
    def ref_arg    = ref_fasta ? "--ref ${ref_fasta}" : ""
    def ref_db_arg = reference_db ? "--ref_db ${reference_db}" : ""
    def max_calls  = params.get('seenv_max_calls', 50)
    """
    #!/bin/bash
    set -euo pipefail
    # Render per-CNV cohort-contrast infographics and always emit infographics_summary.tsv
    render_cnv_infographics.py \\
        --vcf "${vcf}" \\
        --bam "${bam}" \\
        --bai "${bai}" \\
        --sample_id "${sample_id}" \\
        ${probes_arg} \\
        ${ref_arg} \\
        ${ref_db_arg} \\
        --max_calls ${max_calls} \\
        --outdir . \\
        --threads ${task.cpus}
    """

    stub:
    """
    # Create placeholder summary TSV and PNG outputs for Nextflow -stub-run validation
    touch infographics_summary.tsv
    touch ${sample_id}_mock_cnv.png
    """
}
