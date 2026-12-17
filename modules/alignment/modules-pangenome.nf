#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: modules-pangenome.nf (Open-Source Pangenome Graph Realignment via vg giraffe + surject)
 * =================================================================================================
 * Purpose:
 *   Provides a sovereign, on-premise, zero-FPGA open-source analogue to Illumina DRAGEN
 *   Multigenome Graph realignment:
 *     1. Forensic Alignment -> Paired FASTQ extraction (reusing CONVERT_{BAM,CRAM}_TO_FASTQ_VERIFIED)
 *     2. GRCh38-anchored pangenome graph mapping + direct linear GRCh38 BAM surjection
 *        using `vg giraffe --output-format bam --ref-paths` (zero intermediate .gam disk bloat).
 *        Supports both HPRC v2.1 d46 indexes (`.d46.gbz`, `.d46.dist`, `.d46.shortread.withzip.min`,
 *        `.d46.shortread.zipcodes` via `-z`) and legacy non-zipcode `.min` indexes.
 *     3. Header PanSN contig normalisation (`GRCh38#0#chr*` -> `chr*`), strict FAI-derived `@SQ`
 *        dictionary sanitisation (stripping graph-derived `M5:` tags), `@RG` LB/PL enrichment,
 *        mate fixing, coordinate sorting, duplicate marking (`samtools markdup`), post-write BAI
 *        indexing, and flagstat/header/freshness verification
 *     4. Optional verified GRCh38 CRAM+CRAI export (`--pangenome_output_format cram|both`)
 *
 * Configuration Contract:
 *   Zero file paths or download URLs are hard-coded in this module. Supply local index paths
 *   (`pangenome_gbz`, `pangenome_dist`, `pangenome_min`, optional `pangenome_zipcodes` and
 *   `pangenome_ref_paths`), a populated directory (`pangenome_index_dir`, with optional
 *   `pangenome_hprc_version` disambiguation), or remote download URLs (`pangenome_gbz_url`,
 *   `pangenome_dist_url`, `pangenome_min_url`, optional `pangenome_zipcodes_url`) via a
 *   `-params-file` JSON (e.g. `params/wits/params-pangenome-wits.json` or
 *   `params/general/params-pangenome.json`).
 *
 * Local-vs-DRAGEN Routing & Cohort Reference Uniformity:
 *   - LOCAL callers ONLY (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth, SvABA):
 *     With default `enable_pangenome_realign = 'auto'` (or `null`), this module triggers
 *     automatically for local callers whenever pangenome index inputs are configured and skips
 *     gracefully on linear-only runs. Explicit `enable_pangenome_realign = true` forces
 *     realignment (fail-fast if index missing); explicit `enable_pangenome_realign = false`
 *     always disables realignment (e.g. Stage 2 local runs consuming Stage 1 pre-realigned BAMs).
 *     ALL samples in the local cohort (reference panel and query probands) pass through the same
 *     fixed pangenome graph so read-depth callers never mix linear BWA-MEM controls with
 *     vg-surjected probands.
 *   - DRAGEN bypass (NEVER triggered for Illumina DRAGEN):
 *     Illumina DRAGEN Germline Enrichment uses its own native multigenome / pangenome graph
 *     hash-table reference on FPGA. DRAGEN-only workflows (`--workflow dragen`) never invoke
 *     this module even if `enable_pangenome_realign = true`, and hybrid workflows (`full`,
 *     `full_with_dragen`) always feed DRAGEN the original un-surjected inputs while routing
 *     only local callers through `modules-pangenome.nf`.
 *
 * Containers:
 *   - vg       : docker://quay.io/biocontainers/vg:1.73.0--h9ee0642_1
 *   - samtools : docker://quay.io/biocontainers/samtools:1.21--h96c455f_1
 * Author/Context: CNV-Caller-Combiner Nextflow DSL2 Pipeline
 * =================================================================================================
 */

// Reuse verified alignment-to-FASTQ extraction and BAM-to-CRAM export processes
include {
    CONVERT_BAM_TO_FASTQ_VERIFIED;
    CONVERT_CRAM_TO_FASTQ_VERIFIED;
    CONVERT_BAM_TO_CRAM_VERIFIED
} from '../conversions/modules-conversions.nf'

// -----------------------------------------------------------------------------
// Stage P0: Download & cache pangenome graph indexes from params-defined URLs
// Fetches HPRC GBZ graph, distance (.dist), minimizer (.min), and optional
// HPRC v2.1 zipcodes (.zipcodes) files with retry/non-empty validation.
// -----------------------------------------------------------------------------
process DOWNLOAD_HPRC_PANGENOME_INDEX {
    tag "${params.get('pangenome_release') ?: 'pangenome'}"
    label 'samtools'
    publishDir { params.get('pangenome_cache_dir', '') ?: "${params.outdir}/pangenome_index" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    val gbz_url
    val dist_url
    val min_url
    val zip_url

    output:
    path("pangenome.gbz"),                emit: gbz
    path("pangenome.dist"),               emit: dist
    path("pangenome.min"),                emit: min
    path("pangenome.zipcodes"), optional: true, emit: zipcodes

    script:
    // Optional HPRC v2.1 zipcodes index fetch (paired with .withzip.min minimizer index)
    def fetch_zip = zip_url ? """fetch_file "${zip_url}" "pangenome.zipcodes" """ : ''
    """
    set -euo pipefail
    # Download helper supporting curl or wget with 5x transient network retries and non-empty check
    fetch_file() {
        local url="\$1"
        local out="\$2"
        if command -v curl >/dev/null 2>&1; then
            curl -fL --retry 5 --retry-delay 5 -o "\${out}" "\${url}"
        elif command -v wget >/dev/null 2>&1; then
            wget --tries=5 --waitretry=5 -O "\${out}" "\${url}"
        else
            echo "ERROR: Neither curl nor wget available to download pangenome index." >&2
            exit 1
        fi
        # Abort immediately if remote mirror returned a zero-byte artifact
        [ -s "\${out}" ] || { echo "ERROR: Downloaded empty file: \${out}" >&2; exit 2; }
    }
    # Retrieve mandatory GBZ, distance, and minimizer indexes plus optional zipcodes index
    fetch_file "${gbz_url}"  "pangenome.gbz"
    fetch_file "${dist_url}" "pangenome.dist"
    fetch_file "${min_url}"  "pangenome.min"
    ${fetch_zip}
    """

    stub:
    def touch_zip = zip_url ? 'touch "pangenome.zipcodes"' : ''
    """
    touch "pangenome.gbz" "pangenome.dist" "pangenome.min"
    ${touch_zip}
    """
}

// -----------------------------------------------------------------------------
// Stage P1: Extract linear GRCh38 reference path names from GBZ graph
// Matches GBZ reference paths against the local FASTA .fai contig dictionary
// in exact FAI order so vg giraffe surjects strictly onto linear GRCh38 contigs.
// -----------------------------------------------------------------------------
process EXTRACT_PANGENOME_REF_PATHS {
    tag "ref_paths"
    label 'vg'
    publishDir { params.get('pangenome_cache_dir', '') ?: "${params.outdir}/pangenome_index" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path gbz
    path fasta_fai

    output:
    path("pangenome_grch38_ref_paths.txt"), emit: ref_paths

    script:
    """
    set -euo pipefail
    # Extract reference paths (first try GRCh38 sample filter; fallback to all paths)
    vg paths -L -S GRCh38 -x "${gbz}" > all_gbz_paths.txt || true
    if [ ! -s all_gbz_paths.txt ]; then
        vg paths -L -x "${gbz}" > all_gbz_paths.txt
    fi

    # Select GRCh38 linear reference paths matching contigs present in fasta_fai
    # Handles PanSN-prefixed paths (GRCh38#0#chr1), bare UCSC paths (chr1..chrM),
    # and Ensembl/Sanger bare-contig FAIs (1..22, X, Y, MT).
    # Paths are emitted in exact reference FAI order so @SQ prefix checks succeed downstream.
    awk '
        NR == FNR {
            sub(/\\r\$/, "")
            if (NF == 0) next
            fai[\$1] = 1
            order[++n_fai] = \$1
            next
        }
        {
            sub(/\\r\$/, "")
            if (NF == 0) next
            p = \$1
            # Ignore fragment/subrange haplotype paths with trailing #0
            if (p ~ /#[0-9]+#[^#]+#[0-9]+\$/) next
            clean = p
            sub(/^GRCh38#0#/, "", clean)
            sub(/^hg38#0#/, "", clean)
            target = ""
            if (clean in fai) {
                target = clean
            } else {
                bare = clean
                sub(/^chr/, "", bare)
                if (bare == "M" && ("MT" in fai)) {
                    target = "MT"
                } else if (bare in fai) {
                    target = bare
                } else if (("chr" clean) in fai) {
                    target = "chr" clean
                } else if (clean == "MT" && ("chrM" in fai)) {
                    target = "chrM"
                }
            }
            if (target != "") {
                if (!(target in chosen) || p ~ /^GRCh38#0#/) {
                    chosen[target] = p
                }
            }
        }
        END {
            n_out = 0
            for (i = 1; i <= n_fai; i++) {
                c = order[i]
                if (c in chosen) {
                    print chosen[c]
                    n_out++
                }
            }
            if (n_out == 0) {
                exit 2
            }
        }
    ' "${fasta_fai}" all_gbz_paths.txt > pangenome_grch38_ref_paths.txt || {
        echo "ERROR: Could not match any GRCh38 reference paths in ${gbz} against ${fasta_fai}." >&2
        head -n 20 all_gbz_paths.txt >&2
        exit 2
    }

    # Report total matched GRCh38 linear surjection paths for audit logs
    echo "[pangenome] Extracted \$(wc -l < pangenome_grch38_ref_paths.txt) GRCh38 reference paths from ${gbz}" >&2
    """

    stub:
    """
    printf "GRCh38#0#chr1\\nGRCh38#0#chr22\\n" > pangenome_grch38_ref_paths.txt
    """
}

// -----------------------------------------------------------------------------
// Stage P2: Align paired FASTQs to pangenome graph & surject directly to GRCh38 BAM
// Streams directly to linear BAM via --output-format bam --ref-paths to avoid
// massive intermediate .gam files, while annotating graph alignment tags when enabled.
// -----------------------------------------------------------------------------
process VG_GIRAFFE_SURJECT_TO_BAM {
    tag "$sample_id"
    label 'vg'

    input:
    tuple val(sample_id), path(r1_fastq), path(r2_fastq)
    path gbz
    path dist
    path min
    path zipcodes
    path ref_paths

    output:
    tuple val(sample_id), path("${sample_id}.pangenome.unsorted.bam"), emit: unsorted_bam

    script:
    // Guard against vg 1.73.0 SIGABRT flags incompatible with direct BAM surjection
    def extra_args = (params.get('vg_giraffe_extra_args', '') ?: '').toString().trim()
    def extra_lower = extra_args.toLowerCase()
    if (extra_lower.contains('--supplementary') || extra_lower.contains('--set-refpos')) {
        error "ERROR: vg_giraffe_extra_args must not contain --supplementary or --set-refpos (known SIGABRT / exit 134 in vg 1.73.0 --output-format bam mode)."
    }
    // Enable --add-graph-aln by default so downstream feature extraction can inspect graph tags
    def add_graph_aln = (params.get('pangenome_add_graph_aln', true) != false) && !extra_lower.contains('--add-graph-aln')
    def graph_aln_flag = add_graph_aln ? '--add-graph-aln' : ''
    // Pass optional HPRC v2.1 zipcodes file (-z) when present alongside .withzip.min
    def zip_flag   = zipcodes ? "-z \"${zipcodes}\"" : ''
    """
    set -euo pipefail
    # Map paired reads to the HPRC pangenome graph and surject directly to linear GRCh38 BAM
    vg giraffe \\
        -Z "${gbz}" \\
        -d "${dist}" \\
        -m "${min}" \\
        ${zip_flag} \\
        -f "${r1_fastq}" \\
        -f "${r2_fastq}" \\
        --sample "${sample_id}" \\
        --read-group "${sample_id}" \\
        --ref-paths "${ref_paths}" \\
        --output-format bam \\
        ${graph_aln_flag} \\
        -t ${task.cpus} \\
        ${extra_args} \\
        > "${sample_id}.pangenome.unsorted.bam"

    # Fail fast if vg giraffe exited cleanly but emitted a zero-byte BAM stream
    [ -s "${sample_id}.pangenome.unsorted.bam" ] || {
        echo "ERROR: vg giraffe produced empty BAM for ${sample_id}" >&2
        exit 10
    }
    """

    stub:
    """
    touch "${sample_id}.pangenome.unsorted.bam"
    """
}

// -----------------------------------------------------------------------------
// Stage P3: Normalise PanSN headers, sync full reference @SQ dictionary, enrich @RG,
//           fixmate, coordinate sort, markdup (-S), index & verify
// -----------------------------------------------------------------------------
process FINALISE_PANGENOME_BAM {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/pangenome_bams", pattern: '*.{bam,bai}', mode: params.get('publish_dir_mode', 'copy'), overwrite: true, enabled: ((params.get('pangenome_output_format', 'bam') ?: 'bam').toString().toLowerCase().trim() in ['bam', 'both'])
    publishDir "${params.outdir}/pangenome_bams", pattern: '*.flagstat.txt', mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(unsorted_bam)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.pangenome.bam"), path("${sample_id}.pangenome.bam.bai"), emit: bam_and_index
    path("${sample_id}.pangenome.flagstat.txt"), emit: flagstat

    script:
    // Derive total SLURM/Nextflow task memory in MiB to cap samtools sort per-thread buffer safely
    def task_mem_mb = (task.memory ? task.memory.toMega() : 8192) as long
    """
    set -euo pipefail
    THREADS=${task.cpus}
    TASK_MEM_MB=${task_mem_mb}

    # Create a trap-cleaned temporary scratch directory for header sanitisation and sort spills
    mkdir -p "\${TMPDIR:-.}"
    TMP_WORK_DIR=\$(mktemp -d "\${TMPDIR:-.}/pangenome_finalise_${sample_id}.XXXXXX")
    trap 'rm -rf "\${TMP_WORK_DIR}"' EXIT

    # Apportion thread budget cleanly across the 4 piped samtools stages so total CPU <= task.cpus
    if [ "\${THREADS}" -le 4 ]; then
        T_COLLATE=0
        T_FIXMATE=0
        T_SORT=0
        T_MARKDUP=0
    else
        T_FIXMATE=0
        T_SORT=\$(( (THREADS - 3) / 2 ))
        T_MARKDUP=\$(( (THREADS - 3 - T_SORT) / 2 ))
        T_COLLATE=\$(( THREADS - 4 - T_SORT - T_MARKDUP ))
        [ "\${T_COLLATE}" -lt 0 ] && T_COLLATE=0
    fi
    # Cap per-thread samtools sort RAM to 45% of task memory clamped within [256 MiB, 1024 MiB]
    SORT_THREADS=\$(( 1 + T_SORT ))
    SORT_MEM_MB=\$(( (TASK_MEM_MB * 45 / 100) / SORT_THREADS ))
    [ "\${SORT_MEM_MB}" -lt 256 ] && SORT_MEM_MB=256
    [ "\${SORT_MEM_MB}" -gt 1024 ] && SORT_MEM_MB=1024

    # 1. Strip PanSN 'GRCh38#0#' / 'hg38#0#' prefixes from @SQ, sanitise @SQ dictionary strictly
    #    to clean SN + LN lines from reference fasta_fai (stripping vg graph-derived M5 digests
    #    which differ on IUPAC-to-N GRCh38 contigs and cause Picard/GATK SequenceListsDifferException,
    #    while preserving all contigs/decoys/HLA/alts in exact reference order),
    #    enrich @RG with LB/PL, strip any CRLF, and validate @RG BEFORE heavy sorting.
    samtools view --no-PG -H "${unsorted_bam}" > "\${TMP_WORK_DIR}/orig_header.sam"

    SID="${sample_id}" awk '
        BEGIN {
            FS = "\\t"
            OFS = "\\t"
            sid = ENVIRON["SID"]
            n_fai = 0
            n_pre = 0
            n_post = 0
            first_sq_seen = 0
            bam_sq_count = 0
            is_prefix = 1
            need_remap = 0
            has_rg = 0
            fatal_rc = 0
        }
        NR == FNR {
            sub(/\\r\$/, "")
            if (NF == 0) next
            fai_len[\$1] = \$2
            fai_idx[\$1] = ++n_fai
            fai_name[n_fai] = \$1
            next
        }
        {
            sub(/\\r\$/, "")
        }
        /^@SQ\\t/ {
            first_sq_seen = 1
            sn = ""
            ln = ""
            for (i = 2; i <= NF; i++) {
                if (\$i ~ /^SN:/) {
                    sn = substr(\$i, 4)
                } else if (\$i ~ /^LN:/) {
                    ln = substr(\$i, 4)
                }
            }
            sub(/^(GRCh38|hg38)#0#/, "", sn)
            target = ""
            if (sn in fai_len) {
                target = sn
            } else {
                bare = sn
                sub(/^chr/, "", bare)
                if (bare == "M" && ("MT" in fai_len)) {
                    target = "MT"
                } else if (bare in fai_len) {
                    target = bare
                } else if (("chr" sn) in fai_len) {
                    target = "chr" sn
                } else if (sn == "MT" && ("chrM" in fai_len)) {
                    target = "chrM"
                }
            }
            if (target == "") {
                printf "ERROR: BAM @SQ contig %s not found in reference FAI.\\n", sn > "/dev/stderr"
                fatal_rc = 23
                exit 23
            }
            if (ln != "" && ln != fai_len[target]) {
                printf "ERROR: BAM @SQ contig %s length (%s) disagrees with reference FAI (%s).\\n", target, ln, fai_len[target] > "/dev/stderr"
                fatal_rc = 24
                exit 24
            }
            if (target in seen_sq) {
                need_remap = 1
                next
            }
            seen_sq[target] = 1
            bam_sq_count++
            if (fai_idx[target] != bam_sq_count) {
                is_prefix = 0
            }
            next
        }
        /^@RG\\t/ {
            has_rg++
            line = \$0
            if (line !~ /\\tLB:/) line = line "\\tLB:" sid
            if (line !~ /\\tPL:/) line = line "\\tPL:ILLUMINA"
            if (first_sq_seen) {
                post_sq[++n_post] = line
            } else {
                pre_sq[++n_pre] = line
            }
            next
        }
        {
            if (first_sq_seen) {
                post_sq[++n_post] = \$0
            } else {
                pre_sq[++n_pre] = \$0
            }
        }
        END {
            if (fatal_rc != 0) exit fatal_rc
            if (bam_sq_count == 0) {
                printf "ERROR: Unsorted pangenome BAM for %s contains zero @SQ contigs.\\n", sid > "/dev/stderr"
                exit 22
            }
            if (has_rg == 0) {
                printf "ERROR: Missing @RG header in unsorted pangenome BAM for %s.\\n", sid > "/dev/stderr"
                exit 21
            }
            for (i = 1; i <= n_pre; i++) print pre_sq[i] > hdr_out
            # Emit clean @SQ SN+LN lines strictly from reference fasta_fai (zero vg M5/UR tags)
            for (i = 1; i <= n_fai; i++) {
                c = fai_name[i]
                print "@SQ\\tSN:" c "\\tLN:" fai_len[c] > hdr_out
            }
            for (i = 1; i <= n_post; i++) print post_sq[i] > hdr_out
            close(hdr_out)
            if (is_prefix == 1 && need_remap == 0 && bam_sq_count <= n_fai) {
                print "PREFIX"
            } else {
                print "REMAP"
            }
        }
    ' hdr_out="\${TMP_WORK_DIR}/clean_header.sam" "${fasta_fai}" "\${TMP_WORK_DIR}/orig_header.sam" > "\${TMP_WORK_DIR}/sq_mode.txt"

    SQ_MODE=\$(cat "\${TMP_WORK_DIR}/sq_mode.txt")

    # 2. Stream header-synced BAM (zero intermediate reheaded.bam disk copy on PREFIX fast path) ->
    #    collate (strict mate pairing) -> fixmate -m -> coordinate sort -> markdup -S (PCR/supplementary dups)
    if [ "\${SQ_MODE}" = "PREFIX" ]; then
        # Fast path: BAM @SQ indices are an exact prefix of reference FAI, so binary reheader is lossless
        samtools reheader -P "\${TMP_WORK_DIR}/clean_header.sam" "${unsorted_bam}" | \\
            samtools collate -@ "\${T_COLLATE}" -u -O - "\${TMP_WORK_DIR}/tmp_collate" | \\
            samtools fixmate -@ "\${T_FIXMATE}" -m -u - - | \\
            samtools sort -@ "\${T_SORT}" -m "\${SORT_MEM_MB}M" -u -T "\${TMP_WORK_DIR}/tmp_sort" - | \\
            samtools markdup -@ "\${T_MARKDUP}" -S -T "\${TMP_WORK_DIR}/tmp_markdup" - "${sample_id}.pangenome.bam"
    else
        # Fallback REMAP path: contig ordering differs from FAI, so rewrite RNAME/RNEXT via SAM stream
        {
            cat "\${TMP_WORK_DIR}/clean_header.sam"
            samtools view "${unsorted_bam}" | awk '
                BEGIN { FS="\\t"; OFS="\\t" }
                NR == FNR {
                    sub(/\\r\$/, "")
                    if (NF > 0) fai[\$1] = 1
                    next
                }
                function norm_contig(c,   bare) {
                    if (c == "*" || c == "=") return c
                    sub(/^(GRCh38|hg38)#0#/, "", c)
                    if (c in fai) return c
                    bare = c
                    sub(/^chr/, "", bare)
                    if (bare == "M" && ("MT" in fai)) return "MT"
                    if (bare in fai) return bare
                    if (("chr" c) in fai) return "chr" c
                    if (c == "MT" && ("chrM" in fai)) return "chrM"
                    return c
                }
                {
                    sub(/\\r\$/, "")
                    \$3 = norm_contig(\$3)
                    \$7 = norm_contig(\$7)
                    print
                }
            ' "${fasta_fai}" -
        } | samtools view -u - | \\
            samtools collate -@ "\${T_COLLATE}" -u -O - "\${TMP_WORK_DIR}/tmp_collate" | \\
            samtools fixmate -@ "\${T_FIXMATE}" -m -u - - | \\
            samtools sort -@ "\${T_SORT}" -m "\${SORT_MEM_MB}M" -u -T "\${TMP_WORK_DIR}/tmp_sort" - | \\
            samtools markdup -@ "\${T_MARKDUP}" -S -T "\${TMP_WORK_DIR}/tmp_markdup" - "${sample_id}.pangenome.bam"
    fi

    # 3. Index strictly AFTER final BAM write (ensuring .bai mtime >= .bam mtime) & forensic verification gates
    samtools index -@ "\${THREADS}" "${sample_id}.pangenome.bam"
    if [ "${sample_id}.pangenome.bam" -nt "${sample_id}.pangenome.bam.bai" ]; then
        touch "${sample_id}.pangenome.bam.bai"
    fi
    samtools quickcheck -v "${sample_id}.pangenome.bam"
    samtools flagstat -@ "\${THREADS}" "${sample_id}.pangenome.bam" > "${sample_id}.pangenome.flagstat.txt"

    # Confirm non-zero mapped reads, @RG presence, .bai freshness, and clean @SQ dictionary parity with reference FAI
    # Gate 1: Verify non-zero mapped read count from samtools flagstat
    MAPPED=\$(awk '/ mapped \\(/ {print \$1; exit}' "${sample_id}.pangenome.flagstat.txt")
    if [ -z "\${MAPPED}" ] || [ "\${MAPPED}" -le 0 ]; then
        echo "ERROR: Surjected pangenome BAM for ${sample_id} has 0 mapped reads." >&2
        cat "${sample_id}.pangenome.flagstat.txt" >&2
        exit 20
    fi
    # Gate 2: Inspect final BAM header to verify mandatory @RG read-group metadata
    samtools view --no-PG -H "${sample_id}.pangenome.bam" > "\${TMP_WORK_DIR}/final_header.sam"
    grep -q '^@RG' "\${TMP_WORK_DIR}/final_header.sam" || {
        echo "ERROR: Missing @RG header in ${sample_id}.pangenome.bam" >&2
        exit 21
    }
    # Gate 3: Verify exact @SQ contig count parity against reference FASTA .fai
    FAI_SQ_CNT=\$(awk 'NF > 0 { c++ } END { print c+0 }' "${fasta_fai}")
    BAM_SQ_CNT=\$(grep -c '^@SQ' "\${TMP_WORK_DIR}/final_header.sam" || true)
    if [ "\${BAM_SQ_CNT}" -ne "\${FAI_SQ_CNT}" ]; then
        echo "ERROR: @SQ dictionary parity gate failed for ${sample_id}: BAM has \${BAM_SQ_CNT} @SQ contigs vs reference FAI \${FAI_SQ_CNT}." >&2
        exit 22
    fi
    # Gate 4: Confirm zero graph-derived M5 tags remain on @SQ lines (prevents Picard/GATK crashes)
    SQ_M5_CNT=\$(awk -F'\\t' '\$1 == "@SQ" { for (i = 2; i <= NF; i++) if (\$i ~ /^M5:/) { c++; break } } END { print c+0 }' "\${TMP_WORK_DIR}/final_header.sam")
    if [ "\${SQ_M5_CNT}" -ne 0 ]; then
        echo "ERROR: @SQ M5 sanitisation gate failed for ${sample_id}: found \${SQ_M5_CNT} @SQ lines with graph-derived M5 tags." >&2
        exit 25
    fi
    # Gate 5: Confirm .bai exists, is non-empty, and has mtime >= .bam
    if [ ! -s "${sample_id}.pangenome.bam.bai" ] || [ "${sample_id}.pangenome.bam" -nt "${sample_id}.pangenome.bam.bai" ]; then
        echo "ERROR: BAM index freshness gate failed for ${sample_id}: .bai missing or older than .bam." >&2
        exit 26
    fi
    """

    stub:
    """
    touch "${sample_id}.pangenome.bam" "${sample_id}.pangenome.bam.bai"
    printf "100 + 0 mapped (100.00%% : N/A)\\n" > "${sample_id}.pangenome.flagstat.txt"
    """
}

// -----------------------------------------------------------------------------
// Helper subworkflow: Resolve pangenome index files strictly from params files
// -----------------------------------------------------------------------------
workflow RESOLVE_PANGENOME_INDEX {
    take:
    fasta_fai

    main:
    // Read explicit local index paths and optional directory/version disambiguation parameters
    def gbz_path  = params.get('pangenome_gbz', null)
    def dist_path = params.get('pangenome_dist', null)
    def min_path  = params.get('pangenome_min', null)
    def zip_path  = params.get('pangenome_zipcodes', null)
    def refp_path = params.get('pangenome_ref_paths', null)
    def idx_dir_p = params.get('pangenome_index_dir', null)
    def hprc_ver  = (params.get('pangenome_hprc_version', null) ?: '').toString().trim()

    // Auto-discover index files from pangenome_index_dir when individual paths are not all explicitly set
    if ((!gbz_path || !dist_path || !min_path) && idx_dir_p && idx_dir_p.toString().trim()) {
        def idx_dir = new File(idx_dir_p.toString().trim())
        if (!idx_dir.exists() || !idx_dir.isDirectory()) {
            error "ERROR: pangenome_index_dir does not exist or is not a directory: ${idx_dir_p}"
        }
        // Sort directory entries deterministically and apply optional pangenome_hprc_version tie-breaker
        def dir_files = idx_dir.listFiles()?.findAll { it.isFile() }?.sort { it.name } ?: []
        def pick_index = { Closure pred ->
            def matches = dir_files.findAll(pred)
            if (hprc_ver && matches.size() > 1) {
                def ver_matches = matches.findAll { it.name.contains(hprc_ver) }
                if (ver_matches) return ver_matches[0]
            }
            return matches ? matches[0] : null
        }
        if (!gbz_path)  gbz_path  = pick_index { it.name.endsWith('.gbz') }?.absolutePath
        if (!dist_path) dist_path = pick_index { it.name.endsWith('.dist') }?.absolutePath
        if (!zip_path)  zip_path  = pick_index { it.name.endsWith('.zipcodes') }?.absolutePath
        // Prefer .withzip.min when zipcodes are available, otherwise select legacy standalone .min
        if (!min_path) {
            min_path = zip_path
                ? (pick_index { it.name.endsWith('.withzip.min') } ?: pick_index { it.name.endsWith('.min') })?.absolutePath
                : (pick_index { it.name.endsWith('.min') && !it.name.endsWith('.withzip.min') } ?: pick_index { it.name.endsWith('.min') })?.absolutePath
        }
        if (!refp_path) {
            refp_path = pick_index { it.name.toLowerCase().contains('ref_paths') && it.name.endsWith('.txt') }?.absolutePath
        }
    }

    // Fallback remote download URLs used only when local index files are absent
    def gbz_url   = params.get('pangenome_gbz_url', null)
    def dist_url  = params.get('pangenome_dist_url', null)
    def min_url   = params.get('pangenome_min_url', null)
    def zip_url   = params.get('pangenome_zipcodes_url', null)

    if (gbz_path && dist_path && min_path) {
        // Enforce HPRC v2.1 pairing invariant: .withzip.min cannot run without matching .zipcodes
        if (min_path.toString().endsWith('.withzip.min') && !zip_path) {
            error "ERROR: pangenome_min (${min_path}) is a .withzip.min index, which requires pangenome_zipcodes to be configured alongside it."
        }
        ch_gbz  = Channel.value(file(gbz_path, checkIfExists: true))
        ch_dist = Channel.value(file(dist_path, checkIfExists: true))
        ch_min  = Channel.value(file(min_path, checkIfExists: true))
        ch_zip  = zip_path ? Channel.value(file(zip_path, checkIfExists: true)) : Channel.value([])
    } else if (gbz_url && dist_url && min_url) {
        // Download remote pangenome indexes once per run and broadcast via value channels
        if (min_url.toString().endsWith('.withzip.min') && !zip_url) {
            error "ERROR: pangenome_min_url (${min_url}) is a .withzip.min index, which requires pangenome_zipcodes_url to be configured alongside it."
        }
        DOWNLOAD_HPRC_PANGENOME_INDEX(
            Channel.value(gbz_url.toString()),
            Channel.value(dist_url.toString()),
            Channel.value(min_url.toString()),
            Channel.value(zip_url ? zip_url.toString() : '')
        )
        ch_gbz  = DOWNLOAD_HPRC_PANGENOME_INDEX.out.gbz.first()
        ch_dist = DOWNLOAD_HPRC_PANGENOME_INDEX.out.dist.first()
        ch_min  = DOWNLOAD_HPRC_PANGENOME_INDEX.out.min.first()
        ch_zip  = zip_url ? DOWNLOAD_HPRC_PANGENOME_INDEX.out.zipcodes.first() : Channel.value([])
    } else {
        error """
            Pangenome index paths are not configured.
            Provide local paths (pangenome_gbz, pangenome_dist, pangenome_min, and optionally pangenome_zipcodes / pangenome_ref_paths),
            a populated directory (pangenome_index_dir), or remote download URLs (pangenome_gbz_url, pangenome_dist_url, pangenome_min_url,
            optionally pangenome_zipcodes_url) in your -params-file JSON (e.g. params/wits/params-pangenome-wits.json or params/general/params-pangenome.json).
        """.stripIndent()
    }

    // Use cached GRCh38 reference paths file if provided, else extract dynamically from GBZ
    if (refp_path) {
        ch_ref_paths = Channel.value(file(refp_path, checkIfExists: true))
    } else {
        EXTRACT_PANGENOME_REF_PATHS(ch_gbz, fasta_fai)
        ch_ref_paths = EXTRACT_PANGENOME_REF_PATHS.out.ref_paths.first()
    }

    emit:
    gbz       = ch_gbz
    dist      = ch_dist
    min       = ch_min
    zipcodes  = ch_zip
    ref_paths = ch_ref_paths
}

// -----------------------------------------------------------------------------
// Subworkflow 1: Paired FASTQs -> Pangenome Graph -> Linear GRCh38 BAM (+ optional CRAM)
// -----------------------------------------------------------------------------
workflow RUN_PANGENOME_FASTQ_ALIGNMENT {
    take:
    fastq_pairs_ch  // tuple val(sample_id), path(r1), path(r2)
    fasta
    fasta_fai

    main:
    // Stage P0-P1: Resolve HPRC graph indexes and GRCh38 linear reference path manifest
    RESOLVE_PANGENOME_INDEX(fasta_fai)

    // Stage P2: Align paired FASTQs through vg giraffe and surject directly to unsorted GRCh38 BAM
    VG_GIRAFFE_SURJECT_TO_BAM(
        fastq_pairs_ch,
        RESOLVE_PANGENOME_INDEX.out.gbz,
        RESOLVE_PANGENOME_INDEX.out.dist,
        RESOLVE_PANGENOME_INDEX.out.min,
        RESOLVE_PANGENOME_INDEX.out.zipcodes,
        RESOLVE_PANGENOME_INDEX.out.ref_paths
    )

    // Stage P3: Strip PanSN prefixes, sync FAI @SQ dictionary, fixmate, sort, markdup, index & verify
    FINALISE_PANGENOME_BAM(
        VG_GIRAFFE_SURJECT_TO_BAM.out.unsorted_bam,
        fasta,
        fasta_fai
    )

    // Emit canonical Stage 1 -> Stage 2 samplesheet TSVs matching requested BAM/CRAM output format
    def out_fmt = params.get('pangenome_output_format', 'bam').toString().toLowerCase().trim()
    def ch_ss_bams = Channel.empty()
    def ch_ss_crams = Channel.empty()
    if (out_fmt in ['bam', 'both']) {
        // Natively emit canonical sorted samplesheet_pangenome_bams.tsv for Stage 1 -> Stage 2 handoff (D11)
        ch_ss_bams = FINALISE_PANGENOME_BAM.out.bam_and_index
            .map { sid, bam, bai -> "${sid}\t${params.outdir}/pangenome_bams/${bam.name}\t${params.outdir}/pangenome_bams/${bai.name}\n" }
            .collectFile(
                name: 'samplesheet_pangenome_bams.tsv',
                storeDir: "${params.outdir}",
                seed: "SampleID\tBAM\tBAI\n",
                sort: true
            )
    }
    if (out_fmt in ['cram', 'both']) {
        // Optionally encode verified GRCh38 CRAM+CRAI outputs and emit samplesheet_pangenome_crams.tsv
        CONVERT_BAM_TO_CRAM_VERIFIED(FINALISE_PANGENOME_BAM.out.bam_and_index, fasta, fasta_fai)
        ch_crams = CONVERT_BAM_TO_CRAM_VERIFIED.out.cram_and_index
        ch_ss_crams = ch_crams
            .map { sid, cram, crai -> "${sid}\t${params.outdir}/pangenome_crams/${cram.name}\t${params.outdir}/pangenome_crams/${crai.name}\n" }
            .collectFile(
                name: 'samplesheet_pangenome_crams.tsv',
                storeDir: "${params.outdir}",
                seed: "SampleID\tCRAM\tCRAI\n",
                sort: true
            )
    } else {
        ch_crams = Channel.empty()
    }

    emit:
    bams              = FINALISE_PANGENOME_BAM.out.bam_and_index
    crams             = ch_crams
    flagstat          = FINALISE_PANGENOME_BAM.out.flagstat
    samplesheet_bams  = ch_ss_bams
    samplesheet_crams = ch_ss_crams
}

// -----------------------------------------------------------------------------
// Subworkflow 2: GRCh38 BAM -> FASTQ -> Pangenome Graph -> Linear GRCh38 BAM (+ optional CRAM)
// -----------------------------------------------------------------------------
workflow RUN_PANGENOME_BAM_REALIGNMENT {
    take:
    bam_pairs_ch    // tuple val(sample_id), path(bam), path(bai)
    fasta
    fasta_fai

    main:
    // Extract read-count verified R1/R2 FASTQs from BAM before graph realignment
    CONVERT_BAM_TO_FASTQ_VERIFIED(bam_pairs_ch)
    RUN_PANGENOME_FASTQ_ALIGNMENT(CONVERT_BAM_TO_FASTQ_VERIFIED.out.fastq_pair, fasta, fasta_fai)

    emit:
    bams              = RUN_PANGENOME_FASTQ_ALIGNMENT.out.bams
    crams             = RUN_PANGENOME_FASTQ_ALIGNMENT.out.crams
    flagstat          = RUN_PANGENOME_FASTQ_ALIGNMENT.out.flagstat
    samplesheet_bams  = RUN_PANGENOME_FASTQ_ALIGNMENT.out.samplesheet_bams
    samplesheet_crams = RUN_PANGENOME_FASTQ_ALIGNMENT.out.samplesheet_crams
}

// -----------------------------------------------------------------------------
// Subworkflow 3: GRCh38 CRAM -> FASTQ -> Pangenome Graph -> Linear GRCh38 BAM (+ optional CRAM)
// -----------------------------------------------------------------------------
workflow RUN_PANGENOME_CRAM_REALIGNMENT {
    take:
    cram_pairs_ch   // tuple val(sample_id), path(cram), path(crai)
    fasta
    fasta_fai

    main:
    // Decode CRAM with GRCh38 FASTA into verified R1/R2 FASTQs before graph realignment
    CONVERT_CRAM_TO_FASTQ_VERIFIED(cram_pairs_ch, fasta, fasta_fai)
    RUN_PANGENOME_FASTQ_ALIGNMENT(CONVERT_CRAM_TO_FASTQ_VERIFIED.out.fastq_pair, fasta, fasta_fai)

    emit:
    bams              = RUN_PANGENOME_FASTQ_ALIGNMENT.out.bams
    crams             = RUN_PANGENOME_FASTQ_ALIGNMENT.out.crams
    flagstat          = RUN_PANGENOME_FASTQ_ALIGNMENT.out.flagstat
    samplesheet_bams  = RUN_PANGENOME_FASTQ_ALIGNMENT.out.samplesheet_bams
    samplesheet_crams = RUN_PANGENOME_FASTQ_ALIGNMENT.out.samplesheet_crams
}

// -----------------------------------------------------------------------------
// Subworkflow 4: Unified Local-Caller Alignment Router (BAM, CRAM, or mixed)
//   Routes local-caller inputs to RUN_PANGENOME_BAM_REALIGNMENT,
//   RUN_PANGENOME_CRAM_REALIGNMENT, or (on mixed BAM+CRAM cohorts) mixes both
//   FASTQ streams into a SINGLE RUN_PANGENOME_FASTQ_ALIGNMENT invocation so
//   samplesheet_pangenome_{bams,crams}.tsv collectFile() writers NEVER race or
//   overwrite each other (D11). NEVER invoked for Illumina DRAGEN.
// -----------------------------------------------------------------------------
workflow RUN_PANGENOME_REALIGNMENT {
    take:
    aln_pairs_ch    // tuple val(sample_id), path(aln), path(idx)
    has_cram        // boolean
    has_bam         // boolean
    fasta
    fasta_fai

    main:
    if (has_cram && has_bam) {
        // Mixed BAM+CRAM cohort: extract both formats to FASTQ and merge into one alignment call
        def ch_crams = aln_pairs_ch.filter { it[1].name.toLowerCase().endsWith('.cram') }
        def ch_bams  = aln_pairs_ch.filter { !it[1].name.toLowerCase().endsWith('.cram') }
        CONVERT_CRAM_TO_FASTQ_VERIFIED(ch_crams, fasta, fasta_fai)
        CONVERT_BAM_TO_FASTQ_VERIFIED(ch_bams)
        def ch_mixed_fastqs = CONVERT_CRAM_TO_FASTQ_VERIFIED.out.fastq_pair.mix(CONVERT_BAM_TO_FASTQ_VERIFIED.out.fastq_pair)
        RUN_PANGENOME_FASTQ_ALIGNMENT(ch_mixed_fastqs, fasta, fasta_fai)
        ch_out_bams     = RUN_PANGENOME_FASTQ_ALIGNMENT.out.bams
        ch_out_crams    = RUN_PANGENOME_FASTQ_ALIGNMENT.out.crams
        ch_out_flagstat = RUN_PANGENOME_FASTQ_ALIGNMENT.out.flagstat
        ch_out_ss_bams  = RUN_PANGENOME_FASTQ_ALIGNMENT.out.samplesheet_bams
        ch_out_ss_crams = RUN_PANGENOME_FASTQ_ALIGNMENT.out.samplesheet_crams
    } else if (has_cram) {
        // Pure CRAM cohort: route directly to CRAM -> FASTQ -> pangenome subworkflow
        RUN_PANGENOME_CRAM_REALIGNMENT(aln_pairs_ch, fasta, fasta_fai)
        ch_out_bams     = RUN_PANGENOME_CRAM_REALIGNMENT.out.bams
        ch_out_crams    = RUN_PANGENOME_CRAM_REALIGNMENT.out.crams
        ch_out_flagstat = RUN_PANGENOME_CRAM_REALIGNMENT.out.flagstat
        ch_out_ss_bams  = RUN_PANGENOME_CRAM_REALIGNMENT.out.samplesheet_bams
        ch_out_ss_crams = RUN_PANGENOME_CRAM_REALIGNMENT.out.samplesheet_crams
    } else {
        // Pure BAM cohort: route directly to BAM -> FASTQ -> pangenome subworkflow
        RUN_PANGENOME_BAM_REALIGNMENT(aln_pairs_ch, fasta, fasta_fai)
        ch_out_bams     = RUN_PANGENOME_BAM_REALIGNMENT.out.bams
        ch_out_crams    = RUN_PANGENOME_BAM_REALIGNMENT.out.crams
        ch_out_flagstat = RUN_PANGENOME_BAM_REALIGNMENT.out.flagstat
        ch_out_ss_bams  = RUN_PANGENOME_BAM_REALIGNMENT.out.samplesheet_bams
        ch_out_ss_crams = RUN_PANGENOME_BAM_REALIGNMENT.out.samplesheet_crams
    }

    emit:
    bams              = ch_out_bams
    crams             = ch_out_crams
    flagstat          = ch_out_flagstat
    samplesheet_bams  = ch_out_ss_bams
    samplesheet_crams = ch_out_ss_crams
}
