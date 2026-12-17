#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: modules-svaba.nf (SvABA Local De Novo Assembly Structural Variant Caller)
 * =================================================================================================
 * Purpose:
 *   Runs SvABA local string-graph de novo assembly in single-sample germline mode on exome
 *   alignments to recover nucleotide-resolution structural variant breakends for downstream
 *   consensus breakpoint refinement.
 *
 * Pipeline stages:
 *   1. PREPARE_SVABA_TARGETS : Deterministic cohort-singleton process that strips BED headers,
 *                              pads exome targets (+/-1,000 bp clamped to contig bounds), sorts,
 *                              and merges adjacent intervals (<= 1,000 bp) once per run to avoid
 *                              non-deterministic `.first()` cache-busting during Nextflow `-resume`.
 *   2. SLICE_BAM_FOR_SVABA   : Performs a two-pass mate-preserving BAM slice using the merged
 *                              target BED, retaining off-target discordant/split-read mate windows
 *                              so local assembly preserves breakpoint-spanning read pairs while
 *                              keeping disk I/O compact.
 *   3. RUN_SVABA_ASSEMBLY    : Runs SvABA local assembly in single-sample germline mode (`-t` only),
 *                              ensures all five BWA index files exist, and emits a valid VCFv4.2
 *                              header-only file when zero SVs are detected.
 *   4. BGZIP_SORT_INDEX_SV_TUPLE_VCF : Standardises, sorts, compresses, and tabix-indexes the
 *                              resulting VCF (`*.svaba.sv.vcf.gz`).
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_SV_TUPLE_VCF } from '../common/bgzip-sort-index.nf'

/**
 * Builds a single deterministic padded and merged target BED once per run so all samples
 * share identical target windows and Nextflow `-resume` caches stay stable.
 * Emits: merged_bed (`targets_merged.bed`).
 */
process PREPARE_SVABA_TARGETS {
    tag "targets"
    label 'samtools'

    input:
    path fasta_fai
    path target_bed

    output:
    path "targets_merged.bed", emit: merged_bed

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # Strip headers/comments, pad each target +/-1000 bp clamped to contig bounds, sort, and merge (<= 1000 bp)
    awk 'BEGIN { FS=OFS="\\t" }
    NR == FNR {
        clen[\$1] = \$2 + 0;
        next;
    }
    {
        gsub(/\\r\$/, "");
        if (/^#/ || /^track([[:space:]]|\$)/ || /^browser([[:space:]]|\$)/ || NF < 3) next;
        if (\$2 !~ /^[0-9]+\$/ || \$3 !~ /^[0-9]+\$/ || (\$3 + 0) <= (\$2 + 0)) next;
        c = \$1;
        s = (\$2 + 0 > 1000) ? (\$2 + 0 - 1000) : 0;
        e = \$3 + 0 + 1000;
        if ((c in clen) && e > clen[c]) e = clen[c];
        if (e > s) print c, s, e;
    }' "${fasta_fai}" "${target_bed}" \\
        | LC_ALL=C sort -k1,1 -k2,2n -k3,3n \\
        | awk 'BEGIN { FS=OFS="\\t" }
            NR == 1 { chr=\$1; start=\$2; end=\$3; next }
            \$1 == chr && \$2 <= end + 1000 { if (\$3 > end) end = \$3; next }
            { print chr, start, end; chr=\$1; start=\$2; end=\$3 }
            END { if (NR > 0) print chr, start, end }' > targets_merged.bed
    """
}

/**
 * Extracts a compact, mate-preserving target BAM for one sample in two passes:
 * first collecting off-target discordant and split-read (SA:Z) mate windows, then slicing
 * the union of padded exome targets and mate windows so assembly retains full read pairs.
 * Emits: sliced_bam tuple (sample_id, target BAM, BAI).
 */
process SLICE_BAM_FOR_SVABA {
    tag "$sample_id"
    label 'samtools'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path fasta
    path fasta_fai
    path merged_target_bed

    output:
    tuple val(sample_id), path("${sample_id}.svaba_target.bam"), path("${sample_id}.svaba_target.bam.bai"), emit: sliced_bam

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # 1. Pass 1: identify off-target discordant mate and split-read (SA:Z) mate windows anchored in targets
    echo "[INFO] Extracting discordant/split mate windows for SvABA on sample ${sample_id}..."
    samtools view -@ ${task.cpus} -T "${fasta}" -L "${merged_target_bed}" "${bam}" \\
        | awk -v fai="${fasta_fai}" 'BEGIN {
            FS=OFS="\\t";
            while ((getline line < fai) > 0) {
                split(line, a, "\\t");
                if (a[1] != "") clen[a[1]] = a[2] + 0;
            }
            close(fai);
        }
        {
            rchr = \$3; rpos = \$4 + 0;
            mchr = \$7; mpos = \$8 + 0;
            if (mchr != "*" && mpos > 0) {
                tchr = (mchr == "=") ? rchr : mchr;
                dist = (mchr == "=") ? ((mpos > rpos) ? (mpos - rpos) : (rpos - mpos)) : 999999;
                if ((tchr in clen) && dist > 1000) {
                    s = (mpos > 1000) ? (mpos - 1000) : 0;
                    e = mpos + 1000;
                    if (e > clen[tchr]) e = clen[tchr];
                    if (e > s) print tchr, s, e;
                }
            }
            for (i = 12; i <= NF; i++) {
                if (substr(\$i, 1, 5) == "SA:Z:") {
                    sa_str = substr(\$i, 6);
                    n_sa = split(sa_str, sa_arr, ";");
                    for (j = 1; j <= n_sa; j++) {
                        if (sa_arr[j] == "") continue;
                        split(sa_arr[j], sf, ",");
                        schr = sf[1]; spos = sf[2] + 0;
                        if ((schr in clen) && spos > 0) {
                            s = (spos > 1000) ? (spos - 1000) : 0;
                            e = spos + 1000;
                            if (e > clen[schr]) e = clen[schr];
                            if (e > s) print schr, s, e;
                        }
                    }
                }
            }
        }' > mate_windows.bed

    # 2. Union padded targets + off-target mate windows and merge adjacent intervals
    cat "${merged_target_bed}" mate_windows.bed \\
        | LC_ALL=C sort -k1,1 -k2,2n -k3,3n \\
        | awk 'BEGIN { FS=OFS="\\t" }
            NR == 1 { chr=\$1; start=\$2; end=\$3; next }
            \$1 == chr && \$2 <= end + 1000 { if (\$3 > end) end = \$3; next }
            { print chr, start, end; chr=\$1; start=\$2; end=\$3 }
            END { if (NR > 0) print chr, start, end }' > targets_with_mates.bed

    # 3. Pass 2: extract mate-complete compact target BAM and index
    echo "[INFO] Slicing mate-preserving BAM/CRAM for SvABA target assembly on sample ${sample_id}..."
    samtools view -@ ${task.cpus} -b -T "${fasta}" -L targets_with_mates.bed "${bam}" -o "${sample_id}.svaba_target.bam"
    samtools index -@ ${task.cpus} -b "${sample_id}.svaba_target.bam"
    # Remove temporary interval files after the sliced BAM and index are written
    rm -f mate_windows.bed targets_with_mates.bed
    """
}

/**
 * Executes SvABA local de novo assembly in single-sample germline mode (`-t` only)
 * over the merged target windows, ensuring BWA indices are present and always emitting
 * a valid VCFv4.2 file (header-only if zero SVs are detected) for safe downstream bcftools use.
 * Emits: raw_sv_vcf and optional indel_vcf tuples.
 */
process RUN_SVABA_ASSEMBLY {
    tag "$sample_id"
    label 'svaba'

    input:
    tuple val(sample_id), path(target_bam), path(target_bai)
    path fasta
    path fasta_fai
    path merged_target_bed

    output:
    tuple val(sample_id), path("${sample_id}.svaba.raw.sv.vcf"), emit: raw_sv_vcf
    tuple val(sample_id), path("${sample_id}.svaba.indel.vcf"),  emit: indel_vcf, optional: true

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # 1. Ensure all 5 BWA index files exist (SvABA embeds BWA-MEM during local assembly)
    bwa_exts=(amb ann bwt pac sa)
    missing_bwa=0
    for ext in "\${bwa_exts[@]}"; do
        if [ ! -f "${fasta}.\${ext}" ]; then
            missing_bwa=1
            break
        fi
    done

    # Reuse symlinked BWA indices from the real reference directory before rebuilding from scratch
    if [ "\$missing_bwa" -eq 1 ]; then
        REAL_FASTA=\$(readlink -f "${fasta}")
        REF_DIR=\$(dirname "\$REAL_FASTA")
        REF_BASE=\$(basename "\$REAL_FASTA")
        for ext in "\${bwa_exts[@]}"; do
            if [ -f "\${REF_DIR}/\${REF_BASE}.\${ext}" ] && [ ! -e "${fasta}.\${ext}" ]; then
                ln -sf "\${REF_DIR}/\${REF_BASE}.\${ext}" "${fasta}.\${ext}"
            fi
        done

        still_missing=0
        for ext in "\${bwa_exts[@]}"; do
            if [ ! -f "${fasta}.\${ext}" ]; then
                still_missing=1
                break
            fi
        done
        if [ "\$still_missing" -eq 1 ]; then
            echo "[INFO] Building missing BWA indices for ${fasta}..."
            bwa index "${fasta}"
        fi
    fi

    # 2. Execute SvABA de novo string-graph assembly in single-sample germline mode
    #    (SvABA runs single-sample germline discovery when only -t is supplied; --germline is not a valid CLI option)
    svaba run \\
        -t "${target_bam}" \\
        -G "${fasta}" \\
        -k "${merged_target_bed}" \\
        -a "${sample_id}" \\
        -p ${task.cpus}

    # 3. Extract raw uncompressed SV VCF for standardization via bgzip-sort-index.nf
    if [ -f "${sample_id}.svaba.sv.vcf.gz" ]; then
        gzip -dc "${sample_id}.svaba.sv.vcf.gz" > "${sample_id}.svaba.raw.sv.vcf"
    elif [ -f "${sample_id}.sv.vcf.gz" ]; then
        gzip -dc "${sample_id}.sv.vcf.gz" > "${sample_id}.svaba.raw.sv.vcf"
    elif [ -f "${sample_id}.svaba.sv.vcf" ]; then
        mv "${sample_id}.svaba.sv.vcf" "${sample_id}.svaba.raw.sv.vcf"
    elif [ -f "${sample_id}.sv.vcf" ]; then
        mv "${sample_id}.sv.vcf" "${sample_id}.svaba.raw.sv.vcf"
    fi

    # Emit a valid VCFv4.2 header-only file if SvABA detected 0 SVs (never a 0-byte file that crashes bcftools)
    if [ ! -s "${sample_id}.svaba.raw.sv.vcf" ] || ! grep -q '^#CHROM' "${sample_id}.svaba.raw.sv.vcf"; then
        {
            echo "##fileformat=VCFv4.2"
            echo "##source=SvABA"
            awk '{ printf "##contig=<ID=%s,length=%s>\\n", \$1, \$2 }' "${fasta_fai}"
            echo '##FILTER=<ID=PASS,Description="All filters passed">'
            echo '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">'
            echo '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variant">'
            echo '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Signed length of structural variant">'
            echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
            printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t%s\\n' "${sample_id}"
        } > "${sample_id}.svaba.raw.sv.vcf"
    fi

    # Unpack optional SvABA indel calls if produced under either naming convention
    if [ -f "${sample_id}.svaba.indel.vcf.gz" ]; then
        gzip -dc "${sample_id}.svaba.indel.vcf.gz" > "${sample_id}.svaba.indel.vcf"
    elif [ -f "${sample_id}.indel.vcf.gz" ]; then
        gzip -dc "${sample_id}.indel.vcf.gz" > "${sample_id}.svaba.indel.vcf"
    fi
    """
}

/**
 * Subworkflow running the complete SvABA germline SV discovery pipeline per sample:
 * target preparation, mate-preserving BAM slicing, local assembly, and VCF standardisation.
 */
workflow SVABA {
    take:
    bams_ch     // tuple val(sample_id), path(bam), path(bai)
    fasta
    fasta_fai
    target_bed

    main:
    // Prepare the merged target BED once and broadcast it as a value channel across all samples
    PREPARE_SVABA_TARGETS(fasta_fai, target_bed)
    merged_bed_val = PREPARE_SVABA_TARGETS.out.merged_bed.first()
    // Slice compact mate-complete BAMs, run local assembly, then sort/compress/index SV VCFs
    SLICE_BAM_FOR_SVABA(bams_ch, fasta, fasta_fai, merged_bed_val)
    RUN_SVABA_ASSEMBLY(SLICE_BAM_FOR_SVABA.out.sliced_bam, fasta, fasta_fai, merged_bed_val)
    BGZIP_SORT_INDEX_SV_TUPLE_VCF(RUN_SVABA_ASSEMBLY.out.raw_sv_vcf, 'SvABA', 'out_SVABA')

    emit:
    sv_vcf           = BGZIP_SORT_INDEX_SV_TUPLE_VCF.out.sv_vcf
    sorted_vcf       = BGZIP_SORT_INDEX_SV_TUPLE_VCF.out.sorted_vcf
    sorted_vcf_index = BGZIP_SORT_INDEX_SV_TUPLE_VCF.out.sorted_vcf_index
}

// Compatibility alias forwarding directly to the SVABA subworkflow
workflow RUN_SVABA {
    take:
    bams_ch
    fasta
    fasta_fai
    target_bed

    main:
    SVABA(bams_ch, fasta, fasta_fai, target_bed)

    emit:
    sv_vcf           = SVABA.out.sv_vcf
    sorted_vcf       = SVABA.out.sorted_vcf
    sorted_vcf_index = SVABA.out.sorted_vcf_index
}
