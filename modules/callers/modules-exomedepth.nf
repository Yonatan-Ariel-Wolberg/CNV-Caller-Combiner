#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: ExomeDepth (Beta-Binomial Exome CNV Discovery Engine)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & DYNAMIC REFERENCE PANEL FORMULATION:
 * -------------------------------------------------------------------------------------------------
 * ExomeDepth (Plagnol et al., Bioinformatics 2012) identifies copy number variants in targeted exome
 * sequencing data by modeling read counts with a discrete Beta-Binomial likelihood.
 *
 * ExomeDepth operates on the principle that no single static Panel of Normals (PoN) can adequately
 * match every patient sample due to fine-scale batch variations in library preparation, hybridization,
 * and capture efficiency. Instead, ExomeDepth implements a dynamic reference panel selection strategy:
 *   1. Count Matrix Aggregation: Collects integer read counts across all target intervals for all samples.
 *   2. Sample-Specific Reference Optimization: For each test sample, ExomeDepth evaluates pairwise
 *      depth correlations against all other cohort samples and uses a stepwise forward-selection algorithm
 *      to construct an optimal aggregate reference pool (typically 10 to 30 matched control samples)
 *      maximizing the beta-binomial correlation (r >= 0.97).
 *   3. Beta-Binomial HMM Genotyping: Fits a Beta-Binomial distribution Y_{i,j} ~ BetaBinomial(N_i, alpha_j, beta_j)
 *      to model overdispersion, and computes a Bayes Factor (BF) comparing the CNV hypothesis against
 *      the diploid null model.
 *
 * PIPELINE WORKFLOW & IMPLEMENTATION STAGES:
 * -------------------------------------------------------------------------------------------------
 * 1. Target Preparation (PREPARE_EXOMEDEPTH_TARGETS):
 *    Formats capture BED into standard 4-column format (chrom, start, end, interval_id).
 * 2. BAM Batching (BATCH_BAMS_EXOMEDEPTH):
 *    Splits alignment lists into batches (params.exomedepth_batch_size = 8) to optimize multicov execution.
 * 3. Count Generation & Matrix Assembly (GEN_EXOMEDEPTH_COUNTS & AGGREGATE_EXOMEDEPTH_COUNTS):
 *    Generates interval counts and concatenates them into a unified cohort count matrix.
 * 4. Dynamic Calling (CALL_EXOMEDEPTH_R):
 *    Executes bin/run_exomedepth.R to perform dynamic reference selection and HMM calling per sample.
 * 5. VCF Standardization (EXOMEDEPTH_CSV_TO_VCF):
 *    Converts tabular CSV calls into standard VCF 4.2 format, encoding Bayes Factor (BF) into the QUAL
 *    column and tracking reference pool sample IDs in INFO tags.
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_VCF } from '../common/bgzip-sort-index.nf'

// ================================================================================
//  EXOMEDEPTH MODULE PARAMETERS & SETUP
// ================================================================================

params.ref                        = ''
params.probes                     = ''
params.fai                        = ''
params.exomedepth_batch_size      = 8     // BAMs per bedtools multicov batch (denet-calibrated to eliminate ~5h stragglers)
params.exomedepth_per_sample_counts = false // Opt-in per-sample count extraction (eliminates batch-shift cache misses across runs)
params.exomedepth_bf_min          = null  // Null defers to quality-filters.nf active --filter_profile (5.0/10.0/30.0)
params.exomedepth_min_bf          = null  // Legacy alias; superseded by exomedepth_bf_min
params.exomedepth_min_correlation = 0.97  // Minimum correlation for reference set selection
params.exomedepth_transition_prob = 1e-4  // HMM transition probability
params.outdir                     = './results'

probes = file(params.probes ?: 'NO_FILE', type: 'file')
fai    = file(params.fai    ?: 'NO_FILE', type: 'file')
outdir = file(params.outdir, type: 'dir')

// Process to prepare standard 4-column BED for ExomeDepth targets (chr, start, end, name)
process PREPARE_EXOMEDEPTH_TARGETS {
    tag { "prep_targets" }
    label 'bedtools'
    publishDir "${outdir}/out_EXOMEDEPTH", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path probes_bed

    output:
    path("exomedepth_targets.bed"), emit: targets_bed

    script:
    """
    # Strip BED headers/comments/invalid rows and ensure 4 columns: chrom, start, end, name
    awk 'BEGIN{FS=OFS="\\t"} {
        gsub(/\\r\$/, "");
        if (/^#/ || /^track([[:space:]]|\$)/ || /^browser([[:space:]]|\$)/ || NF < 3) next;
        if (\$2 !~ /^[0-9]+\$/ || \$3 !~ /^[0-9]+\$/ || (\$3 + 0) <= (\$2 + 0)) next;
        name = (NF >= 4 && \$4 != "") ? \$4 : \$1":"\$2"-"\$3;
        print \$1, \$2 + 0, \$3 + 0, name;
    }' ${probes_bed} | LC_ALL=C sort -k1,1 -k2,2n -k3,3n > exomedepth_targets.bed
    """
}

// Process to split the BAM list into batches to limit per-job memory & open file handles
process BATCH_BAMS_EXOMEDEPTH {
    tag { 'batch_bams' }
    label 'canoes_R'

    input:
    path bam_list

    output:
    path("bam_batch_*.list"), emit: bam_batches

    script:
    def batch_size = params.exomedepth_batch_size as int
    """
    LC_ALL=C sort ${bam_list} | split -l ${batch_size} \\
        --numeric-suffixes=000 --suffix-length=3 --additional-suffix=.list - bam_batch_
    # Guard N % batch_size == 1 singleton tail (when batch_size > 1): fold a 1-sample remainder into the previous batch
    batches=( bam_batch_*.list )
    if [ "${batch_size}" -gt 1 ] && [ "\${#batches[@]}" -ge 2 ]; then
        last="\${batches[\${#batches[@]}-1]}"
        prev="\${batches[\${#batches[@]}-2]}"
        if [ "\$(wc -l < "\${last}")" -eq 1 ]; then
            cat "\${last}" >> "\${prev}"
            rm -f "\${last}"
        fi
    fi
    """
}

// Process to generate read counts for one BAM batch across all target intervals
process GEN_EXOMEDEPTH_COUNTS {
    tag { "${batch_id}" }
    label 'bedtools'

    input:
    tuple val(batch_id), path(batch_list)
    path targets_bed

    output:
    tuple val(batch_id), path("${batch_id}_exomedepth_reads.txt"), path("${batch_id}_sample_list.txt"), emit: batch_counts

    script:
    """
    ## Generate sample list and BAM array (supports both 2-col SampleID<TAB>BAM and legacy 1-col BAM)
    : > ${batch_id}_sample_list.txt
    bams=()
    TAB=\$(printf '\\t')
    CR=\$(printf '\\r')
    while IFS="\$TAB" read -r col1 col2 _rest || [ -n "\$col1" ]; do
        col1="\${col1%\$CR}"
        col2="\${col2%\$CR}"
        [ -z "\$col1" ] && continue
        if [ -n "\$col2" ]; then
            sid="\$col1"
            bam_path="\$col2"
        else
            bam_path="\$col1"
            sid=\$(basename "\$bam_path" | sed -E 's/\\.(bam|cram)\$//' | sed 's/\\.md\$//')
        fi
        printf '%s\\n' "\$sid" >> ${batch_id}_sample_list.txt
        bams+=("\$bam_path")
    done < ${batch_list}

    ## Count reads across target intervals using bedtools multicov
    bedtools multicov -bams "\${bams[@]}" -bed ${targets_bed} -q 20 > ${batch_id}_exomedepth_reads.txt
    """
}

// Per-sample ExomeDepth count extraction (eliminates 20-BAM straggler walltime & batch-shift -resume cache misses)
process GEN_EXOMEDEPTH_COUNTS_PER_SAMPLE {
    tag { "${sample_id}" }
    label 'bedtools'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path targets_bed

    output:
    tuple val(sample_id), path("${sample_id}_exomedepth_reads.txt"), path("${sample_id}_sample_list.txt"), emit: sample_counts

    script:
    """
    printf '%s\\n' "${sample_id}" > ${sample_id}_sample_list.txt
    bedtools multicov -bams "${bam}" -bed ${targets_bed} -q 20 > ${sample_id}_exomedepth_reads.txt
    """
}

// Process to assemble per-batch counts into a unified cohort count matrix
process MERGE_EXOMEDEPTH_COUNTS {
    tag { "merge_counts" }
    label 'exomedepth'
    executor 'local'
    publishDir "${outdir}/out_EXOMEDEPTH", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path reads_files
    path sample_lists

    output:
    path("exomedepth_cohort_counts.txt"), emit: count_matrix
    path("cohort_sample_list.txt"),       emit: sample_list

    script:
    """
    LC_ALL=C ls -1 *_exomedepth_reads.txt | LC_ALL=C sort > reads_order.txt
    LC_ALL=C ls -1 *_sample_list.txt      | LC_ALL=C sort > slist_order.txt

    ## Concatenate sample lists in deterministic order
    while IFS= read -r f; do
        cat "\$f"
    done < slist_order.txt > cohort_sample_list.txt

    ## Build count matrix header
    header="chromosome\\tstart\\tend\\tname"
    while IFS= read -r s; do
        header="\${header}\\t\${s}"
    done < cohort_sample_list.txt

    printf '%b\\n' "\$header" > exomedepth_cohort_counts.txt

    ## Extract coordinates (cols 1-4) from first batch
    first_reads=\$(head -n 1 reads_order.txt)
    cut -f1-4 "\$first_reads" > coords.txt

    ## Extract count columns (col 5+) with zero-padded filenames and explicit array (prevents lexicographic glob reordering)
    i=0
    count_files=()
    while IFS= read -r f; do
        tmp_file=\$(printf "counts_%05d.tmp" "\$i")
        cut -f5- "\$f" > "\$tmp_file"
        count_files+=("\$tmp_file")
        i=\$((i + 1))
    done < reads_order.txt

    if [ "\${#count_files[@]}" -le 200 ]; then
        paste coords.txt "\${count_files[@]}" >> exomedepth_cohort_counts.txt
    else
        cp coords.txt merged_acc.tmp
        chunk_size=200
        total="\${#count_files[@]}"
        offset=0
        while [ "\$offset" -lt "\$total" ]; do
            chunk=( "\${count_files[@]:offset:chunk_size}" )
            paste merged_acc.tmp "\${chunk[@]}" > merged_next.tmp
            mv merged_next.tmp merged_acc.tmp
            offset=\$((offset + chunk_size))
        done
        cat merged_acc.tmp >> exomedepth_cohort_counts.txt
        rm -f merged_acc.tmp
    fi
    rm -f coords.txt counts_*.tmp reads_order.txt slist_order.txt
    """
}

// Process to run the ExomeDepth algorithm for a single target sample against the cohort matrix
process RUN_EXOMEDEPTH {
    tag { "${sample_id}" }
    label 'exomedepth'
    publishDir "${outdir}/out_EXOMEDEPTH/raw_calls", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(count_matrix)
    path ref_samples_file
    path sexinfo_file

    output:
    tuple val(sample_id), path("${sample_id}_exomedepth_cnvs.csv"), emit: sample_cnvs

    script:
    def min_corr    = (params.exomedepth_min_correlation != null) ? params.exomedepth_min_correlation : 0.97
    def trans_prob  = (params.exomedepth_transition_prob != null) ? params.exomedepth_transition_prob : 1e-4
    def ref_arg     = (ref_samples_file.name != 'NO_REF_SAMPLES_FILE') ? "${ref_samples_file}" : "NO_REF_SAMPLES_FILE"
    def sexinfo_arg = (sexinfo_file.name != 'NO_SEXINFO_FILE') ? "${sexinfo_file}" : "NO_SEXINFO_FILE"
    """
    if [ "${ref_arg}" != "NO_REF_SAMPLES_FILE" ] && [ -f "${ref_arg}" ]; then
        export EXOMEDEPTH_REFERENCE_SAMPLES="${ref_arg}"
    fi
    if [ "${sexinfo_arg}" != "NO_SEXINFO_FILE" ] && [ -f "${sexinfo_arg}" ]; then
        export EXOMEDEPTH_SEXINFO="${sexinfo_arg}"
    fi
    run_exomedepth.R \\
        ${count_matrix} \\
        ${sample_id} \\
        ${sample_id}_exomedepth_cnvs.csv \\
        ${min_corr} \\
        ${trans_prob} \\
        ${ref_arg} \\
        ${sexinfo_arg}
    """
}

// Process to convert ExomeDepth CSV calls to standard VCF format
process CONVERT_EXOMEDEPTH_TO_VCF {
    tag { "${sample_id}" }
    label 'pysam'
    publishDir "${outdir}/out_EXOMEDEPTH/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(csv_file)
    path fai_file
    path sexinfo_file

    output:
    path("${sample_id}_EXOMEDEPTH_output.vcf"), emit: vcf

    script:
    def min_bf      = (params.get('exomedepth_bf_min', null) != null) ? params.exomedepth_bf_min : (params.get('exomedepth_min_bf', null) != null ? params.exomedepth_min_bf : 10.0)
    def sexinfo_opt = (sexinfo_file.name != 'NO_SEXINFO_FILE') ? "--sexinfo ${sexinfo_file}" : ""
    """
    exomedepth_csv_to_vcf.py \\
        --input_file ${csv_file} \\
        --sample_id ${sample_id} \\
        --output_dir . \\
        --fai_file ${fai_file} \\
        --min_bf ${min_bf} \\
        ${sexinfo_opt}
    """
}

// Fused ExomeDepth CSV-to-VCF + INFO/TOOL standardisation + coordinate sort + bgzip/tabix
// (eliminates 1 BGZIP_SORT_INDEX_VCF SLURM micro-job per sample)
process CONVERT_AND_INDEX_EXOMEDEPTH_VCF {
    tag { "${sample_id}" }
    label 'pysam'
    publishDir "${outdir}/out_EXOMEDEPTH/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(csv_file)
    path fai_file
    path sexinfo_file

    output:
    path("*.raw.exomedepth.cnv.vcf.gz"),     emit: sorted_vcf
    path("*.raw.exomedepth.cnv.vcf.gz.tbi"), emit: sorted_vcf_index

    script:
    def min_bf      = (params.get('exomedepth_bf_min', null) != null) ? params.exomedepth_bf_min : (params.get('exomedepth_min_bf', null) != null ? params.exomedepth_min_bf : 10.0)
    def sexinfo_opt = (sexinfo_file.name != 'NO_SEXINFO_FILE') ? "--sexinfo ${sexinfo_file}" : ""
    def clean_sid   = sample_id.toString().replaceAll(/(?i)\.md$/, '')
    """
    exomedepth_csv_to_vcf.py \\
        --input_file ${csv_file} \\
        --sample_id ${sample_id} \\
        --output_dir . \\
        --fai_file ${fai_file} \\
        --min_bf ${min_bf} \\
        ${sexinfo_opt}

    python3 ${projectDir}/bin/standardise_vcf_pysam.py \\
        --input-vcf "${sample_id}_EXOMEDEPTH_output.vcf" \\
        --output-vcf-gz "${clean_sid}.raw.exomedepth.cnv.vcf.gz" \\
        --tool EXOMEDEPTH \\
        --sample-id "${clean_sid}"
    rm -f "${sample_id}_EXOMEDEPTH_output.vcf"
    """
}

// ================================================================================
//  EXOMEDEPTH SUB-WORKFLOW
// ================================================================================

workflow EXOMEDEPTH {
    take:
    bam_list_ch   // channel: path to file containing BAM paths (one per line)
    probes_bed_ch // channel: path to target intervals BED file
    fai_ch        // channel: path to reference FASTA index (.fai)

    main:
    // Step 1: Format target BED to 4-column BED
    PREPARE_EXOMEDEPTH_TARGETS(probes_bed_ch)

    // Step 2-3: Compute read coverage (opt-in per-sample OR right-sized batched bedtools multicov)
    if (params.get('exomedepth_per_sample_counts', false)) {
        per_sample_bams_ch = bam_list_ch
            .splitText()
            .map { line -> line.trim() }
            .filter { it.length() > 0 }
            .map { line ->
                def parts = line.split('\t')
                def sid   = (parts.size() >= 2 && parts[1]) ? parts[0].trim() : file(parts[0].trim()).name.replaceAll(/\.(bam|cram)$/, '').replaceAll(/\.md$/, '')
                def bpath = (parts.size() >= 2 && parts[1]) ? parts[1].trim() : parts[0].trim()
                def bam_f = file(bpath)
                def bai_cands = [ "${bpath}.bai", bpath.replaceAll(/\.bam$/, '.bai'), "${bpath}.crai", bpath.replaceAll(/\.cram$/, '.crai') ]
                def bai_found = bai_cands.collect { file(it) }.find { it.exists() }
                tuple(sid, bam_f, bai_found ?: [])
            }
        GEN_EXOMEDEPTH_COUNTS_PER_SAMPLE(per_sample_bams_ch, PREPARE_EXOMEDEPTH_TARGETS.out.targets_bed)
        sorted_batches_ch = GEN_EXOMEDEPTH_COUNTS_PER_SAMPLE.out.sample_counts
            .toSortedList { a, b -> a[0] <=> b[0] }
    } else {
        // Split BAM list into manageable batches
        BATCH_BAMS_EXOMEDEPTH(bam_list_ch)
        bam_batches_ch = BATCH_BAMS_EXOMEDEPTH.out.bam_batches
            .flatten()
            .map { f -> tuple(f.simpleName, f) }

        GEN_EXOMEDEPTH_COUNTS(bam_batches_ch, PREPARE_EXOMEDEPTH_TARGETS.out.targets_bed)

        // Merge batch counts deterministically (single sorted collection avoids async race)
        sorted_batches_ch = GEN_EXOMEDEPTH_COUNTS.out.batch_counts
            .toSortedList { a, b -> a[0] <=> b[0] }
    }
    reads_collected_ch = sorted_batches_ch.map { list -> list.collect { it[1] } }
    slist_collected_ch = sorted_batches_ch.map { list -> list.collect { it[2] } }

    MERGE_EXOMEDEPTH_COUNTS(reads_collected_ch, slist_collected_ch)

    // Step 5: Extract sample IDs and pair each sample with the cohort count matrix
    sample_ids_ch = MERGE_EXOMEDEPTH_COUNTS.out.sample_list
        .splitText()
        .map { it.trim() }
        .filter { it.length() > 0 }

    sample_matrix_ch = sample_ids_ch.combine(MERGE_EXOMEDEPTH_COUNTS.out.count_matrix)

    // Step 6: Run ExomeDepth in parallel across all cohort samples (wiring params.reference_samples & params.sexinfo)
    def ref_samples_path = (params.get('reference_samples', null) && file(params.reference_samples).exists())
        ? file(params.reference_samples)
        : file('NO_REF_SAMPLES_FILE')
    def sexinfo_path = (params.get('sexinfo', null) && file(params.sexinfo).exists())
        ? file(params.sexinfo)
        : file('NO_SEXINFO_FILE')
    RUN_EXOMEDEPTH(sample_matrix_ch, ref_samples_path, sexinfo_path)

    // Step 7-8: Convert CSV calls to standardised, sorted, bgzipped, tabix-indexed per-sample VCF
    if (params.get('fuse_microtasks', true)) {
        CONVERT_AND_INDEX_EXOMEDEPTH_VCF(
            RUN_EXOMEDEPTH.out.sample_cnvs,
            fai_ch,
            sexinfo_path
        )
        ch_sorted_vcf       = CONVERT_AND_INDEX_EXOMEDEPTH_VCF.out.sorted_vcf
        ch_sorted_vcf_index = CONVERT_AND_INDEX_EXOMEDEPTH_VCF.out.sorted_vcf_index
    } else {
        CONVERT_EXOMEDEPTH_TO_VCF(
            RUN_EXOMEDEPTH.out.sample_cnvs,
            fai_ch,
            sexinfo_path
        )
        BGZIP_SORT_INDEX_VCF(
            CONVERT_EXOMEDEPTH_TO_VCF.out.vcf,
            'EXOMEDEPTH',
            'out_EXOMEDEPTH'
        )
        ch_sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
        ch_sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
    }

    emit:
    sorted_vcf       = ch_sorted_vcf
    sorted_vcf_index = ch_sorted_vcf_index
}