#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: CNVkit (Copy Number Variation Toolkit for Targeted and Exome Sequencing)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & DUAL ON/OFF-TARGET FORMULATION:
 * -------------------------------------------------------------------------------------------------
 * CNVkit (Talevich et al., PLOS Comput Biol 2016) utilizes both targeted exonic regions ("on-target")
 * and non-specifically captured off-target intronic and intergenic reads ("antitargets", ~100 kb bins)
 * to infer copy number variation across the entire genome.
 *
 * Exome capture kits physically hybridize to targeted coding exons, but a substantial fraction of
 * sequenced reads (often 20% to 40%) represent off-target reads that map uniformly across introns and
 * intergenic desert regions. While individual off-target positions have very low read depth (0.1x to 2x),
 * aggregating these reads into large genomic bins (~100 kb) yields highly stable, low-variance coverage
 * estimates that act as an invaluable scaffold for broad copy number profiling.
 *
 * PIPELINE WORKFLOW & IMPLEMENTATION STAGES:
 * -------------------------------------------------------------------------------------------------
 * 1. Accessible Genome Masking (GENERATE_ACCESS):
 *    Generates an access.bed file masking non-sequenced heterochromatin, telomeres, and centromeric gaps.
 * 2. Automated Bin Sizing (AUTOBIN):
 *    Deterministically selects a representative BAM+BAI to compute optimal on-target/antitarget bin sizes.
 * 3. Dual Coverage Extraction (COVERAGE):
 *    Extracts on-target (*.targetcoverage.cnn) and antitarget (*.antitargetcoverage.cnn) read counts
 *    with explicit exit-code propagation for parallel target/antitarget workers.
 * 4. Reference Baseline Construction (CREATE_POOLED_REFERENCE / CREATE_LOO_REFERENCE):
 *    - N == 1: flat reference (no self-reference attenuation).
 *    - 2 <= N <= 15: leave-one-out per-sample reference strictly excluding the test sample.
 *    - N > 15: pooled reference built strictly from certified reference controls when provided.
 * 5. Single-Sample Normalization & Segmentation (CALL_CNV):
 *    Applies sex-aware CNV calling (--sample-sex when sexinfo is provided), producing .cnr, .cns,
 *    and .call.cns files (with .cnr emitted for downstream ML depth-ratio feature extraction).
 * 6. VCF & BED Call Export (EXPORT_RESULTS):
 *    Exports sex-aware VCF 4.2 records with reference contig headers and BED intervals.
 *
 * CRITICAL ARCHITECTURAL REQUIREMENT: WHY CNVKIT REQUIRES UN-SLICED BAMS:
 * -------------------------------------------------------------------------------------------------
 * If BAM files are sliced strictly to exonic targets (e.g., target-padded BAM slicing with +/-250 bp flanks),
 * all off-target intronic reads are physically removed. Consequently, CNVkit's antitarget bins receive 0 reads,
 * completely collapsing off-target baseline modeling and severely degrading segmentation accuracy.
 * Therefore, CNVkit is explicitly provided with UN-SLICED BAM alignments.
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_VCF } from '../common/bgzip-sort-index.nf'

// Define output directory
outdir = file(params.outdir, type: 'dir')

// =====================================================================================
// HELPER FUNCTION
// =====================================================================================
// Return true for full-cohort or large (>50 sample) runs so memory directives scale up cleanly
def is_large_run() {
    def size = params.get('test_size', -1).toInteger()
    return (size > 50 || size == -1)
}

// =====================================================================================
// PROCESSES FOR CNVKIT
// =====================================================================================

// Step 1: Identify sequence-accessible genomic intervals by excluding N-gaps and centromeres
process GENERATE_ACCESS {
    tag "Access"
    label 'cnvkit'
    publishDir "${outdir}/out_CNVKIT/reference", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path fasta

    output:
    path "access.hg38.bed", emit: access_bed

    script:
    """
    # Build reference accessibility mask used to bound antitarget binning regions
    cnvkit.py access ${fasta} -o access.hg38.bed
    """
}

// Step 2: Estimate optimal on-target and ~100 kb off-target (antitarget) bin sizes from a representative BAM
process AUTOBIN {
    tag "Autobin"
    label 'cnvkit'
    publishDir "${outdir}/out_CNVKIT/reference", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path fasta
    path targets
    path access
    path refflat
    tuple path(bam), path(bai)

    output:
    path "*.target.bed", emit: target_bed
    path "*.antitarget.bed", emit: antitarget_bed

    script:
    """
    # Copy symlinked BAI locally before touching mtime so upstream source indices are never mutated
    if [ -e "${bai}" ] && [ "${bai.name}" != "NO_BAI" ]; then
        if [ -L "${bai}" ]; then
            real_bai=\$(readlink -f "${bai}")
            rm -f "${bai}"
            cp "\$real_bai" "${bai}"
        fi
        touch "${bai}"
    fi
    # Compute gene-annotated target and off-target bin definitions
    cnvkit.py autobin -t ${targets} -g ${access} --fasta ${fasta} --annotate ${refflat} --short-names ${bam}
    """
}

// Step 3: Collect per-sample on-target and antitarget read depth in parallel with explicit exit checks
process COVERAGE {
    tag "$sample_id"
    label 'cnvkit'
    memory { is_large_run() ? '16 GB' : '8 GB' }

    input:
    tuple val(sample_id), path(bam), path(bai)
    path target_bed
    path antitarget_bed

    output:
    tuple val(sample_id), path("${sample_id}.targetcoverage.cnn"), emit: target_cov
    tuple val(sample_id), path("${sample_id}.antitargetcoverage.cnn"), emit: antitarget_cov

    script:
    """
    # Copy symlinked index locally so timestamp is newer than BAM without mutating upstream target or deleting copy-staged files
    if [ -L "${bai}" ]; then
        real_bai=\$(readlink -f "${bai}")
        rm -f "${bai}"
        cp "\$real_bai" "${bai}"
    fi
    [ -e "${bai}" ] && touch "${bai}"

    # Run target and antitarget coverage collection in parallel with explicit PID exit-status checking
    cnvkit.py coverage "${bam}" "${target_bed}" -o "${sample_id}.targetcoverage.cnn" -p 2 &
    pid_target=\$!
    cnvkit.py coverage "${bam}" "${antitarget_bed}" -o "${sample_id}.antitargetcoverage.cnn" -p 2 &
    pid_anti=\$!

    rc_target=0
    rc_anti=0
    wait "\$pid_target" || rc_target=\$?
    wait "\$pid_anti"   || rc_anti=\$?
    if [ "\$rc_target" -ne 0 ] || [ "\$rc_anti" -ne 0 ]; then
        echo "[CNVKIT COVERAGE ERROR] sample=${sample_id} target_rc=\$rc_target antitarget_rc=\$rc_anti" >&2
        exit 1
    fi
    """
}

// Step 4B: Build a flat reference (N == 1 singleton) or cohort-pooled GC/edge-bias reference (N > 15)
process CREATE_POOLED_REFERENCE {
    tag "Pooled_Ref"
    label 'cnvkit'
    publishDir "${outdir}/out_CNVKIT/reference", mode: params.get('publish_dir_mode', 'copy'), overwrite: true
    memory { is_large_run() ? '64 GB' : '24 GB' }

    input:
    path fasta
    path target_bed
    path antitarget_bed
    val is_singleton
    path covs

    output:
    path "pooled_reference.cnn", emit: ref_cnn

    script:
    if (is_singleton) {
        """
        # Singleton cohort (N == 1): build a flat reference to avoid 100% self-reference signal cancellation
        cnvkit.py reference --fasta "${fasta}" -t "${target_bed}" -a "${antitarget_bed}" -o pooled_reference.cnn
        """
    } else {
        """
        # Pool target and antitarget coverage across certified controls (or full cohort) into baseline .cnn
        cnvkit.py reference *.cnn --fasta "${fasta}" -o pooled_reference.cnn
        """
    }
}

// Step 4A: Build a per-sample leave-one-out reference baseline for small cohorts (2 <= N <= 15)
process CREATE_LOO_REFERENCE {
    tag "LOO_Ref_${sample_id}"
    label 'cnvkit'
    memory { is_large_run() ? '32 GB' : '16 GB' }

    input:
    tuple val(sample_id), path(ref_covs)
    path fasta

    output:
    tuple val(sample_id), path("${sample_id}.loo_reference.cnn"), emit: ref_cnn

    script:
    """
    # Leave-one-out reference for small cohorts (2 <= N <= 15): strictly excludes test sample ${sample_id}
    cnvkit.py reference *.cnn --fasta "${fasta}" -o "${sample_id}.loo_reference.cnn"
    """
}

// Step 5: Normalise log2 ratios (fix), run CBS segmentation (segment), call integer copy states, and plot QC
process CALL_CNV {
    tag "$sample_id"
    label 'cnvkit'
    publishDir "${outdir}/out_CNVKIT/calls/${sample_id}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(t_cov), path(t_anticov), path(reference)
    path sexinfo_file

    output:
    tuple val(sample_id), path("${sample_id}.cnr"), path("${sample_id}.cns"), path("${sample_id}.call.cns"), emit: results
    tuple val(sample_id), path("${sample_id}.cnr"), emit: cnr
    path "*.pdf"

    script:
    """
    # Resolve optional sample sex metadata for sex-aware allosomal copy-number calling
    sex_flag=""
    if [ "${sexinfo_file.name}" != "NO_SEXINFO_FILE" ] && [ -f "${sexinfo_file}" ]; then
        raw_sex=\$(awk -v sid="${sample_id}" '
            {
                gsub(/\\r\$/, "");
                if (\$0 ~ /^[[:space:]]*#/ || NF < 2) next;
                if (\$1 == sid) { print toupper(\$2); exit }
            }' "${sexinfo_file}")
        case "\$raw_sex" in
            M|MALE|1|XY)   sex_flag="--sample-sex male" ;;
            F|FEMALE|2|XX) sex_flag="--sample-sex female" ;;
        esac
    fi

    # Normalise bias-corrected log2 ratios (.cnr), segment (.cns), call integer CN (.call.cns), and render diagnostic PDFs
    cnvkit.py fix "${t_cov}" "${t_anticov}" "${reference}" -o "${sample_id}.cnr"
    cnvkit.py segment "${sample_id}.cnr" -o "${sample_id}.cns" -p ${task.cpus}
    cnvkit.py call "${sample_id}.cns" \$sex_flag -o "${sample_id}.call.cns"
    cnvkit.py scatter "${sample_id}.cnr" -s "${sample_id}.cns" -o "${sample_id}-scatter.pdf"
    cnvkit.py diagram "${sample_id}.cnr" -s "${sample_id}.cns" -o "${sample_id}-diagram.pdf"
    """
}

// Step 6 (unfused): Export sex-aware CNVkit VCF 4.2 with reference ##contig headers and BED intervals
process EXPORT_RESULTS {
    tag "$sample_id"
    label 'cnvkit'
    publishDir "${outdir}/out_CNVKIT/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true, pattern: "*.bed"

    input:
    tuple val(sample_id), path(cnr), path(cns), path(call_cns)
    path fasta_fai
    path sexinfo_file

    output:
    path("${sample_id}_CNVKIT_output.vcf"), emit: vcf
    path("${sample_id}_calls.bed"), emit: bed

    script:
    """
    # Match sample sex from optional sexinfo TSV so exported VCF genotypes reflect allosome ploidy
    sex_flag=""
    if [ "${sexinfo_file.name}" != "NO_SEXINFO_FILE" ] && [ -f "${sexinfo_file}" ]; then
        raw_sex=\$(awk -v sid="${sample_id}" '
            {
                gsub(/\\r\$/, "");
                if (\$0 ~ /^[[:space:]]*#/ || NF < 2) next;
                if (\$1 == sid) { print toupper(\$2); exit }
            }' "${sexinfo_file}")
        case "\$raw_sex" in
            M|MALE|1|XY)   sex_flag="--sample-sex male" ;;
            F|FEMALE|2|XX) sex_flag="--sample-sex female" ;;
        esac
    fi

    # Export raw CNVkit results with sex-aware ploidy handling
    cnvkit.py export vcf "${call_cns}" -i "${sample_id}" \$sex_flag -o temp.vcf
    cnvkit.py export bed "${call_cns}" -i "${sample_id}" -o "${sample_id}_calls.bed"

    # Generate contig headers from the FAI file
    awk '{printf("##contig=<ID=%s,length=%s>\\n", \$1, \$2)}' "${fasta_fai}" > contigs.hdr

    # Inject the contig headers right after the ##fileformat line in the VCF
    sed -e '/##fileformat/r contigs.hdr' temp.vcf > "${sample_id}_CNVKIT_output.vcf"
    rm -f temp.vcf contigs.hdr
    """
}

// Fused CNVkit VCF/BED export + INFO/TOOL standardisation + coordinate sort + bgzip/tabix
// (eliminates 1 BGZIP_SORT_INDEX_VCF SLURM micro-job per sample inside the existing cnvkit image)
process EXPORT_AND_INDEX_CNVKIT_RESULTS {
    tag "$sample_id"
    label 'cnvkit'
    publishDir "${outdir}/out_CNVKIT/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(cnr), path(cns), path(call_cns)
    path fasta_fai
    path sexinfo_file

    output:
    path("*.raw.cnvkit.cnv.vcf.gz"),     emit: sorted_vcf
    path("*.raw.cnvkit.cnv.vcf.gz.tbi"), emit: sorted_vcf_index
    path("${sample_id}_calls.bed"),      emit: bed

    script:
    def clean_sid = sample_id.toString().replaceAll(/(?i)\.md$/, '')
    """
    # Resolve optional sample sex metadata for sex-aware VCF export
    sex_flag=""
    if [ "${sexinfo_file.name}" != "NO_SEXINFO_FILE" ] && [ -f "${sexinfo_file}" ]; then
        raw_sex=\$(awk -v sid="${sample_id}" '
            {
                gsub(/\\r\$/, "");
                if (\$0 ~ /^[[:space:]]*#/ || NF < 2) next;
                if (\$1 == sid) { print toupper(\$2); exit }
            }' "${sexinfo_file}")
        case "\$raw_sex" in
            M|MALE|1|XY)   sex_flag="--sample-sex male" ;;
            F|FEMALE|2|XX) sex_flag="--sample-sex female" ;;
        esac
    fi

    # Export VCF and BED intervals and inject reference ##contig lines from FASTA .fai
    cnvkit.py export vcf "${call_cns}" -i "${sample_id}" \$sex_flag -o temp.vcf
    cnvkit.py export bed "${call_cns}" -i "${sample_id}" -o "${sample_id}_calls.bed"

    awk '{printf("##contig=<ID=%s,length=%s>\\n", \$1, \$2)}' "${fasta_fai}" > contigs.hdr
    sed -e '/##fileformat/r contigs.hdr' temp.vcf > "${sample_id}_CNVKIT_output.vcf"
    rm -f temp.vcf contigs.hdr

    # Standardise INFO/TOOL=CNVkit, coordinate-sort, BGZF-compress, and tabix-index in one task
    python3 ${projectDir}/bin/standardise_vcf_pysam.py \\
        --input-vcf "${sample_id}_CNVKIT_output.vcf" \\
        --output-vcf-gz "${clean_sid}.raw.cnvkit.cnv.vcf.gz" \\
        --tool CNVkit \\
        --sample-id "${clean_sid}"
    rm -f "${sample_id}_CNVKIT_output.vcf"
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

/**
 * End-to-end CNVkit caller subworkflow for unsliced exome BAM alignments.
 * Executes accessible-genome masking, deterministic autobinning, parallel on/off-target
 * coverage extraction, anti-self-attenuation reference construction (flat / LOO / pooled),
 * sex-aware CBS calling, and standardised BGZF/tabix VCF export while emitting `.cnr`
 * depth-ratio profiles for downstream Phase 4 ML feature extraction.
 */
workflow CNVKIT {
    take:
    bam_ch              // channel: tuple(sample_id, bam, bai)
    fasta_ch            // path: reference FASTA
    targets_ch          // path: target BED file
    refflat_ch          // path: refFlat annotation file
    bam_for_autobin_ch  // path: legacy compatibility slot (autobin BAM+BAI is derived deterministically from bam_ch)

    main:
    def ref_set = (params.get('reference_samples', null) && file(params.reference_samples).exists())
        ? (file(params.reference_samples).readLines().collect { it.trim() }.findAll { it } as Set)
        : ([] as Set)

    def sexinfo_path = (params.get('sexinfo', null) && file(params.sexinfo).exists())
        ? file(params.sexinfo)
        : file('NO_SEXINFO_FILE')

    // Step 1: Generate accessible regions from the reference genome
    GENERATE_ACCESS(fasta_ch)

    // Step 2: Deterministically select representative BAM+BAI for autobin (preferring certified reference pool)
    autobin_bam_bai_ch = bam_ch
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { sorted_bams ->
            def preferred = ref_set ? sorted_bams.find { sid, bam, bai -> ref_set.contains(sid) } : null
            def chosen = preferred ?: sorted_bams[0]
            tuple(chosen[1], chosen[2])
        }

    AUTOBIN(fasta_ch, targets_ch, GENERATE_ACCESS.out.access_bed, refflat_ch, autobin_bam_bai_ch)

    // Step 3: Calculate target and antitarget coverage per sample
    COVERAGE(bam_ch, AUTOBIN.out.target_bed, AUTOBIN.out.antitarget_bed)

    // Step 4: Construct reference baseline with anti-self-attenuation routing:
    //   - N == 1: flat reference
    //   - 2 <= N <= 15: leave-one-out per-sample reference excluding test sample
    //   - N > 15: pooled reference (preferring certified ref_set when >= 2 controls match)
    paired_covs_ch = COVERAGE.out.target_cov
        .join(COVERAGE.out.antitarget_cov, by: 0, failOnMismatch: true)

    cohort_covs_ch = paired_covs_ch
        .toSortedList { a, b -> a[0] <=> b[0] }
        .branch { list ->
            loo:    list.size() >= 2 && list.size() <= 15
            pooled: true
        }

    // 4A: Leave-one-out reference path (2 <= N <= 15)
    loo_inputs_ch = cohort_covs_ch.loo.flatMap { all_samples ->
        all_samples.collect { sid, t_cov, a_cov ->
            def cert_others = ref_set ? all_samples.findAll { s, t, a -> s != sid && ref_set.contains(s) } : []
            def ref_pool = (cert_others.size() >= 2) ? cert_others : all_samples.findAll { s, t, a -> s != sid }
            def cov_files = ref_pool.collectMany { s, t, a -> [t, a] }
            tuple(sid, cov_files)
        }
    }
    CREATE_LOO_REFERENCE(loo_inputs_ch, fasta_ch)

    loo_call_in_ch = paired_covs_ch
        .join(CREATE_LOO_REFERENCE.out.ref_cnn, by: 0)

    // 4B: Singleton flat reference (N == 1) or pooled cohort reference (N > 15)
    pooled_flag_ch = cohort_covs_ch.pooled.map { all_samples -> all_samples.size() == 1 }
    pooled_covs_ch = cohort_covs_ch.pooled.map { all_samples ->
        def matched = ref_set ? all_samples.findAll { s, t, a -> ref_set.contains(s) } : []
        def selected = (matched.size() >= 2) ? matched : all_samples
        selected.collectMany { s, t, a -> [t, a] }
    }
    CREATE_POOLED_REFERENCE(
        fasta_ch,
        AUTOBIN.out.target_bed,
        AUTOBIN.out.antitarget_bed,
        pooled_flag_ch,
        pooled_covs_ch
    )

    pooled_call_in_ch = cohort_covs_ch.pooled
        .flatMap { all_samples -> all_samples }
        .combine(CREATE_POOLED_REFERENCE.out.ref_cnn)

    // Step 5: Call CNVs per sample using its assigned reference (.cnn)
    call_cnv_in_ch = loo_call_in_ch.mix(pooled_call_in_ch)
    CALL_CNV(call_cnv_in_ch, sexinfo_path)

    // Step 6: Export CNV results as VCF and BED per sample (honoring params.fai when explicitly provided)
    fasta_fai_ch = (params.get('fai', null) && file(params.fai).exists())
        ? Channel.value(file(params.fai))
        : (fasta_ch instanceof java.nio.file.Path
            ? Channel.value(file("${fasta_ch}.fai"))
            : fasta_ch.map { f -> file("${f}.fai") })

    if (params.get('fuse_microtasks', true)) {
        EXPORT_AND_INDEX_CNVKIT_RESULTS(CALL_CNV.out.results, fasta_fai_ch, sexinfo_path)
        ch_sorted_vcf       = EXPORT_AND_INDEX_CNVKIT_RESULTS.out.sorted_vcf
        ch_sorted_vcf_index = EXPORT_AND_INDEX_CNVKIT_RESULTS.out.sorted_vcf_index
        ch_bed              = EXPORT_AND_INDEX_CNVKIT_RESULTS.out.bed
    } else {
        EXPORT_RESULTS(CALL_CNV.out.results, fasta_fai_ch, sexinfo_path)
        BGZIP_SORT_INDEX_VCF(EXPORT_RESULTS.out.vcf, 'CNVkit', 'out_CNVKIT')
        ch_sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
        ch_sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
        ch_bed              = EXPORT_RESULTS.out.bed
    }

    emit:
    target_cov       = COVERAGE.out.target_cov
    cnr              = CALL_CNV.out.cnr
    sorted_vcf       = ch_sorted_vcf
    sorted_vcf_index = ch_sorted_vcf_index
    bed              = ch_bed
}
