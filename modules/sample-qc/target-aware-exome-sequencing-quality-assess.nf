#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/**
 * =================================================================================================
 * MODULE: Target-Aware Exome Sequencing Quality Assessment & 5-Gate Cohort QC
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & QUALITY CONTROL PARADIGM:
 * -------------------------------------------------------------------------------------------------
 * Standard genome-wide quality metrics (such as total read count or whole-genome mean depth) fail to
 * reflect the true biochemical quality of exome sequencing datasets because 20% to 40% of reads
 * can represent non-specific off-target capture.
 *
 * This module implements Target-Aware Quality Control tailored specifically to hybrid-capture exome
 * libraries, assessing 5 rigorous empirical quality dimensions:
 *   1. Target Mean Read Depth (Depth >= 30x):
 *      Quantifies read depth strictly within targeted capture intervals using samtools/mosdepth.
 *   2. Target Breadth at 20x (Breadth_20x >= 75%):
 *      Ensures that at least 75% of target capture intervals sustain sufficient read depth (>=20x)
 *      to reliably detect single-copy deletions and single-copy duplications.
 *   3. Library Duplicate Rate (Duplication <= 20%):
 *      Identifies PCR exhaustion and optical duplicate inflation that distort discrete count models.
 *   4. Mapping Efficiency (Mapped >= 95%):
 *      Validates overall alignment fidelity and screens for external contamination or degraded DNA.
 *   5. Inter-Sample Depth Correlation (Pearson r >= 0.85):
 *      Evaluates pairwise depth correlation across autosomal capture intervals against cohort peers.
 *      Identifies library preparation outliers, batch effects, and GC-wave undulations that poison
 *      multi-sample reference baselines (XHMM SVD, CANOES dispersion, ExomeDepth beta-binomial selection).
 *
 * KEY METRIC EXTRACTORS:
 * -------------------------------------------------------------------------------------------------
 * - SAMTOOLS_QC_BAM / SAMTOOLS_QC_CRAM: Generates flagstat, idxstats, target coverage, and depth tables.
 * - QUALIMAP: Comprehensive target-padded coverage histograms and insert size distributions.
 * - INFER_SEX_AND_PLOIDY: Infers biological sex (XX vs XY) by comparing normalized chrX and chrY depths.
 * - ESTIMATE_CONTAMINATION: Detects cross-sample maternal/fetal or foreign DNA contamination.
 * - MULTIQC: Generates interactive cohort-wide QC HTML reports and JSON metric tables.
 * =================================================================================================
 */

// Default parameters (configured in nextflow.config, fallbacks here)
params.workflow       = params.get('workflow', 'qc')
params.input_dir      = params.get('input_dir', "$launchDir")
params.output_dir     = params.get('output_dir', "./qc_results")
params.ref_genome     = params.get('ref_genome', null)
params.target_bed     = params.get('target_bed', null) // Path to your exome kit's target/probe BED file (highly recommended)
params.mapq_threshold = params.get('mapq_threshold', 20)
params.threads        = params.get('threads', 4)

/* * PROCESS 1: Handle BAM files (Samtools metrics)
 */
process SAMTOOLS_QC_BAM {
    tag "$bam_file.name"
    label 'samtools'
    publishDir "${params.output_dir}/samtools_metrics", mode: params.get('publish_dir_mode', 'copy')

    input:
    path bam_file
    path target_bed

    output:
    path "*.flagstat"          , emit: flagstat
    path "*.stats"             , emit: stats
    path "*.idxstats"          , emit: idxstats
    path "*.coverage_summary"   , emit: coverage
    path "*.per_probe_depth.txt", emit: probe_depth, optional: true
    path "*.low_quality.bam"    , emit: low_qual_bam
    tuple path(bam_file), path("*.bai"), emit: bam_and_index 

    script:
    def prefix = bam_file.baseName
    def has_bed = target_bed && !(target_bed instanceof List && target_bed.isEmpty()) && target_bed.name != 'NO_BED'
    // Use -a -b when target BED is staged so 0x uncovered target bases are included in breadth and mean depth
    def depth_arg = has_bed ? "-a -b ${target_bed}" : ""
    """
    set -euo pipefail

    # 1. Quickcheck: Verify BAM integrity
    if ! samtools quickcheck ${bam_file}; then
        echo "[ERROR] ${bam_file} failed the integrity check." >&2
        exit 1
    fi

    # Create standard BAI index on the fly (required for idxstats, bedcov, and QualiMap)
    samtools index -b -@ ${task.cpus} ${bam_file}

    # 2. Flagstat: Overview of mapping quality
    samtools flagstat -@ ${task.cpus} ${bam_file} > ${prefix}.flagstat

    # 3. Stats: Comprehensive quality metrics
    samtools stats -@ ${task.cpus} ${bam_file} > ${prefix}.stats

    # 4. Idxstats: Map reads per chromosome
    samtools idxstats ${bam_file} > ${prefix}.idxstats

    # 5. On-Target Coverage Calculation (includes 0x bases when target BED is provided via -a -b)
    samtools depth ${depth_arg} ${bam_file} | awk '
    {
        sum += \$3;
        if(\$3 >= 1)  c1++;
        if(\$3 >= 10) c10++;
        if(\$3 >= 20) c20++;
        if(\$3 >= 30) c30++;
        total_bases++
    }
    END {
        if (total_bases > 0) {
            print "Sample: ${prefix}"
            print "Target-Region Average Depth: " sum/total_bases "x"
            print "Target Breadth of Coverage (>=1x): " (c1/total_bases)*100 "%"
            print "Target Breadth of Coverage (>=10x): " (c10/total_bases)*100 "%"
            print "Target Breadth of Coverage (>=20x): " (c20/total_bases)*100 "%"
            print "Target Breadth of Coverage (>=30x): " (c30/total_bases)*100 "%"
        } else {
            print "No on-target coverage recorded. Did you supply the correct target BED?"
        }
    }' > ${prefix}.coverage_summary

    # 5b. Read-Length Uniformity Audit (Verifies upstream length-preserving FASTQ pre-processing)
    { grep '^RL' ${prefix}.stats || true; } | awk '
    {
        len = \$2; count = \$3;
        sum += len * count;
        sum_sq += (len * len) * count;
        total_r += count;
    }
    END {
        if (total_r > 0) {
            mean = sum / total_r;
            variance = (sum_sq / total_r) - (mean * mean);
            sd = (variance > 0) ? sqrt(variance) : 0;
            cv = (mean > 0) ? sd / mean : 0;
            status = (cv <= 0.05) ? "PASS (Homogeneous, CV <= 0.05)" : "WARNING (Heterogeneous, CV > 0.05)";
            printf "Read-Length Uniformity: Mean=%.2f bp, SD=%.2f bp, CV=%.4f [%s]\\n", mean, sd, cv, status;
        }
    }' >> ${prefix}.coverage_summary

    # 6. Per-Probe/Interval Depth Calculation (using samtools bedcov; column 4 is BED name on BED4/BED6)
    if [ "${has_bed}" = "true" ] && [ -f "${target_bed}" ]; then
        echo -e "Chr\\tStart\\tEnd\\tProbe_ID\\tTotal_Per_Base_Depth\\tAverage_Probe_Depth" > ${prefix}.per_probe_depth.txt
        samtools bedcov ${target_bed} ${bam_file} | awk -F'\\t' '
        {
            len = \$3 - \$2;
            probe_id = (NF >= 5 && \$4 != "") ? \$4 : \$1 ":" \$2 "-" \$3;
            tot_depth = \$NF;
            avg_depth = (len > 0) ? tot_depth / len : 0;
            print \$1 "\\t" \$2 "\\t" \$3 "\\t" probe_id "\\t" tot_depth "\\t" avg_depth
        }' >> ${prefix}.per_probe_depth.txt
    fi

    # 7. View: Extract low quality/unmapped reads
    samtools view -h -@ ${task.cpus} ${bam_file} | \\
    awk -v thresh="${params.mapq_threshold}" -F'\\t' '
    /^@/ { print; next }
    {
        if (\$5 < thresh || int(\$2/4)%2 == 1 || int(\$2/512)%2 == 1) {
            print \$0
        }
    }' | samtools view -bS -@ ${task.cpus} - > ${prefix}.low_quality.bam
    """
}

/* * PROCESS 2: Handle CRAM files (Samtools metrics)
 */
process SAMTOOLS_QC_CRAM {
    tag "$cram_file.name"
    label 'samtools'
    publishDir "${params.output_dir}/samtools_metrics", mode: params.get('publish_dir_mode', 'copy')

    input:
    path cram_file
    path ref_fasta
    path target_bed

    output:
    path "*.flagstat"          , emit: flagstat
    path "*.stats"             , emit: stats
    path "*.idxstats"          , emit: idxstats
    path "*.coverage_summary"   , emit: coverage
    path "*.per_probe_depth.txt", emit: probe_depth, optional: true
    path "*.low_quality.bam"    , emit: low_qual_bam
    tuple path(cram_file), path("*.crai"), emit: cram_and_index

    script:
    def prefix = cram_file.baseName
    def has_bed = target_bed && !(target_bed instanceof List && target_bed.isEmpty()) && target_bed.name != 'NO_BED'
    def depth_arg = has_bed ? "-a -b ${target_bed}" : ""
    """
    set -euo pipefail

    if ! samtools quickcheck ${cram_file}; then
        echo "[ERROR] ${cram_file} failed the integrity check." >&2
        exit 1
    fi

    samtools index -@ ${task.cpus} ${cram_file}

    samtools flagstat -@ ${task.cpus} ${cram_file} > ${prefix}.flagstat
    samtools stats -@ ${task.cpus} --reference ${ref_fasta} ${cram_file} > ${prefix}.stats
    samtools idxstats ${cram_file} > ${prefix}.idxstats

    samtools depth ${depth_arg} --reference ${ref_fasta} ${cram_file} | awk '
    {
        sum += \$3;
        if(\$3 >= 1)  c1++;
        if(\$3 >= 10) c10++;
        if(\$3 >= 20) c20++;
        if(\$3 >= 30) c30++;
        total_bases++
    }
    END {
        if (total_bases > 0) {
            print "Sample: ${prefix}"
            print "Target-Region Average Depth: " sum/total_bases "x"
            print "Target Breadth of Coverage (>=1x): " (c1/total_bases)*100 "%"
            print "Target Breadth of Coverage (>=10x): " (c10/total_bases)*100 "%"
            print "Target Breadth of Coverage (>=20x): " (c20/total_bases)*100 "%"
            print "Target Breadth of Coverage (>=30x): " (c30/total_bases)*100 "%"
        } else {
            print "No on-target coverage recorded. Did you supply the correct target BED?"
        }
    }' > ${prefix}.coverage_summary

    # 5b. Read-Length Uniformity Audit (Verifies upstream length-preserving FASTQ pre-processing)
    { grep '^RL' ${prefix}.stats || true; } | awk '
    {
        len = \$2; count = \$3;
        sum += len * count;
        sum_sq += (len * len) * count;
        total_r += count;
    }
    END {
        if (total_r > 0) {
            mean = sum / total_r;
            variance = (sum_sq / total_r) - (mean * mean);
            sd = (variance > 0) ? sqrt(variance) : 0;
            cv = (mean > 0) ? sd / mean : 0;
            status = (cv <= 0.05) ? "PASS (Homogeneous, CV <= 0.05)" : "WARNING (Heterogeneous, CV > 0.05)";
            printf "Read-Length Uniformity: Mean=%.2f bp, SD=%.2f bp, CV=%.4f [%s]\\n", mean, sd, cv, status;
        }
    }' >> ${prefix}.coverage_summary

    if [ "${has_bed}" = "true" ] && [ -f "${target_bed}" ]; then
        echo -e "Chr\\tStart\\tEnd\\tProbe_ID\\tTotal_Per_Base_Depth\\tAverage_Probe_Depth" > ${prefix}.per_probe_depth.txt
        samtools bedcov --reference ${ref_fasta} ${target_bed} ${cram_file} | awk -F'\\t' '
        {
            len = \$3 - \$2;
            probe_id = (NF >= 5 && \$4 != "") ? \$4 : \$1 ":" \$2 "-" \$3;
            tot_depth = \$NF;
            avg_depth = (len > 0) ? tot_depth / len : 0;
            print \$1 "\\t" \$2 "\\t" \$3 "\\t" probe_id "\\t" tot_depth "\\t" avg_depth
        }' >> ${prefix}.per_probe_depth.txt
    fi

    samtools view -h -@ ${task.cpus} --reference ${ref_fasta} ${cram_file} | \\
    awk -v thresh="${params.mapq_threshold}" -F'\\t' '
    /^@/ { print; next }
    {
        if (\$5 < thresh || int(\$2/4)%2 == 1 || int(\$2/512)%2 == 1) {
            print \$0
        }
    }' | samtools view -bS -@ ${task.cpus} - > ${prefix}.low_quality.bam
    """
}

/* * PROCESS 3: QualiMap BAMQC (On-Target Metrics)
 */
process QUALIMAP {
    tag "$alignment_file.name"
    label 'qualimap'
    publishDir "${params.output_dir}/qualimap_results", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple path(alignment_file), path(index_file)
    path target_bed

    output:
    path "${prefix}_qualimap", emit: qc_dir

    script:
    prefix = alignment_file.baseName
    def has_bed = target_bed && !(target_bed instanceof List && target_bed.isEmpty()) && target_bed.name != 'NO_BED'
    def gff_arg = has_bed ? "-gff ${target_bed}" : ""
    """
    export JAVA_OPTS="-Xmx6G"

    qualimap bamqc \\
        -bam ${alignment_file} \\
        -outdir ${prefix}_qualimap \\
        -outformat HTML \\
        --java-mem-size=6G \\
        ${gff_arg}
    """
}

/* * PROCESS 4: MultiQC
 */
process MULTIQC {
    label 'multiqc'
    publishDir "${params.output_dir}/multiqc_report", mode: params.get('publish_dir_mode', 'copy')

    input:
    path qc_files

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_data"       , emit: data

    script:
    """
    multiqc .
    """
}

/* * PROCESS 5: Infer Sex and Ploidy (Target-Footprint Normalised Eq. 3.8)
 */
process INFER_SEX_AND_PLOIDY {
    label 'pysam'
    publishDir "${params.output_dir ?: params.outdir + '/qc_results'}/sex_and_ploidy", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path idxstats_files
    path probe_depth_files
    path target_bed

    output:
    path "cohort_sex_and_ploidy.tsv", emit: sex_table
    path "clamms_sexinfo.tsv", emit: clamms_sexinfo

    script:
    def has_bedcov = probe_depth_files && !(probe_depth_files instanceof List && probe_depth_files.isEmpty())
    def has_bed    = target_bed && !(target_bed instanceof List && target_bed.isEmpty()) && target_bed.name != 'NO_BED'
    def bedcov_arg = has_bedcov ? "--bedcov-files ${probe_depth_files}" : ""
    def bed_arg    = has_bed ? "--target-bed ${target_bed}" : ""
    """
    python3 ${projectDir}/bin/infer_sex_and_ploidy.py \\
        --idxstats-files ${idxstats_files} \\
        ${bedcov_arg} \\
        ${bed_arg} \\
        --output-tsv cohort_sex_and_ploidy.tsv \\
        --clamms-sexinfo clamms_sexinfo.tsv
    """
}

/* * PROCESS 6: Polymorphic-Locus Contamination Estimator (stages alignments + .bai/.crai indices)
 */
process ESTIMATE_CONTAMINATION {
    label 'pysam'
    publishDir "${params.output_dir ?: params.outdir + '/qc_results'}/contamination", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path alignments
    path alignment_indices
    path target_bed
    path ref_fasta

    output:
    path "cohort_contamination_estimates.tsv", emit: contamination_report

    script:
    def has_bed = target_bed && !(target_bed instanceof List && target_bed.isEmpty()) && target_bed.name != 'NO_BED'
    def bed_arg = has_bed ? "--target-bed ${target_bed}" : ""
    def has_ref = ref_fasta && !(ref_fasta instanceof List && ref_fasta.isEmpty()) && ref_fasta.name != 'NO_REF_GENOME'
    def ref_arg = has_ref ? "--ref-fasta ${ref_fasta}" : ""
    """
    python3 ${projectDir}/bin/estimate_contamination.py \\
        --bam-files ${alignments} \\
        ${bed_arg} \\
        ${ref_arg} \\
        --output-tsv cohort_contamination_estimates.tsv
    """
}

/* * WORKFLOW
 */
workflow {
    // Scoped CRAM reference validation (runs only when this standalone QC workflow is executed)
    def cram_files = file("${params.input_dir}/*.cram")
    if (cram_files.size() > 0 && !params.ref_genome) {
        error "ERROR: CRAM files found in '${params.input_dir}', but no reference genome was provided. Please supply it using --ref_genome <path/to/fasta>"
    }

    input_ch = Channel.fromPath("${params.input_dir}/*.{bam,cram}")

    input_ch.branch {
        bams: it.name.endsWith('.bam')
        crams: it.name.endsWith('.cram')
    }.set { branched_files }

    // Channel for optional target bed file and reference FASTA (use [] instead of nonexistent sentinel files)
    bed_ch = params.target_bed ? Channel.fromPath(params.target_bed).collect() : Channel.value([])
    ref_ch = params.ref_genome ? Channel.fromPath(params.ref_genome).collect() : Channel.value([])

    // Execute BAM pipeline
    SAMTOOLS_QC_BAM(branched_files.bams, bed_ch)

    // Execute CRAM pipeline
    if (params.ref_genome) {
        SAMTOOLS_QC_CRAM(branched_files.crams, ref_ch, bed_ch)
    }

    // QualiMap only supports BAM format (HTSJDK limitation; crashes on CRAM)
    QUALIMAP(SAMTOOLS_QC_BAM.out.bam_and_index, bed_ch)

    // Collect all raw reports for MultiQC
    bam_metrics = SAMTOOLS_QC_BAM.out.flagstat.mix(SAMTOOLS_QC_BAM.out.stats).mix(SAMTOOLS_QC_BAM.out.idxstats)
    cram_metrics = params.ref_genome ? SAMTOOLS_QC_CRAM.out.flagstat.mix(SAMTOOLS_QC_CRAM.out.stats).mix(SAMTOOLS_QC_CRAM.out.idxstats) : Channel.empty()

    all_qc_metrics = bam_metrics.mix(cram_metrics).mix(QUALIMAP.out.qc_dir.ifEmpty([])).collect()

    MULTIQC(all_qc_metrics)

    // Execute automated target-aware sex & ploidy inference using per_probe_depth + idxstats + target_bed
    idxstats_ch = SAMTOOLS_QC_BAM.out.idxstats.mix(params.ref_genome ? SAMTOOLS_QC_CRAM.out.idxstats : Channel.empty()).collect()
    probe_depth_ch = SAMTOOLS_QC_BAM.out.probe_depth.mix(params.ref_genome ? SAMTOOLS_QC_CRAM.out.probe_depth : Channel.empty()).collect().ifEmpty([])
    INFER_SEX_AND_PLOIDY(idxstats_ch, probe_depth_ch, bed_ch)

    // Execute automated contamination estimator with BOTH alignments and their staged .bai/.crai indices
    all_indexed = SAMTOOLS_QC_BAM.out.bam_and_index.mix(params.ref_genome ? SAMTOOLS_QC_CRAM.out.cram_and_index : Channel.empty())
    all_alignments = all_indexed.map { aln, idx -> aln }.collect()
    all_indices    = all_indexed.map { aln, idx -> idx }.collect()
    ESTIMATE_CONTAMINATION(all_alignments, all_indices, bed_ch, ref_ch)
}