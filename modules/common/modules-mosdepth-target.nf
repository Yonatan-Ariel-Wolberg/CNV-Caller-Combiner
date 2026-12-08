#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// PROCESS: RUN_MOSDEPTH (Base-level regions coverage extraction)
// =====================================================================================
process RUN_MOSDEPTH {
    label 'mosdepth'
    cpus 4
    memory '24 GB'
    maxForks 10
    
    input:
    tuple val(sample), path(bam), path(bai)
    path fasta
    path fasta_fai
    path bed

    output:
    path "${sample}.regions.bed.gz", emit: usable_beds
    
    script:
    """
    mosdepth --threads ${task.cpus} \\
             --fasta ${fasta} \\
             --by ${bed} \\
             ${sample} ${bam}
    """
}

// =====================================================================================
// PROCESS: BUILD_CONSENSUS (Cohort-wide unfragmented target coverage filtration)
// =====================================================================================
process BUILD_CONSENSUS {
    label 'bedtools'
    cpus 2
    memory '8 GB'
    
    publishDir "${params.outdir}/consensus_bed", mode: params.get('publish_dir_mode', 'copy')

    input:
    path usable_beds
    path bed

    output:
    path "ddduk_karyotypic_consensus.bed", emit: karyotypic_bed

    script:
    def sort_flag = params.workflow == 'dragen' ? '-k1,1V -k2,2n' : '-k1,1 -k2,2n'
    def merge_dist = params.get('consensus_bed_merge_distance', 50)
    def pass_pct = params.get('pass_percent', 90)
    """
    set -euo pipefail

    mapfile -t BED_FILES < <(ls -1 *.regions.bed.gz | LC_ALL=C sort)
    TOTAL_SAMPLES="\${#BED_FILES[@]}"
    if [ "\${TOTAL_SAMPLES}" -eq 0 ]; then
        echo "[ERROR] BUILD_CONSENSUS received 0 *.regions.bed.gz inputs." >&2
        exit 1
    fi

    # Ceiling integer threshold so small cohorts (e.g. N=1, pass_pct=90) never floor to 0
    MIN_PASS=\$(( (TOTAL_SAMPLES * ${pass_pct} + 99) / 100 ))
    if [ "\${MIN_PASS}" -lt 1 ]; then
        MIN_PASS=1
    fi

    # O(1)-FD streaming accumulator: always reads numeric mean depth from \$NF
    # (works identically for 3-col, 4-col named, and 6-col BED files without FD exhaustion)
    first_file="\${BED_FILES[0]}"
    gzip -dc "\${first_file}" | awk -F'\\t' 'BEGIN{OFS="\\t"} NF>=4 && \$1 !~ /^#/ {print \$1, \$2, \$3, 0}' > accum.tsv

    for f in "\${BED_FILES[@]}"; do
        gzip -dc "\${f}" | awk -F'\\t' 'BEGIN{OFS="\\t"}
            NR==FNR {
                if (NF >= 4 && \$1 !~ /^#/) {
                    n_rows++;
                    val = \$(NF) + 0.0;
                    pass[n_rows] = (val >= 20.0) ? 1 : 0;
                }
                next;
            }
            {
                if (FNR > n_rows) {
                    print "[ERROR] Row count mismatch in mosdepth regions file" > "/dev/stderr";
                    exit 1;
                }
                print \$1, \$2, \$3, (\$4 + pass[FNR]);
            }
            END {
                if (FNR != n_rows) {
                    print "[ERROR] Row count mismatch in mosdepth regions file (" FNR " vs " n_rows ")" > "/dev/stderr";
                    exit 1;
                }
            }
        ' - accum.tsv > accum.tsv.next
        mv accum.tsv.next accum.tsv
    done

    awk -v min="\${MIN_PASS}" 'BEGIN{FS="\\t"; OFS="\\t"} (\$4 + 0) >= min {print \$1, \$2, \$3}' accum.tsv > ddduk_clean_targeted_consensus.bed
    rm -f accum.tsv
    LC_ALL=C sort ${sort_flag} ddduk_clean_targeted_consensus.bed | bedtools merge -i stdin -d ${merge_dist} > ddduk_karyotypic_consensus.bed
    """
}

// =====================================================================================
// PROCESS: CONVERT_BED_TO_INTERVAL_LIST (GATK conversion helper)
// =====================================================================================
process CONVERT_BED_TO_INTERVAL_LIST {
    label 'gatk'
    publishDir "${params.outdir}/consensus_bed", mode: params.get('publish_dir_mode', 'copy')
    
    input:
    path bed
    path dict

    output:
    path "ddduk_karyotypic_consensus.interval_list", emit: interval_list

    script:
    """
    gatk BedToIntervalList \\
         -I ${bed} \\
         -O ddduk_karyotypic_consensus.interval_list \\
         -SD ${dict}
    """
}

// =====================================================================================
// SUB-WORKFLOW: MOSDEPTH_TARGET_GENERATION
// =====================================================================================
workflow MOSDEPTH_TARGET_GENERATION {
    take:
        bam_ch      // Channel of [ sampleId, bam, bai ]
        fasta       // Reference Fasta
        fasta_fai   // Fasta Index
        standard_bed // Sanger design target BED file

    main:
        RUN_MOSDEPTH(bam_ch, fasta, fasta_fai, standard_bed)
        BUILD_CONSENSUS(RUN_MOSDEPTH.out.usable_beds.collect(), standard_bed)

    emit:
        karyotypic_bed = BUILD_CONSENSUS.out.karyotypic_bed
}
