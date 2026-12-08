#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: CANOES (Copy Number Estimation from Sequence Read Count)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & MATHEMATICAL FORMULATION:
 * -------------------------------------------------------------------------------------------------
 * CANOES (Backenroth et al., Nucleic Acids Res 2014) identifies germline copy number variants from
 * targeted exome sequencing read counts by modeling count variability with a Negative Binomial
 * Hidden Markov Model (HMM).
 *
 * Let Y_{i,j} represent the discrete read count for target capture interval i in sample j.
 * High-throughput sequencing read counts exhibit substantial overdispersion (Var(Y) > E[Y]) driven
 * by capture probe hybridisation efficiency, GC-content undulations, and target length variation:
 *
 *      Y_{i,j} ~ NegativeBinomial(mu_{i,j}, phi_i)
 *      log(mu_{i,j}) = beta_0 + beta_1 * GC_i + beta_2 * Length_i + beta_3 * log(Depth_j)
 *
 * where:
 *   - mu_{i,j} is the expected count parameterized by target GC content, target length, and sample sequencing depth.
 *   - phi_i is the target-specific overdispersion parameter, capturing non-Poisson coverage variance.
 *   - An HMM models transitions across hidden copy states: homozygous deletion (CN0), heterozygous deletion (CN1),
 *     diploid normal (CN2), and duplication (CN3+).
 *
 * PIPELINE WORKFLOW & SHARDING STRATEGY:
 * -------------------------------------------------------------------------------------------------
 * 1. Target GC Annotation (CALC_GC_CANOES):
 *    Uses GATK AnnotateIntervals to compute exact GC percentages per probe, sharded by chromosome (chr1..chr22).
 * 2. BAM Batching (BATCH_BAMS):
 *    Splits cohort BAM alignments into batches (params.canoes_batch_size = 100) to prevent OS open file
 *    descriptor limits (ulimit -n) and memory exhaustion during parallel multicov operations.
 * 3. Read Counting (GEN_READ_COUNTS_CANOES):
 *    Performs bedtools multicov across capture intervals for each BAM batch per chromosome.
 * 4. Covariate Matrix Assembly & Joint HMM Genotyping (CALL_CANOES_R):
 *    Executes bin/run_canoes.R sharded by chromosome. Selects up to numrefs = 30 correlated reference
 *    samples (with 50 NNLS subsampling replicates inside bin/CANOES.R) to estimate negative-binomial
 *    dispersion parameters stably. Emits per-sample call CSVs, shunting noisy sample-chromosomes
 *    with >= params.canoes_max_calls_per_chr (default 50) calls to CNVs_fail.csv.
 * 5. VCF Standardization (CANOES_CSV_TO_VCF):
 *    Converts CANOES CSV output into standardized VCF 4.2 records with Phred-scaled likelihoods (Q_SOME, Q_EXACT).
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_VCF } from '../common/bgzip-sort-index.nf'

// ================================================================================
//  CANOES MODULE PARAMETERS & SETUP
// ================================================================================

// Define parameters for the workflow
params.ref               = ''
params.probes            = ''
params.canoes_batch_size        = 100  // BAMs per bedtools multicov job; reduce if hitting memory limits
params.canoes_max_calls_per_chr = 50   // Per-sample, per-chromosome call ceiling before shunting to CNVs_fail.csv (<=0 disables)

ref    = file(params.ref    ?: 'NO_FILE', type: 'file')
probes = file(params.probes ?: 'NO_FILE', type: 'file')
outdir = file(params.outdir, type: 'dir')

// Auto-detect autosomal contig naming style (UCSC 'chr1..chr22' vs Ensembl '1..22') from the target BED,
// with optional explicit override via --chromosomes (e.g., --chromosomes chr20,chr21,chr22).
def detectAutosomes(probePath) {
    def defaultChr = (1..22).collect { "chr${it}" }
    if (!probePath || probePath == 'NO_FILE') return defaultChr
    def f = new File(probePath.toString())
    if (!f.exists() || !f.canRead()) return defaultChr
    def hasChrPrefix = false
    def hasBareNum   = false
    try {
        f.withReader { reader ->
            for (int i = 0; i < 200; i++) {
                def line = reader.readLine()
                if (line == null) break
                line = line.trim()
                if (!line || line.startsWith('#') || line.startsWith('track') || line.startsWith('browser')) continue
                def c = line.split('\t')[0]
                if (c ==~ /^chr([1-9]|1[0-9]|2[0-2])$/) { hasChrPrefix = true; break }
                if (c ==~ /^([1-9]|1[0-9]|2[0-2])$/)    { hasBareNum   = true; break }
            }
        }
    } catch (Exception ignored) {
        return defaultChr
    }
    return (!hasChrPrefix && hasBareNum) ? (1..22).collect { "${it}" } : defaultChr
}

chromosomes = params.get('chromosomes', '') ? params.chromosomes.toString().tokenize(',').collect { it.trim() }.findAll { it } : detectAutosomes(params.probes)

// Process to calculate GC content for each chromosome
process CALC_GC_CANOES {
    tag { "${chr}" }
    label 'gatk'
    publishDir "${outdir}/out_CANOES/${chr}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true
    
    input:
    each chr
    
    output:
    tuple val("${chr}"), path("${chr}_gc.txt"), emit: chr_gc_content 

    script:
    mem = Math.max(2, (task.memory.toGiga() * 0.75).toInteger())
    
    """
    ## Normalize chromosome targets identically to GEN_READ_COUNTS (strip headers, sort, merge strictly overlapping BED intervals)
    awk -v c="${chr}" 'BEGIN{FS=OFS="\\t"}
        !/^#/ && !/^track/ && !/^browser/ && \$1 == c && \$2 ~ /^[0-9]+\$/ && \$3 ~ /^[0-9]+\$/ && (\$3 + 0) > (\$2 + 0) {
            print \$1, \$2 + 0, \$3 + 0
        }' "${probes}" \\
        | LC_ALL=C sort -k1,1 -k2,2n -k3,3n \\
        | awk 'BEGIN{FS=OFS="\\t"}
            NR == 1 { chr=\$1; s=\$2; e=\$3; next }
            \$1 == chr && \$2 < e { if (\$3 > e) e = \$3; next }
            { print chr, s, e; chr=\$1; s=\$2; e=\$3 }
            END { if (NR > 0) print chr, s, e }' > ${chr}_probes_sanger.bed

    gatk --java-options "-XX:+UseSerialGC -Xss456k -Xms2g -Xmx${mem}g" \\
        AnnotateIntervals \\
        -R ${ref} \\
        -L ${chr}_probes_sanger.bed \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        -O ${chr}_gc.tmp

    awk -v c="${chr}" 'BEGIN{FS=OFS="\\t"} !/^@/ && \$1 == c { print \$1":"\$2"-"\$3, \$4 }' ${chr}_gc.tmp > ${chr}_gc.txt

    n_bed=\$(wc -l < ${chr}_probes_sanger.bed)
    n_gc=\$(wc -l < ${chr}_gc.txt)
    if [ "\$n_bed" -ne "\$n_gc" ]; then
        echo "[CALC_GC_CANOES ERROR] Row count mismatch for ${chr}: BED=\$n_bed vs GC=\$n_gc" >&2
        exit 1
    fi
    """
}

// Process to split the BAM list into fixed-size batches for parallel bedtools runs
process BATCH_BAMS {
    tag { 'batch_bams' }
    label 'canoes_R'

    input:
    path(bam_list)

    output:
    path("bam_batch_*.list"), emit: bam_batches

    script:
    def batch_size = params.canoes_batch_size as int
    """
    LC_ALL=C sort ${bam_list} | split -l ${batch_size} \\
        --numeric-suffixes=000 --suffix-length=3 --additional-suffix=.list - bam_batch_
    # Guard N % batch_size == 1 singleton tail: fold a 1-sample remainder into the previous batch
    batches=( bam_batch_*.list )
    if [ "\${#batches[@]}" -ge 2 ]; then
        last="\${batches[\${#batches[@]}-1]}"
        prev="\${batches[\${#batches[@]}-2]}"
        if [ "\$(wc -l < "\${last}")" -eq 1 ]; then
            cat "\${last}" >> "\${prev}"
            rm -f "\${last}"
        fi
    fi
    """
}

// Process to generate read counts for one BAM batch per chromosome
process GEN_READ_COUNTS {
    tag { "${chr}_${batch_id}" }
    label 'bedtools'

    input:
    tuple val(batch_id), path(batch_list)
    each chr

    output:
    tuple val("${chr}"), path("${chr}_${batch_id}_canoes_reads.txt"), path("${chr}_${batch_id}_sample_list"), emit: chr_reads_cov

    script:
    """
    ## SUBSET AND NORMALIZE PROBES IDENTICALLY TO CALC_GC_CANOES (strip headers, sort, merge strictly overlapping intervals)
    awk -v c="${chr}" 'BEGIN{FS=OFS="\\t"}
        !/^#/ && !/^track/ && !/^browser/ && \$1 == c && \$2 ~ /^[0-9]+\$/ && \$3 ~ /^[0-9]+\$/ && (\$3 + 0) > (\$2 + 0) {
            print \$1, \$2 + 0, \$3 + 0
        }' "${probes}" \\
        | LC_ALL=C sort -k1,1 -k2,2n -k3,3n \\
        | awk 'BEGIN{FS=OFS="\\t"}
            NR == 1 { chr=\$1; s=\$2; e=\$3; next }
            \$1 == chr && \$2 < e { if (\$3 > e) e = \$3; next }
            { print chr, s, e; chr=\$1; s=\$2; e=\$3 }
            END { if (NR > 0) print chr, s, e }' > ${chr}_probes_sanger.bed

    ## CREATE SAMPLE LIST AND BAM ARRAY (supports both 2-col SampleID<TAB>BAM and legacy 1-col BAM)
    : > ${chr}_${batch_id}_sample_list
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
        printf '%s\\n' "\$sid" >> ${chr}_${batch_id}_sample_list
        bams+=("\$bam_path")
    done < ${batch_list}

    ## RUN BEDTOOLS FOR THIS BATCH
    bedtools multicov -bams "\${bams[@]}" -bed ${chr}_probes_sanger.bed -q 20 > ${chr}_${batch_id}_canoes_reads.txt
    """
}

// Process to merge per-batch read count matrices into a single per-chromosome matrix
process MERGE_READ_COUNTS {
    tag { "${chr}" }
    label 'bedtools'
    publishDir "${outdir}/out_CANOES/${chr}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(chr), path(reads_files), path(sample_lists)

    output:
    tuple val(chr), path("${chr}_canoes_reads.txt"), path("${chr}_sample_list"), emit: chr_reads_cov

    script:
    """
    ## Sort batch files deterministically to ensure consistent column ordering across batches
    LC_ALL=C ls -1 ${chr}_*_canoes_reads.txt | LC_ALL=C sort > reads_order.txt
    LC_ALL=C ls -1 ${chr}_*_sample_list      | LC_ALL=C sort > slist_order.txt

    ## Concatenate sample lists in batch order
    while IFS= read -r f; do
        cat "\$f"
    done < slist_order.txt > ${chr}_sample_list

    ## Extract genomic coordinate columns (1-3) from the first batch
    first_reads=\$(head -n 1 reads_order.txt)
    cut -f1-3 "\$first_reads" > coords.txt

    ## Extract count columns (col 4+) with zero-padded filenames and explicit array (prevents lexicographic glob reordering)
    i=0
    count_files=()
    while IFS= read -r f; do
        tmp_file=\$(printf "counts_%05d.tmp" "\$i")
        cut -f4- "\$f" > "\$tmp_file"
        count_files+=("\$tmp_file")
        i=\$((i + 1))
    done < reads_order.txt

    paste coords.txt "\${count_files[@]}" > ${chr}_canoes_reads.txt
    rm -f coords.txt counts_*.tmp reads_order.txt slist_order.txt
    """
}

// Process to run the CANOES algorithm
process RUN_CANOES {
    tag { "${chr}" }
    label 'canoes'
    memory '5 GB'
    publishDir "${outdir}/out_CANOES/${chr}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true
    
    input:
    tuple val(chr), path(canoes_reads), path(sample_list), path(gc_content)
    path ref_samples_file

    output:
    tuple val(chr), path("${chr}_CNVs_pass.csv"), emit: chr_cnvs_pass
    tuple val(chr), path("${chr}_CNVs_fail.csv"), emit: chr_cnvs_fail
    tuple val(chr), path("${chr}_xcnvs.RData"), emit: chr_cnvs_rdata
    tuple val(chr), path("${chr}_CNV_genotype"), emit: chr_cnvs_geno
    tuple val(chr), path("${chr}_CNV_plots"), emit: chr_cnvs_plots
    
    script:
    def ref_arg       = (ref_samples_file.name != 'NO_REF_SAMPLES_FILE') ? "${ref_samples_file}" : "NO_REF_SAMPLES_FILE"
    def max_calls_chr = (params.get('canoes_max_calls_per_chr', null) != null) ? (params.canoes_max_calls_per_chr as int) : 50
    """
    sed -E 's/^chr//; /^[XY]([[:space:]:]|\$)/d' ${canoes_reads} > ${chr}_canoes_reads_new.txt
    sed -E 's/^chr//; /^[XY]([[:space:]:]|\$)/d' ${gc_content} > ${chr}_gc_new.txt 
    if [ "${ref_arg}" != "NO_REF_SAMPLES_FILE" ] && [ -f "${ref_arg}" ]; then
        export CANOES_REFERENCE_SAMPLES="${ref_arg}"
    fi
    run_canoes.R ${chr}_gc_new.txt ${chr}_canoes_reads_new.txt ${sample_list} ${task.cpus} ${ref_arg} ${max_calls_chr}
    """
}

// Process to filter CNVs generated by CANOES
process COMBINE_CANOES_CNVS {
    tag { "ALL_CNVs" }
    label 'canoes'
    publishDir "${outdir}/out_CANOES", mode: params.get('publish_dir_mode', 'copy'), overwrite: true
    
    input:
    path(cnvs)
    
    output:
    path("Sample_CNVs.csv"), emit: all_cnvs
    
    script:
    """
    printf 'SAMPLE\\tCNV\\tINTERVAL\\tKB\\tCHR\\tMID_BP\\tTARGETS\\tNUM_TARG\\tMLCN\\tQ_SOME\\n' > Sample_CNVs.csv
    awk 'BEGIN {
        FS="\\t"; OFS="\\t";
        n_canon = split("SAMPLE CNV INTERVAL KB CHR MID_BP TARGETS NUM_TARG MLCN Q_SOME", canon, " ");
    }
    FNR == 1 {
        delete col;
        for (i = 1; i <= NF; i++) {
            gsub(/\\r\$/, "", \$i);
            col[\$i] = i;
        }
        next;
    }
    NF > 0 {
        gsub(/\\r\$/, "", \$NF);
        out = "";
        for (k = 1; k <= n_canon; k++) {
            idx = col[canon[k]];
            val = (idx > 0 && idx <= NF) ? \$idx : "NA";
            out = (k == 1 ? val : out OFS val);
        }
        print out;
    }' *_CNVs_pass.csv | LC_ALL=C sort -t "\$(printf '\\t')" -k1,1 -k5,5 -k6,6n >> Sample_CNVs.csv
    """
}

// Process to convert the filtered CANOES output to VCF format
process CONVERT_CANOES_TO_VCF {
    tag { "CSV_TO_VCF" }
    label 'pysam'
    publishDir "${outdir}/out_CANOES/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(filtered_csv)
    path(sample_list)
    path(fai)

    output:
    path("*_CANOES_output.vcf"), emit: vcfs

    script:
    """
    canoes_csv_to_vcf.py \\
        --input_file ${filtered_csv} \\
        --sample_file ${sample_list} \\
        --output_dir . \\
        --fai_file ${fai}
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

// Execute the pipeline
workflow CANOES {
    take:
    bam_list_ch   // path: file containing BAM file paths, one per line
    fai_ch        // path: reference FASTA index (.fai)
    chroms_ch     // channel: chromosome names to process

    main:
    // Step 1: Calculate GC content per chromosome
    CALC_GC_CANOES(chroms_ch)

    // Step 2: Split the BAM list into batches to limit per-job BAM count
    BATCH_BAMS(bam_list_ch)
    bam_batches_ch = BATCH_BAMS.out.bam_batches
        .flatten()
        .map { f -> tuple(f.simpleName, f) }  // (batch_id e.g. "bam_batch_000", batch_file)

    // Step 3: Generate read counts per batch per chromosome
    GEN_READ_COUNTS(bam_batches_ch, chroms_ch)

    // Step 4: Merge per-batch count matrices by chromosome
    merged_reads_ch = GEN_READ_COUNTS.out.chr_reads_cov
        .groupTuple(by: 0)  // group by chr: (chr, [reads_files...], [sample_lists...])

    MERGE_READ_COUNTS(merged_reads_ch)

    MERGE_READ_COUNTS.out.chr_reads_cov
        .multiMap { chr, reads, sample_list ->
            reads_cov: tuple(chr, reads, sample_list)
            sample_list: sample_list
        }
        .set { forked_reads }

    // Step 5: Join merged read-counts and GC content by chromosome, then run CANOES
    canoes_input_ch = forked_reads.reads_cov
        .join(CALC_GC_CANOES.out.chr_gc_content, by: 0)

    def ref_samples_path = (params.get('reference_samples', null) && file(params.reference_samples).exists())
        ? file(params.reference_samples)
        : file('NO_REF_SAMPLES_FILE')
    RUN_CANOES(canoes_input_ch, ref_samples_path)

    // Step 6: Collect all per-chromosome pass-CNV files and filter
    all_cnvs_ch = RUN_CANOES.out.chr_cnvs_pass
        .map { chr, cnv_file -> cnv_file }
        .collect()

    COMBINE_CANOES_CNVS(all_cnvs_ch)

    // Step 7: Reuse sample list from the first MERGE_READ_COUNTS output
    sample_list_ch = forked_reads.sample_list.first()

    CONVERT_CANOES_TO_VCF(
        COMBINE_CANOES_CNVS.out.all_cnvs,
        sample_list_ch,
        fai_ch
    )

    // Step 8: Compress, sort, index, and annotate each VCF with TOOL=CANOES
    BGZIP_SORT_INDEX_VCF(CONVERT_CANOES_TO_VCF.out.vcfs.flatten(), 'CANOES', 'out_CANOES')

    emit:
    sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
    sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
}
