#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: GATK GermlineCNVCaller (gCNV)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & HIERARCHICAL BAYESIAN FORMULATION:
 * -------------------------------------------------------------------------------------------------
 * GATK-gCNV (Babadi et al., Cell Genom 2023) is a principled hierarchical Bayesian model that simultaneously
 * infers integer copy states, sample-specific sequencing biases, and target interval capture efficiencies
 * using Markov Chain Monte Carlo (MCMC) and Automatic Differentiation Variational Inference (ADVI).
 *
 * Rather than subtracting static GC-regression curves or heuristic principal components, GATK-gCNV models
 * read counts as Poisson or Negative Binomial distributions parameterized by latent continuous variables:
 *   - Target capture efficiency (interval bias posteriors).
 *   - Latent sample-specific read-depth variance.
 *   - Explicit discrete integer copy states (CN0, CN1, CN2, CN3, etc.) constrained by contig ploidy priors.
 *
 * TWO-STAGE INFERENCE ARCHITECTURE:
 * -------------------------------------------------------------------------------------------------
 * Stage 1: Contig Ploidy Estimation (DetermineGermlineContigPloidy):
 *          Infers organism-level contig ploidy (particularly allosomes chrX and chrY) across samples
 *          using genome-wide coverage summaries and user-specified Dirichlet ploidy priors.
 * Stage 2: Interval-Level CNV Calling (GermlineCNVCaller):
 *          - COHORT Mode: Jointly optimizes model parameters (ADVI sampling) across a cohort of QC-passed
 *            control samples to establish a trained shard model.
 *          - CASE Mode: Projects an individual test sample one-way against the frozen shard model, ensuring
 *            independent evaluation without altering the established baseline.
 *
 * INTERVAL SHARDING STRATEGY (WHY SCATTER_COUNT IS CRITICAL):
 * -------------------------------------------------------------------------------------------------
 * Fitting hierarchical Bayesian models across 180,000+ exonic targets simultaneously requires massive
 * RAM and causes Java heap exhaustion (OutOfMemoryError). To enable scalable execution, GATK-gCNV shards
 * target intervals into manageable subsets (params.scatter_count = 5000 intervals per shard). Each shard
 * executes independently across SLURM cluster nodes, and their outputs are subsequently stitched together
 * during PostprocessGermlineCNVCalls.
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_TUPLE_VCF as BGZIP_SORT_INDEX_VCF } from '../common/bgzip-sort-index.nf'
outdir = file(params.outdir, type: 'dir')

// Helper: compute safe Java heap (-Xmx) from SLURM/Nextflow task.memory with headroom
def gatk_mem_gb(task_mem, int default_gb) {
    return task_mem ? Math.max(2, (task_mem.toGiga() * 0.80).toInteger()) : default_gb
}

// Process to generate ploidy priors (supports both UCSC chrX/chrY and Ensembl X/Y, strictly positive priors)
process GENERATE_PLOIDY_PRIORS {
    tag "Ploidy_Priors"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/priors", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path fai

    output:
    path "ploidy_priors.tsv", emit: priors

    script:
    """
    awk -v OFS="\\t" '
    BEGIN {
        print "CONTIG_NAME", "PLOIDY_PRIOR_0", "PLOIDY_PRIOR_1", "PLOIDY_PRIOR_2", "PLOIDY_PRIOR_3";
    }
    {
        c = \$1;
        if (c == "chrX" || c == "X") {
            print c, "0.01", "0.49", "0.49", "0.01";
        } else if (c == "chrY" || c == "Y") {
            print c, "0.495", "0.495", "0.009", "0.001";
        } else {
            print c, "0.01", "0.01", "0.97", "0.01";
        }
    }' "${fai}" > ploidy_priors.tsv
    """
}

// Process to preprocess intervals
process PREPROCESS_INTERVALS {
    tag "Preprocess_Intervals"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/models", mode: params.get('publish_dir_mode', 'copy'), overwrite: true, enabled: (params.get('publish_gcnv_models', false) as boolean)

    input:
    path fasta
    path fai
    path dict
    path targets

    output:
    path "preprocessed.interval_list", emit: interval_list

    script:
    def mem = gatk_mem_gb(task.memory, 4)
    """
    gatk --java-options "-Xmx${mem}g" PreprocessIntervals \\
        -R ${fasta} \\
        -L ${targets} \\
        --bin-length ${params.bin_length} \\
        --padding ${params.padding} \\
        -imr OVERLAPPING_ONLY \\
        -O preprocessed.interval_list
    """
}

// Process to annotate intervals
process ANNOTATE_INTERVALS {
    tag "Annotate_Intervals"
    label 'gatk'

    input:
    path intervals
    path fasta
    path fai
    path dict

    output:
    path "annotated.tsv", emit: annotated_intervals

    script:
    def mem = gatk_mem_gb(task.memory, 4)
    """
    gatk --java-options "-Xmx${mem}g" AnnotateIntervals \\
        -L ${intervals} -R ${fasta} -imr OVERLAPPING_ONLY -O annotated.tsv
    """
}

// Process to collect read counts (safely handles both BAM/.bai and CRAM/.crai without mutating upstream symlinks)
process COLLECT_READ_COUNTS {
    tag "$sample_id"
    label 'gatk'

    input:
    tuple val(sample_id), path(reads), path(index)
    path intervals
    path fasta
    path fai
    path dict

    output:
    tuple val(sample_id), path("${sample_id}.counts.hdf5"), emit: counts

    script:
    def mem = gatk_mem_gb(task.memory, 4)
    """
    real_idx=\$(readlink -f "${index}" 2>/dev/null || echo "${index}")
    case "${reads}" in
        *.cram) idx_target="${reads}.crai" ;;
        *)      idx_target="${reads}.bai"  ;;
    esac

    # Replace symlink locally so upstream source indices are never mutated, without deleting real files under stageInMode='copy'
    if [ -L "\$idx_target" ]; then
        rm -f "\$idx_target"
        cp -L "\$real_idx" "\$idx_target"
    elif [ ! -e "\$idx_target" ] && [ "\$real_idx" != "\$PWD/\$idx_target" ]; then
        cp -L "\$real_idx" "\$idx_target"
    fi
    touch "\$idx_target"

    gatk --java-options "-Xmx${mem}g -Djava.io.tmpdir=\$PWD" \\
        CollectReadCounts \\
        -L ${intervals} -R ${fasta} -I ${reads} \\
        --format HDF5 -imr OVERLAPPING_ONLY \\
        -O ${sample_id}.counts.hdf5
    """
}

// Process to filter intervals
process FILTER_INTERVALS {
    tag "Filter_Intervals"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/models", mode: params.get('publish_dir_mode', 'copy'), overwrite: true, enabled: (params.get('publish_gcnv_models', false) as boolean)
    label 'large_mem'

    input:
    path intervals
    path annotated
    path counts

    output:
    path "cohort.filtered.interval_list", emit: filtered_intervals

    script:
    def mem = gatk_mem_gb(task.memory, 16)
    def counts_list = (counts instanceof List ? counts : [counts]).collect { it.toString() }.join('\n')
    """
    printf '%s\\n' "${counts_list}" > counts_files.list
    gatk --java-options "-Xmx${mem}g" FilterIntervals \\
        -L ${intervals} \\
        --annotated-intervals ${annotated} \\
        -I counts_files.list \\
        -imr OVERLAPPING_ONLY \\
        -O cohort.filtered.interval_list
    """
}

// Process to determine ploidy for the cohort
process DETERMINE_PLOIDY_COHORT {
    tag "Determine_Ploidy"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/models", mode: params.get('publish_dir_mode', 'copy'), overwrite: true, pattern: 'ploidy-model', enabled: (params.get('publish_gcnv_models', false) as boolean)
    label 'large_mem'

    input:
    path intervals
    path counts
    path priors

    output:
    path "ploidy-calls", emit: ploidy_calls
    path "ploidy-model", emit: ploidy_model

    script:
    def mem = gatk_mem_gb(task.memory, 16)
    def counts_list = (counts instanceof List ? counts : [counts]).collect { it.toString() }.join('\n')
    """
    printf '%s\\n' "${counts_list}" > counts_files.list
    gatk --java-options "-Xmx${mem}g" DetermineGermlineContigPloidy \\
        -L ${intervals} \\
        -I counts_files.list \\
        --contig-ploidy-priors ${priors} \\
        --output . \\
        --output-prefix ploidy \\
        -imr OVERLAPPING_ONLY
    """
}

// Process to scatter intervals
process SCATTER_INTERVALS {
    tag "Scatter_Intervals"
    label 'gatk'

    input:
    path intervals

    output:
    path "temp_*/scattered.interval_list", emit: shards

    script:
    def mem = gatk_mem_gb(task.memory, 4)
    """
    gatk --java-options "-Xmx${mem}g" IntervalListTools \\
        --INPUT ${intervals} \\
        --SUBDIVISION_MODE INTERVAL_COUNT \\
        --SCATTER_CONTENT ${params.scatter_count} \\
        --OUTPUT .
    """
}

// Process germline CNV calling for the cohort (Broad production WES defaults, overridable via params.gcnv_*)
process GERMLINE_CNV_CALLER_COHORT {
    tag "${shard_prefix}"
    label 'gatk'
    label 'gpu_or_high_cpu'
    publishDir "${outdir}/out_GCNV/models", mode: params.get('publish_dir_mode', 'copy'), overwrite: true, pattern: '*-model', enabled: (params.get('publish_gcnv_models', false) as boolean)

    input:
    tuple val(shard_prefix), path(interval_shard)
    path annotated
    path counts
    path ploidy_calls

    output:
    path "${shard_prefix}-calls", emit: calls
    path "${shard_prefix}-model", emit: model

    script:
    def mem = gatk_mem_gb(task.memory, 16)
    def counts_list = (counts instanceof List ? counts : [counts]).collect { it.toString() }.join('\n')
    def class_coh   = (params.gcnv_class_coherence_length != null ? params.gcnv_class_coherence_length : 10000.0)
    def cnv_coh     = (params.gcnv_cnv_coherence_length   != null ? params.gcnv_cnv_coherence_length   : 10000.0)
    def enable_bias = (params.gcnv_enable_bias_factors    != null ? params.gcnv_enable_bias_factors    : true)
    def int_psi     = (params.gcnv_interval_psi_scale     != null ? params.gcnv_interval_psi_scale     : 0.001)
    def smp_psi     = (params.gcnv_sample_psi_scale       != null ? params.gcnv_sample_psi_scale       : 0.0001)
    def bias_sd     = (params.gcnv_log_mean_bias_sd       != null ? params.gcnv_log_mean_bias_sd       : 0.1)
    def sensitivity_params = "--class-coherence-length ${class_coh} --cnv-coherence-length ${cnv_coh} --enable-bias-factors ${enable_bias} --interval-psi-scale ${int_psi} --log-mean-bias-standard-deviation ${bias_sd} --sample-psi-scale ${smp_psi}"
    """
    printf '%s\\n' "${counts_list}" > counts_files.list
    gatk --java-options "-Xmx${mem}g" GermlineCNVCaller \\
        --run-mode COHORT \\
        -L ${interval_shard} \\
        -I counts_files.list \\
        --contig-ploidy-calls ${ploidy_calls} \\
        --annotated-intervals ${annotated} \\
        --output . \\
        --output-prefix ${shard_prefix} \\
        -imr OVERLAPPING_ONLY \\
        ${sensitivity_params}
    """
}

// Process to post-process CNV calls for individual COHORT samples and normalize segments VCF to VCFv4.2 alt-only records
process POSTPROCESS_CALLS {
    tag "$sample_id"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(index), val(sample_id)
    path model_shards
    path call_shards
    path ploidy_calls
    path dict

    output:
    tuple val(sample_id), path("${sample_id}.genotyped_segments.vcf.gz"), emit: final_vcf
    path "${sample_id}.genotyped_intervals.vcf.gz", emit: intervals_vcf
    path "${sample_id}.denoised_copy_ratios.tsv", emit: denoised_copy_ratios

    script:
    def mem = gatk_mem_gb(task.memory, 8)
    def sort_shards = { shards -> (shards instanceof List ? shards : [shards]).sort { a, b -> a.name <=> b.name } }
    def sorted_call_shards  = sort_shards(call_shards)
    def sorted_model_shards = sort_shards(model_shards)
    def call_args  = sorted_call_shards .collect { c -> "--calls-shard-path ${c}" }.join(" \\\n        ")
    def model_args = sorted_model_shards.collect { m -> "--model-shard-path ${m}" }.join(" \\\n        ")
    """
    # Dynamically include --allosomal-contig ONLY for allosomal contigs actually present in the sequence dictionary
    allosomal_args=""
    for contig in chrX X chrY Y; do
        if awk -v c="SN:\${contig}" '\$1 == "@SQ" { for (i=2; i<=NF; i++) if (\$i == c) { found=1; exit } } END { exit !found }' "${dict}"; then
            allosomal_args="\${allosomal_args} --allosomal-contig \${contig}"
        fi
    done

    gatk --java-options "-Xmx${mem}g" PostprocessGermlineCNVCalls \\
        ${call_args} \\
        ${model_args} \\
        --contig-ploidy-calls ${ploidy_calls} \\
        --sample-index ${index} \\
        \${allosomal_args} \\
        --sequence-dictionary ${dict} \\
        --output-denoised-copy-ratios ${sample_id}.denoised_copy_ratios.tsv \\
        --output-genotyped-intervals ${sample_id}.genotyped_intervals.vcf.gz \\
        --output-genotyped-segments ${sample_id}.raw.genotyped_segments.vcf.gz

    # Strip diploid reference segments (ALT="." / GT=0), enforce single-ALT <DEL>/<DUP>,
    # derive diploid GT from CN, and inject INFO/SVTYPE + signed INFO/SVLEN
    gzip -dc ${sample_id}.raw.genotyped_segments.vcf.gz | awk '
    BEGIN { FS=OFS="\\t"; has_svtype=0; has_svlen=0; }
    /^##/ {
        if (\$0 ~ /^##INFO=<ID=SVTYPE,/) has_svtype=1;
        if (\$0 ~ /^##INFO=<ID=SVLEN,/)  has_svlen=1;
        print; next;
    }
    /^#CHROM/ {
        if (!has_svtype) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
        if (!has_svlen)  print "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\\"Signed length of structural variant\\">";
        print; next;
    }
    {
        n_fmt = split(\$9, fkeys, ":");
        n_val = split(\$10, fvals, ":");
        gt_idx = 0; cn_idx = 0;
        for (i=1; i<=n_fmt; i++) {
            if (fkeys[i] == "GT") gt_idx = i;
            if (fkeys[i] == "CN") cn_idx = i;
        }
        gt = (gt_idx > 0 && gt_idx <= n_val) ? fvals[gt_idx] : ".";
        cn = (cn_idx > 0 && cn_idx <= n_val && fvals[cn_idx] ~ /^[0-9]+\$/) ? (fvals[cn_idx] + 0) : -1;

        # Drop reference and no-call segments
        if (\$5 == "." || gt == "0" || gt == "0/0" || gt == "." || gt == "./.") next;

        svtype = "";
        if (\$5 == "<DEL>" || \$5 == "DEL") {
            svtype = "DEL";
        } else if (\$5 == "<DUP>" || \$5 == "DUP") {
            svtype = "DUP";
        } else if (\$5 ~ /<DEL>/ && \$5 ~ /<DUP>/) {
            if (gt == "1" || gt == "0/1" || gt == "1/1") svtype = "DEL";
            else if (gt == "2" || gt == "0/2" || gt == "2/2") svtype = "DUP";
            else if (cn >= 0 && cn < 2) svtype = "DEL";
            else if (cn > 2) svtype = "DUP";
        }
        if (svtype == "") next;

        \$5 = "<" svtype ">";

        # Extract END and compute signed SVLEN (1-based closed VCF coordinates)
        end_val = "";
        n_inf = split(\$8, infs, ";");
        for (i=1; i<=n_inf; i++) {
            if (infs[i] ~ /^END=/) {
                end_val = substr(infs[i], 5) + 0;
                break;
            }
        }
        if (end_val == "" || end_val < (\$2 + 0)) next;
        span = end_val - (\$2 + 0) + 1;
        svlen = (svtype == "DEL") ? -span : span;

        if (\$8 ~ /^SVTYPE=/) sub(/^SVTYPE=[^;]*/, "SVTYPE=" svtype, \$8);
        else if (\$8 ~ /;SVTYPE=/) sub(/;SVTYPE=[^;]*/, ";SVTYPE=" svtype, \$8);
        else \$8 = (\$8 == "." ? "SVTYPE=" svtype : \$8 ";SVTYPE=" svtype);

        if (\$8 ~ /^SVLEN=/) sub(/^SVLEN=[^;]*/, "SVLEN=" svlen, \$8);
        else if (\$8 ~ /;SVLEN=/) sub(/;SVLEN=[^;]*/, ";SVLEN=" svlen, \$8);
        else \$8 = \$8 ";SVLEN=" svlen;

        # Derive diploid single-ALT GT from CN
        if (svtype == "DEL") {
            new_gt = (cn == 0) ? "1/1" : "0/1";
        } else {
            new_gt = (cn >= 4) ? "1/1" : "0/1";
        }
        if (gt_idx > 0) {
            fvals[gt_idx] = new_gt;
            s = fvals[1];
            for (i=2; i<=n_val; i++) s = s ":" fvals[i];
            \$10 = s;
        }
        print;
    }' | (command -v bgzip >/dev/null 2>&1 && bgzip -c || gzip -c) > ${sample_id}.genotyped_segments.vcf.gz

    rm -f ${sample_id}.raw.genotyped_segments.vcf.gz
    """
}


// Process to enforce sample-specific sex priors by dereferencing upstream symlinks before mutating copies
process ENFORCE_SEX_METADATA {
    tag "Enforce_Sex_Metadata"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/ploidy-calls-corrected", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path ploidy_calls
    path sexinfo
    val sorted_samples // list of sample IDs in alphabetical order

    output:
    path "corrected-calls", emit: ploidy_calls

    script:
    def sample_list_str = sorted_samples.join(" ")
    """
    echo "Deep-copying original ploidy calls (dereferencing Nextflow symlinks)..."
    cp -rL ${ploidy_calls} corrected-calls
    chmod -R u+w corrected-calls

    if [ ! -f "${sexinfo}" ] || [ "${sexinfo.name}" = "NO_SEXINFO_FILE" ]; then
        echo "No sexinfo file provided or found. Bypassing metadata sex priors enforcement."
        exit 0
    fi

    echo "Using sexinfo file: ${sexinfo}"
    samples_array=( ${sample_list_str} )

    while read -r sample_id raw_sex _rest || [ -n "\$sample_id" ]; do
        sample_id=\$(echo "\$sample_id" | tr -d '\\r' | xargs)
        raw_sex=\$(echo "\$raw_sex" | tr -d '\\r' | xargs | tr '[:lower:]' '[:upper:]')

        if [ -z "\$sample_id" ] || [[ "\$sample_id" == '#'* ]]; then
            continue
        fi
        case "\$(echo "\$sample_id" | tr '[:upper:]' '[:lower:]')" in
            sample|sample_id|sampleid|id|iid) continue ;;
        esac

        case "\$raw_sex" in
            M|MALE|1|XY)   sex="M" ;;
            F|FEMALE|2|XX) sex="F" ;;
            *)             sex="U" ;;
        esac

        sample_idx=-1
        for i in "\${!samples_array[@]}"; do
            if [ "\${samples_array[\$i]}" = "\$sample_id" ]; then
                sample_idx=\$i
                break
            fi
        done

        if [ \$sample_idx -eq -1 ]; then
            echo "Warning: sample \$sample_id in sexinfo not found in cohort."
            continue
        fi

        tsv_file="corrected-calls/sample_\${sample_idx}/contig_ploidy.tsv"
        if [ -f "\$tsv_file" ]; then
            echo "Correcting ploidy calls for sample \$sample_id (index \$sample_idx) to sex \$sex"
            if [ "\$sex" = "M" ]; then
                sed -i -E 's/^(chr)?X\\t.*/\\1X\\t1\\t999/' "\$tsv_file"
                sed -i -E 's/^(chr)?Y\\t.*/\\1Y\\t1\\t999/' "\$tsv_file"
            elif [ "\$sex" = "F" ]; then
                sed -i -E 's/^(chr)?X\\t.*/\\1X\\t2\\t999/' "\$tsv_file"
                sed -i -E 's/^(chr)?Y\\t.*/\\1Y\\t0\\t999/' "\$tsv_file"
            else
                echo "Warning: indeterminate sex '\$raw_sex' for sample \$sample_id; retaining inferred ploidy."
            fi
        else
            echo "Warning: contig_ploidy.tsv not found for sample \$sample_id at \$tsv_file"
        fi
    done < "${sexinfo}"
    """
}

// Asymmetric CASE-mode ploidy projection for non-reference query samples
process DETERMINE_PLOIDY_CASE {
    tag "$sample_id"
    label 'gatk'

    input:
    tuple val(sample_id), path(counts_hdf5)
    path ploidy_model
    path sexinfo

    output:
    tuple val(sample_id), path("${sample_id}_ploidy-calls"), emit: ploidy_calls

    script:
    def mem = gatk_mem_gb(task.memory, 8)
    """
    gatk --java-options "-Xmx${mem}g" DetermineGermlineContigPloidy \\
        --model ${ploidy_model} \\
        -I ${counts_hdf5} \\
        --output . \\
        --output-prefix ${sample_id}_ploidy

    if [ -f "${sexinfo}" ] && [ "${sexinfo.name}" != "NO_SEXINFO_FILE" ]; then
        raw_sex=\$(awk -v s="${sample_id}" '{ gsub(/\\r\$/, ""); if (\$0 ~ /^[[:space:]]*#/ || NF < 2) next; if (\$1 == s) { print toupper(\$2); exit } }' "${sexinfo}")
        case "\$raw_sex" in
            M|MALE|1|XY)   sex="M" ;;
            F|FEMALE|2|XX) sex="F" ;;
            *)             sex=""  ;;
        esac
        tsv_file="${sample_id}_ploidy-calls/sample_0/contig_ploidy.tsv"
        if [ -n "\$sex" ] && [ -f "\$tsv_file" ]; then
            if [ "\$sex" = "M" ]; then
                sed -i -E 's/^(chr)?X\\t.*/\\1X\\t1\\t999/' "\$tsv_file"
                sed -i -E 's/^(chr)?Y\\t.*/\\1Y\\t1\\t999/' "\$tsv_file"
            elif [ "\$sex" = "F" ]; then
                sed -i -E 's/^(chr)?X\\t.*/\\1X\\t2\\t999/' "\$tsv_file"
                sed -i -E 's/^(chr)?Y\\t.*/\\1Y\\t0\\t999/' "\$tsv_file"
            fi
        fi
    fi
    """
}

// Asymmetric CASE-mode CNV calling for non-reference query samples against frozen COHORT shard models
process GERMLINE_CNV_CALLER_CASE {
    tag "${sample_id}_${shard_prefix}"
    label 'gatk'
    label 'gpu_or_high_cpu'

    input:
    tuple val(sample_id), path(counts_hdf5), path(ploidy_calls), val(shard_prefix), path(model_shard)

    output:
    tuple val(sample_id), path("${shard_prefix}-calls"), emit: calls

    script:
    def mem = gatk_mem_gb(task.memory, 16)
    def cnv_coh = (params.gcnv_cnv_coherence_length != null ? params.gcnv_cnv_coherence_length : 10000.0)
    def smp_psi = (params.gcnv_sample_psi_scale     != null ? params.gcnv_sample_psi_scale     : 0.0001)
    // GATK 4.6.2.0 CASE mode forbids COHORT-only model hyperparameters (HIDDEN_ARGS_CASE_MODE:
    // --class-coherence-length, --p-active, --interval-psi-scale, --enable-bias-factors,
    // --max-bias-factors, --log-mean-bias-standard-deviation, --init-ard-rel-unexplained-variance,
    // --num-gc-bins, --gc-curve-standard-deviation); those are frozen inside --model.
    def sensitivity_params = "--cnv-coherence-length ${cnv_coh} --sample-psi-scale ${smp_psi}"
    """
    gatk --java-options "-Xmx${mem}g" GermlineCNVCaller \\
        --run-mode CASE \\
        -I ${counts_hdf5} \\
        --contig-ploidy-calls ${ploidy_calls} \\
        --model ${model_shard} \\
        --output . \\
        --output-prefix ${shard_prefix} \\
        ${sensitivity_params}
    """
}

// Post-process CASE-mode calls for a single query sample (sample-index 0) and normalize segments VCF
process POSTPROCESS_CALLS_CASE {
    tag "$sample_id"
    label 'gatk'
    publishDir "${outdir}/out_GCNV/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(call_shards), path(ploidy_calls)
    path model_shards
    path dict

    output:
    tuple val(sample_id), path("${sample_id}.genotyped_segments.vcf.gz"), emit: final_vcf
    path "${sample_id}.genotyped_intervals.vcf.gz", emit: intervals_vcf
    path "${sample_id}.denoised_copy_ratios.tsv", emit: denoised_copy_ratios

    script:
    def mem = gatk_mem_gb(task.memory, 8)
    def sort_shards = { shards -> (shards instanceof List ? shards : [shards]).sort { a, b -> a.name <=> b.name } }
    def sorted_call_shards  = sort_shards(call_shards)
    def sorted_model_shards = sort_shards(model_shards)
    def call_args  = sorted_call_shards .collect { c -> "--calls-shard-path ${c}" }.join(" \\\n        ")
    def model_args = sorted_model_shards.collect { m -> "--model-shard-path ${m}" }.join(" \\\n        ")
    """
    allosomal_args=""
    for contig in chrX X chrY Y; do
        if awk -v c="SN:\${contig}" '\$1 == "@SQ" { for (i=2; i<=NF; i++) if (\$i == c) { found=1; exit } } END { exit !found }' "${dict}"; then
            allosomal_args="\${allosomal_args} --allosomal-contig \${contig}"
        fi
    done

    gatk --java-options "-Xmx${mem}g" PostprocessGermlineCNVCalls \\
        ${call_args} \\
        ${model_args} \\
        --contig-ploidy-calls ${ploidy_calls} \\
        --sample-index 0 \\
        \${allosomal_args} \\
        --sequence-dictionary ${dict} \\
        --output-denoised-copy-ratios ${sample_id}.denoised_copy_ratios.tsv \\
        --output-genotyped-intervals ${sample_id}.genotyped_intervals.vcf.gz \\
        --output-genotyped-segments ${sample_id}.raw.genotyped_segments.vcf.gz

    gzip -dc ${sample_id}.raw.genotyped_segments.vcf.gz | awk '
    BEGIN { FS=OFS="\\t"; has_svtype=0; has_svlen=0; }
    /^##/ {
        if (\$0 ~ /^##INFO=<ID=SVTYPE,/) has_svtype=1;
        if (\$0 ~ /^##INFO=<ID=SVLEN,/)  has_svlen=1;
        print; next;
    }
    /^#CHROM/ {
        if (!has_svtype) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
        if (!has_svlen)  print "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\\"Signed length of structural variant\\">";
        print; next;
    }
    {
        n_fmt = split(\$9, fkeys, ":");
        n_val = split(\$10, fvals, ":");
        gt_idx = 0; cn_idx = 0;
        for (i=1; i<=n_fmt; i++) {
            if (fkeys[i] == "GT") gt_idx = i;
            if (fkeys[i] == "CN") cn_idx = i;
        }
        gt = (gt_idx > 0 && gt_idx <= n_val) ? fvals[gt_idx] : ".";
        cn = (cn_idx > 0 && cn_idx <= n_val && fvals[cn_idx] ~ /^[0-9]+\$/) ? (fvals[cn_idx] + 0) : -1;

        if (\$5 == "." || gt == "0" || gt == "0/0" || gt == "." || gt == "./.") next;

        svtype = "";
        if (\$5 == "<DEL>" || \$5 == "DEL") {
            svtype = "DEL";
        } else if (\$5 == "<DUP>" || \$5 == "DUP") {
            svtype = "DUP";
        } else if (\$5 ~ /<DEL>/ && \$5 ~ /<DUP>/) {
            if (gt == "1" || gt == "0/1" || gt == "1/1") svtype = "DEL";
            else if (gt == "2" || gt == "0/2" || gt == "2/2") svtype = "DUP";
            else if (cn >= 0 && cn < 2) svtype = "DEL";
            else if (cn > 2) svtype = "DUP";
        }
        if (svtype == "") next;

        \$5 = "<" svtype ">";

        end_val = "";
        n_inf = split(\$8, infs, ";");
        for (i=1; i<=n_inf; i++) {
            if (infs[i] ~ /^END=/) {
                end_val = substr(infs[i], 5) + 0;
                break;
            }
        }
        if (end_val == "" || end_val < (\$2 + 0)) next;
        span = end_val - (\$2 + 0) + 1;
        svlen = (svtype == "DEL") ? -span : span;

        if (\$8 ~ /^SVTYPE=/) sub(/^SVTYPE=[^;]*/, "SVTYPE=" svtype, \$8);
        else if (\$8 ~ /;SVTYPE=/) sub(/;SVTYPE=[^;]*/, ";SVTYPE=" svtype, \$8);
        else \$8 = (\$8 == "." ? "SVTYPE=" svtype : \$8 ";SVTYPE=" svtype);

        if (\$8 ~ /^SVLEN=/) sub(/^SVLEN=[^;]*/, "SVLEN=" svlen, \$8);
        else if (\$8 ~ /;SVLEN=/) sub(/;SVLEN=[^;]*/, ";SVLEN=" svlen, \$8);
        else \$8 = \$8 ";SVLEN=" svlen;

        if (svtype == "DEL") {
            new_gt = (cn == 0) ? "1/1" : "0/1";
        } else {
            new_gt = (cn >= 4) ? "1/1" : "0/1";
        }
        if (gt_idx > 0) {
            fvals[gt_idx] = new_gt;
            s = fvals[1];
            for (i=2; i<=n_val; i++) s = s ":" fvals[i];
            \$10 = s;
        }
        print;
    }' | (command -v bgzip >/dev/null 2>&1 && bgzip -c || gzip -c) > ${sample_id}.genotyped_segments.vcf.gz

    rm -f ${sample_id}.raw.genotyped_segments.vcf.gz
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

workflow GATK_GCNV {
    take:
    bam_ch      // channel: tuple(sample_id, reads, index)
    fasta_ch    // path: reference FASTA
    fai_ch      // path: FASTA index (.fai)
    dict_ch     // path: sequence dictionary (.dict)
    targets_ch  // path: target intervals BED/interval_list

    main:
    // Step 1: Generate ploidy priors from the reference index
    GENERATE_PLOIDY_PRIORS(fai_ch)

    // Step 2: Preprocess intervals with binning and padding
    PREPROCESS_INTERVALS(fasta_ch, fai_ch, dict_ch, targets_ch)

    // Step 3: Annotate intervals with GC content and mappability
    ANNOTATE_INTERVALS(
        PREPROCESS_INTERVALS.out.interval_list,
        fasta_ch, fai_ch, dict_ch
    )

    // Step 4: Collect read counts per sample
    COLLECT_READ_COUNTS(
        bam_ch,
        PREPROCESS_INTERVALS.out.interval_list,
        fasta_ch, fai_ch, dict_ch
    )

    def sexinfo_file = (params.get('sexinfo', '') && file(params.sexinfo).exists()) ? file(params.sexinfo) : file("NO_SEXINFO_FILE")
    def pretrained_dir_param = params.get('gcnv_pretrained_model_dir', '')
    def use_pretrained_models = pretrained_dir_param && file("${pretrained_dir_param}/ploidy-model").exists()

    if (use_pretrained_models) {
        // Frozen-model CASE-only projection mode (supports N=1 diagnostic singletons and skips COHORT retraining)
        def pretrained_ploidy_ch = Channel.value(file("${pretrained_dir_param}/ploidy-model"))
        def pretrained_model_shards_list = file("${pretrained_dir_param}/*-model", type: 'dir').sort { a, b -> a.name <=> b.name }
        if (!pretrained_model_shards_list) {
            error "GATK_GCNV: --gcnv_pretrained_model_dir '${pretrained_dir_param}' contains ploidy-model but no '*-model' shard directories."
        }
        def pretrained_model_shards_keyed = Channel.fromList(pretrained_model_shards_list)
            .map { m -> tuple(m.name.replace('-model', ''), m) }

        DETERMINE_PLOIDY_CASE(
            COLLECT_READ_COUNTS.out.counts,
            pretrained_ploidy_ch,
            sexinfo_file
        )

        case_caller_in_ch = COLLECT_READ_COUNTS.out.counts
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)
            .combine(pretrained_model_shards_keyed)

        GERMLINE_CNV_CALLER_CASE(case_caller_in_ch)

        case_post_in_ch = GERMLINE_CNV_CALLER_CASE.out.calls
            .groupTuple(by: 0)
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)

        POSTPROCESS_CALLS_CASE(
            case_post_in_ch,
            Channel.value(pretrained_model_shards_list),
            dict_ch
        )

        all_final_vcfs_ch = POSTPROCESS_CALLS_CASE.out.final_vcf
        all_intervals_vcfs_ch = POSTPROCESS_CALLS_CASE.out.intervals_vcf
    } else {
        // Asymmetric Reference-Query partition: when params.reference_samples is provided and
        // matches >=2 cohort samples (with >=1 query sample), train COHORT strictly on certified
        // controls and project non-reference query samples via CASE mode.
        def ref_set = (params.get('reference_samples', null) && file(params.reference_samples).exists())
            ? (file(params.reference_samples).readLines().collect { it.trim() }.findAll { it } as Set)
            : ([] as Set)

        partitioned_ch = COLLECT_READ_COUNTS.out.counts
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map { all_pairs ->
                def matched_refs = ref_set ? all_pairs.findAll { sid, f -> ref_set.contains(sid) } : []
                if (matched_refs.size() >= 2 && matched_refs.size() < all_pairs.size()) {
                    def q_pairs = all_pairs.findAll { sid, f -> !ref_set.contains(sid) }
                    return [refs: matched_refs, queries: q_pairs]
                }
                return [refs: all_pairs, queries: []]
            }

        sorted_counts_ch = partitioned_ch.map { p -> p.refs.collect { sid, hdf5 -> hdf5 } }
        sorted_ref_samples_ch = partitioned_ch.map { p -> p.refs.collect { sid, hdf5 -> sid } }
        indexed_ref_samples_ch = partitioned_ch.flatMap { p ->
            p.refs.withIndex().collect { pair, idx -> tuple(idx, pair[0]) }
        }
        query_counts_ch = partitioned_ch.flatMap { p -> p.queries }

        // Step 5: Filter intervals strictly on certified reference controls (or full cohort if undivided)
        FILTER_INTERVALS(
            PREPROCESS_INTERVALS.out.interval_list,
            ANNOTATE_INTERVALS.out.annotated_intervals,
            sorted_counts_ch
        )

        // Step 6: Determine ploidy for the certified reference cohort
        DETERMINE_PLOIDY_COHORT(
            FILTER_INTERVALS.out.filtered_intervals,
            sorted_counts_ch,
            GENERATE_PLOIDY_PRIORS.out.priors
        )

        // Step 6b: Enforce metadata-specified sex priors on certified reference cohort
        ENFORCE_SEX_METADATA(
            DETERMINE_PLOIDY_COHORT.out.ploidy_calls,
            sexinfo_file,
            sorted_ref_samples_ch
        )

        // Step 7: Scatter filtered intervals into shards for parallel processing
        SCATTER_INTERVALS(FILTER_INTERVALS.out.filtered_intervals)

        shards_ch = SCATTER_INTERVALS.out.shards.flatten()
            .map { file -> tuple(file.parent.name, file) }

        // Step 8: Run germline CNV caller in COHORT mode strictly on certified controls
        GERMLINE_CNV_CALLER_COHORT(
            shards_ch,
            ANNOTATE_INTERVALS.out.annotated_intervals,
            sorted_counts_ch,
            ENFORCE_SEX_METADATA.out.ploidy_calls
        )

        // Step 9a: Post-process COHORT calls for certified reference samples (sorted shards -> deterministic hash & pairing)
        POSTPROCESS_CALLS(
            indexed_ref_samples_ch,
            GERMLINE_CNV_CALLER_COHORT.out.model.toSortedList { a, b -> a.name <=> b.name },
            GERMLINE_CNV_CALLER_COHORT.out.calls.toSortedList { a, b -> a.name <=> b.name },
            ENFORCE_SEX_METADATA.out.ploidy_calls,
            dict_ch
        )

        // Step 9b: Project any non-reference query samples via CASE mode against frozen COHORT models
        DETERMINE_PLOIDY_CASE(
            query_counts_ch,
            DETERMINE_PLOIDY_COHORT.out.ploidy_model,
            sexinfo_file
        )

        model_shards_keyed_ch = GERMLINE_CNV_CALLER_COHORT.out.model
            .map { m -> tuple(m.name.replace('-model', ''), m) }

        case_caller_in_ch = query_counts_ch
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)
            .combine(model_shards_keyed_ch)

        GERMLINE_CNV_CALLER_CASE(case_caller_in_ch)

        case_post_in_ch = GERMLINE_CNV_CALLER_CASE.out.calls
            .groupTuple(by: 0)
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)

        POSTPROCESS_CALLS_CASE(
            case_post_in_ch,
            GERMLINE_CNV_CALLER_COHORT.out.model.collect(),
            dict_ch
        )

        all_final_vcfs_ch = POSTPROCESS_CALLS.out.final_vcf.mix(POSTPROCESS_CALLS_CASE.out.final_vcf)
        all_intervals_vcfs_ch = POSTPROCESS_CALLS.out.intervals_vcf.mix(POSTPROCESS_CALLS_CASE.out.intervals_vcf)
    }

    // Step 10: Compress, sort, index, and annotate each segments VCF with TOOL=GATK-gCNV.
    BGZIP_SORT_INDEX_VCF(all_final_vcfs_ch, 'GATK-gCNV', 'out_GCNV')

    emit:
    sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
    sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
    intervals_vcf    = all_intervals_vcfs_ch
}
