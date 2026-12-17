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

// Helper: compute safe Java heap (-Xmx) at 80% of SLURM/Nextflow task.memory so native
// Python/Theano ADVI arrays inside the GATK container retain 20% cgroup memory headroom.
def gatk_mem_gb(task_mem, int default_gb) {
    return task_mem ? Math.max(2, (task_mem.toGiga() * 0.80).toInteger()) : default_gb
}

// Stage 1a: Build strictly positive Dirichlet contig ploidy priors (CN0..CN3) from the reference .fai.
// Supports both UCSC (chrX/chrY) and Ensembl (X/Y) naming so Bayesian ploidy never hits log(0) singularities.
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
    # Emit strictly positive CN0..CN3 prior probabilities for autosomes (CN2=0.97), X (CN1/2=0.49), and Y (CN0/1=0.495)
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

// Stage 1b: Pad capture targets and merge overlapping bins into a canonical GATK interval_list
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
    # Apply symmetric target padding and bin-length rules (bin-length=0 preserves exonic targets intact)
    gatk --java-options "-Xmx${mem}g" PreprocessIntervals \\
        -R ${fasta} \\
        -L ${targets} \\
        --bin-length ${params.bin_length} \\
        --padding ${params.padding} \\
        -imr OVERLAPPING_ONLY \\
        -O preprocessed.interval_list
    """
}

// Stage 1c: Annotate preprocessed intervals with GC-content covariates for hierarchical bias modelling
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
    # Compute explicit per-interval GC fraction table consumed by FilterIntervals and GermlineCNVCaller
    gatk --java-options "-Xmx${mem}g" AnnotateIntervals \\
        -L ${intervals} -R ${fasta} -imr OVERLAPPING_ONLY -O annotated.tsv
    """
}

// Stage 1d: Collect per-sample interval read counts into HDF5 format (BAM/.bai and CRAM/.crai safe)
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
    # Determine expected HTSJDK sibling index path (.crai for CRAM, .bai for BAM)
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

    # Extract compressed HDF5 per-interval read counts across all preprocessed capture regions
    gatk --java-options "-Xmx${mem}g -Djava.io.tmpdir=\$PWD" \\
        CollectReadCounts \\
        -L ${intervals} -R ${fasta} -I ${reads} \\
        --format HDF5 -imr OVERLAPPING_ONLY \\
        -O ${sample_id}.counts.hdf5
    """
}

// Stage 2a (COHORT): Filter extreme-GC, zero-count, and hyper-variable intervals across reference controls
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
    # Materialise ordered HDF5 manifest and filter intervals strictly on reference cohort depth distributions
    printf '%s\\n' "${counts_list}" > counts_files.list
    gatk --java-options "-Xmx${mem}g" FilterIntervals \\
        -L ${intervals} \\
        --annotated-intervals ${annotated} \\
        -I counts_files.list \\
        -imr OVERLAPPING_ONLY \\
        -O cohort.filtered.interval_list
    """
}

// Stage 2b (COHORT): Jointly fit the Bayesian contig-ploidy model and infer baseline karyotypes
// Emits both ploidy-calls (for COHORT CNV calling) and reusable ploidy-model (for CASE projection).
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
    # Run hierarchical Bayesian contig-ploidy inference across all filtered reference intervals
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

// Stage 2c (COHORT): Partition filtered intervals into fixed-size shards (params.scatter_count)
// Sharding bounds per-task ADVI memory and unlocks embarrassingly parallel SLURM execution.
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
    # Split filtered interval list into independent shards of params.scatter_count targets each
    gatk --java-options "-Xmx${mem}g" IntervalListTools \\
        --INPUT ${intervals} \\
        --SUBDIVISION_MODE INTERVAL_COUNT \\
        --SCATTER_CONTENT ${params.scatter_count} \\
        --OUTPUT .
    """
}

// Stage 2d (COHORT): Fit sharded hierarchical Bayesian CNV models across certified control samples.
// Uses Broad production WES ADVI/HMM hyperparameters (overridable via params.gcnv_*) and emits
// both per-shard posterior calls and frozen *-model directories reusable for CASE-mode projection.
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
    // Resolve JVM heap cap, ordered reference HDF5 manifest, and Broad WES Bayesian model priors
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
    # Jointly train shard-level latent bias factors and infer integer CN posteriors in COHORT mode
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

// Stage 2e (COHORT): Stitch all call/model shards for one COHORT sample (by --sample-index)
// and normalise raw genotyped segments into alt-only VCFv4.2 records with signed INFO/SVLEN.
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
    // Deterministically sort call and model shard paths so shard order pairs 1-to-1 across runs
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

    # Stitch all scattered shard calls and models into genome-wide segments, intervals, and denoised copy ratios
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


// Stage 2b-fix (COHORT): Enforce sample-specific sex priors on a dereferenced copy of ploidy-calls.
// Patches chrX/chrY ploidy (XY: 1/1; XX: 2/0; Phred Q=999) without mutating cached Nextflow workdirs.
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
    # Deep-copy staged ploidy directory so sed patches never touch upstream Nextflow workdir symlinks
    echo "Deep-copying original ploidy calls (dereferencing Nextflow symlinks)..."
    cp -rL ${ploidy_calls} corrected-calls
    chmod -R u+w corrected-calls

    # Retain purely inferred Bayesian contig ploidies whenever no sexinfo metadata file is supplied
    if [ ! -f "${sexinfo}" ] || [ "${sexinfo.name}" = "NO_SEXINFO_FILE" ]; then
        echo "No sexinfo file provided or found. Bypassing metadata sex priors enforcement."
        exit 0
    fi

    # Map each sexinfo SampleID to its zero-based alphabetical index matching GATK sample_<idx> folders
    echo "Using sexinfo file: ${sexinfo}"
    samples_array=( ${sample_list_str} )

    while read -r sample_id raw_sex _rest || [ -n "\$sample_id" ]; do
        sample_id=\$(echo "\$sample_id" | tr -d '\\r' | xargs)
        raw_sex=\$(echo "\$raw_sex" | tr -d '\\r' | xargs | tr '[:lower:]' '[:upper:]')

        # Skip blank lines, comment lines, and common TSV header tokens
        if [ -z "\$sample_id" ] || [[ "\$sample_id" == '#'* ]]; then
            continue
        fi
        case "\$(echo "\$sample_id" | tr '[:upper:]' '[:lower:]')" in
            sample|sample_id|sampleid|id|iid) continue ;;
        esac

        # Canonicalise biological sex encodings to M, F, or indeterminate U
        case "\$raw_sex" in
            M|MALE|1|XY)   sex="M" ;;
            F|FEMALE|2|XX) sex="F" ;;
            *)             sex="U" ;;
        esac

        # Locate matching zero-based index in the alphabetically ordered reference cohort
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

        # Override allosomal ploidy (XY: X=1,Y=1; XX: X=2,Y=0; GQ=999) when sex is known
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

// Stage 3a (CASE): One-way Bayesian contig-ploidy projection for a single query sample against a
// frozen COHORT ploidy-model (supports both asymmetric query partitions and N=1 pretrained runs).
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
    # Project query read counts onto the frozen COHORT ploidy-model without mutating reference parameters
    gatk --java-options "-Xmx${mem}g" DetermineGermlineContigPloidy \\
        --model ${ploidy_model} \\
        -I ${counts_hdf5} \\
        --output . \\
        --output-prefix ${sample_id}_ploidy

    # Optionally enforce curated biological sex metadata on the single projected query sample (sample_0)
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

// Stage 3b (CASE): Project one query sample against a single frozen COHORT interval shard model.
// Runs independently per (sample_id, shard_prefix) pair without retraining shard bias posteriors.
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
    # Infer per-shard integer CN posteriors for this query sample against the frozen COHORT model shard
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

// Stage 3c (CASE): Stitch all CASE-mode call shards for one query sample (--sample-index 0)
// against the frozen model shards and normalise raw segments to alt-only single-ALT VCFv4.2.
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
    // Sort call and model shards identically by directory name before passing paired flags to GATK
    def mem = gatk_mem_gb(task.memory, 8)
    def sort_shards = { shards -> (shards instanceof List ? shards : [shards]).sort { a, b -> a.name <=> b.name } }
    def sorted_call_shards  = sort_shards(call_shards)
    def sorted_model_shards = sort_shards(model_shards)
    def call_args  = sorted_call_shards .collect { c -> "--calls-shard-path ${c}" }.join(" \\\n        ")
    def model_args = sorted_model_shards.collect { m -> "--model-shard-path ${m}" }.join(" \\\n        ")
    """
    # Dynamically detect allosomal contigs (chrX/X/chrY/Y) present in the sequence dictionary
    allosomal_args=""
    for contig in chrX X chrY Y; do
        if awk -v c="SN:\${contig}" '\$1 == "@SQ" { for (i=2; i<=NF; i++) if (\$i == c) { found=1; exit } } END { exit !found }' "${dict}"; then
            allosomal_args="\${allosomal_args} --allosomal-contig \${contig}"
        fi
    done

    # Stitch per-shard CASE calls (always --sample-index 0) into genome-wide segments and copy ratios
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

    # Strip diploid reference/no-call segments, resolve <DEL>,<DUP> multiallelics to single ALT,
    # inject INFO/SVTYPE + signed INFO/SVLEN, and derive diploid GT from CN for downstream mergers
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

/**
 * End-to-end GATK-gCNV subworkflow supporting three hierarchical Bayesian execution regimes:
 *   1. Frozen pretrained CASE-only projection (`--gcnv_pretrained_model_dir`, supports N=1 singletons).
 *   2. Asymmetric Reference-Query split (`--reference_samples` >= 2 controls trained in sharded COHORT
 *      mode; remaining query probands projected one-way in CASE mode without perturbing the model).
 *   3. Standard full-cohort sharded COHORT mode when no certified reference subset is specified.
 */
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

    // Detect optional sex metadata and pre-trained frozen ploidy/shard models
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
        // Key each frozen shard model directory by its shard prefix (e.g. temp_0001_of_0036)
        def pretrained_model_shards_keyed = Channel.fromList(pretrained_model_shards_list)
            .map { m -> tuple(m.name.replace('-model', ''), m) }

        // Project every incoming sample onto the frozen ploidy-model (and patch sexinfo if given)
        DETERMINE_PLOIDY_CASE(
            COLLECT_READ_COUNTS.out.counts,
            pretrained_ploidy_ch,
            sexinfo_file
        )

        // Fan out each sample across all frozen interval shard models in parallel
        case_caller_in_ch = COLLECT_READ_COUNTS.out.counts
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)
            .combine(pretrained_model_shards_keyed)

        GERMLINE_CNV_CALLER_CASE(case_caller_in_ch)

        // Gather all per-shard CASE calls per sample and stitch genome-wide segments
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

        // Sort samples alphabetically so zero-based GATK sample indices are deterministic across runs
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

        // Extract ordered reference HDF5 paths, reference IDs, (index, id) pairs, and query stream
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

        // Key trained COHORT shard models by prefix and fan out every query sample across all shards
        model_shards_keyed_ch = GERMLINE_CNV_CALLER_COHORT.out.model
            .map { m -> tuple(m.name.replace('-model', ''), m) }

        case_caller_in_ch = query_counts_ch
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)
            .combine(model_shards_keyed_ch)

        GERMLINE_CNV_CALLER_CASE(case_caller_in_ch)

        // Regroup all per-shard CASE calls per query sample and stitch genome-wide segments
        case_post_in_ch = GERMLINE_CNV_CALLER_CASE.out.calls
            .groupTuple(by: 0)
            .join(DETERMINE_PLOIDY_CASE.out.ploidy_calls, by: 0, failOnMismatch: true)

        POSTPROCESS_CALLS_CASE(
            case_post_in_ch,
            GERMLINE_CNV_CALLER_COHORT.out.model.collect(),
            dict_ch
        )

        // Combine COHORT reference VCFs and CASE-projected query VCFs into a unified output stream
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
