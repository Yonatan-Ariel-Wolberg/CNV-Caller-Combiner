#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: XHMM (eXome Hidden Markov Model)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & MATHEMATICAL FORMULATION:
 * -------------------------------------------------------------------------------------------------
 * XHMM (Fromer et al., Am J Hum Genet 2012) is designed to call copy number variants from targeted
 * exome sequencing depth matrices by removing batch effects and systematic technical noise via
 * Principal Component Analysis (PCA) / Singular Value Decomposition (SVD).
 *
 * Let X be the N x M matrix of normalized read depths across N samples and M target capture intervals.
 * SVD factorizes X into orthonormal singular vectors:
 *
 *      X = U * Sigma * V^T
 *
 * Systematic technical biases (such as GC-wave patterns, sequencing lane effects, hybridisation batch
 * variation, and capture plate differences) dominate the principal components corresponding to the
 * largest singular values in Sigma.
 *
 * XHMM normalizes the depth matrix through a multi-step denoising pipeline:
 *   1. Filter extreme targets (GC < 0.1 or > 0.9; allosomes/MT excluded by default in mixed-sex cohorts;
 *      mean depth < 10x or > 500x) and outlier samples (parameterized depth/SD bounds).
 *   2. Mean-center target intervals strictly on certified reference controls (when >= 5 match) so
 *      PCA/SVD operates on an uncontaminated zero-mean reference matrix.
 *   3. Perform SVD and subtract the top K principal components (PVE_mean * 0.7) capturing systematic noise.
 *   4. Transform residual depths into z-scores: Z_{i,j} ~ Normal(0, 1).
 *   5. Genotype integer copy states using a 3-state Viterbi HMM (DEL, DIPLOID, DUP) with calibrated
 *      transition probabilities, then split into VCFv4.2 single-ALT per-sample records (Contract A).
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_VCF } from '../common/bgzip-sort-index.nf'

// =====================================================================================
// GLOBAL FILE INSTANTIATION & PARAMETERS
// =====================================================================================
params.ref                      = ''
params.probes                   = ''
params.xhmm_conf                = ''
params.xhmm_batch_size          = 50    // BAMs per GATK DepthOfCoverage job
params.xhmm_exclude_sex_chroms  = true  // Exclude chrX/chrY/chrM targets to prevent sex-driven PC1 distortion
params.xhmm_min_mean_target_rd  = 10
params.xhmm_max_mean_target_rd  = 500
params.xhmm_min_mean_sample_rd  = 25
params.xhmm_max_mean_sample_rd  = 500
params.xhmm_max_sd_sample_rd    = 300

ref       = file(params.ref       ?: 'NO_FILE', type: 'file')
probes    = file(params.probes    ?: 'NO_FILE', type: 'file')
xhmm_conf = file(params.xhmm_conf ?: 'NO_FILE', type: 'file')
outdir    = file(params.outdir, type: 'dir')

// =====================================================================================
// DEPTH OF COVERAGE & TARGET GC EXTRACTION
// =====================================================================================
process GATK_DOC {
    tag { "${sample_id}" }
    label 'gatk'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path("${sample_id}.DATA.sample_interval_summary"), emit: doc_summary

    script:
    mem = task.memory ? Math.max(2, (task.memory.toGiga() * 0.75).toInteger()) : 4
    """
    # Copy real index locally only when staged as a symlink so mtime is newer than BAM/CRAM without self-deleting
    if [ -L "${bai}" ]; then
        real_bai=\$(readlink -f "${bai}")
        rm -f "${bai}"
        cp "\$real_bai" "${bai}"
    fi
    touch "${bai}"

    gatk --java-options "-XX:+UseSerialGC -Xss456k -Xms2g -Xmx${mem}g -Djava.io.tmpdir=\$PWD" \\
        DepthOfCoverage \\
        -I ${bam} \\
        -L ${probes} \\
        -R ${ref} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --max-depth-per-sample 5000 \\
        --verbosity INFO \\
        --omit-depth-output-at-each-base true \\
        --omit-locus-table true \\
        --min-base-quality 0 \\
        --read-filter MappingQualityReadFilter \\
        --minimum-mapping-quality 20 \\
        --start 1 --stop 5000 --nBins 200 \\
        --include-ref-n-sites true \\
        --count-type COUNT_READS \\
        --output ${sample_id}.DATA
    """
}

// COMBINES GATK DEPTH-OF-COVERAGE OUTPUTS FOR MULTIPLE SAMPLES (AT SAME LOCI):
process COMBINE_DOC {
    tag { 'combine_doc' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(list)

    output:
    path("DATA.RD.txt"), emit: combined_doc

    script:
    """
    for i in *.sample_interval_summary; do
        tr ',' '\\t' < "\$i" > "\${i%.sample_interval_summary}.fixed_sample_interval_summary"
    done
    LC_ALL=C ls -1 *.fixed_sample_interval_summary | LC_ALL=C sort > the_list
    xhmm --mergeGATKdepths -o DATA.RD.raw.txt --GATKdepthsList the_list

    # Normalize sample row IDs by stripping trailing .md so certified reference matching aligns cleanly.
    # Use streaming Python instead of container mawk (which hard-aborts above 32,767 columns on exome target matrices).
    python3 -c '
import sys
with open("DATA.RD.raw.txt", "r", encoding="utf-8") as fin, open("DATA.RD.txt", "w", encoding="utf-8") as fout:
    for idx, line in enumerate(fin):
        if idx == 0:
            fout.write(line)
            continue
        sep = line.find("\\t")
        if sep == -1:
            sample = line.rstrip("\\r\\n")
            if sample.endswith(".md"):
                sample = sample[:-3]
            fout.write(sample + "\\n")
        else:
            sample = line[:sep]
            if sample.endswith(".md"):
                sample = sample[:-3]
            fout.write(sample + line[sep:])
'
    rm -f DATA.RD.raw.txt
    """
}

// CALCULATES PER-TARGET GC CONTENT AND BUILDS EXCLUDED TARGETS LIST (EXTREME GC + OPTIONAL ALLOSOMES/MT):
process CALC_GC_XHMM {
    tag { 'calc_gc' }
    label 'gatk'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    output:
    path("DATA.locus_GC.txt"), emit: gc_targets
    path("extreme_gc_targets.txt"), emit: extreme_gc_targets

    script:
    def mem = task.memory ? Math.max(2, (task.memory.toGiga() * 0.75).toInteger()) : 4
    def excl_sex = params.get('xhmm_exclude_sex_chroms', true) ? 'true' : 'false'
    """
    gatk --java-options "-Xmx${mem}g" AnnotateIntervals \\
        -R ${ref} \\
        -L ${probes} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        -O gc.tmp

    awk 'BEGIN{FS=OFS="\\t"} !/^@/ && !/^CONTIG/ { print \$1":"\$2"-"\$3, \$4 }' gc.tmp > DATA.locus_GC.txt
    awk -v excl_sex="${excl_sex}" '{
        is_extreme_gc = (\$2 < 0.1 || \$2 > 0.9);
        is_sex_or_mt  = (\$1 ~ /^(chr)?[XYM]:/ || \$1 ~ /^(chr)?MT:/);
        if (is_extreme_gc || (excl_sex == "true" && is_sex_or_mt)) print \$1;
    }' DATA.locus_GC.txt > extreme_gc_targets.txt
    """
}

// FILTERS SAMPLES/TARGETS AND MEAN-CENTERS TARGETS STRICTLY ON CERTIFIED CONTROLS (WHEN >= 5 MATCH):
process FILTER_SAMPLES {
    tag { 'filter_samples' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(combined_doc)
    path(extreme_gc_targets)
    path(ref_samples_file)

    output:
    path("DATA.filtered_centered.RD.txt"), emit: filtered_centered
    path("DATA.filtered_centered.RD.txt.filtered_targets.txt"), emit: excluded_filtered_targets
    path("DATA.filtered_centered.RD.txt.filtered_samples.txt"), emit: excluded_filtered_samples

    script:
    def has_ref          = (ref_samples_file.name != 'NO_REF_SAMPLES_FILE') ? 'true' : 'false'
    def min_mean_target  = params.get('xhmm_min_mean_target_rd', 10)
    def max_mean_target  = params.get('xhmm_max_mean_target_rd', 500)
    def min_mean_sample  = params.get('xhmm_min_mean_sample_rd', 25)
    def max_mean_sample  = params.get('xhmm_max_mean_sample_rd', 500)
    def max_sd_sample    = params.get('xhmm_max_sd_sample_rd', 300)
    """
    # 1. Filter targets and samples without cohort-wide centering first
    xhmm --matrix -r DATA.RD.txt \\
        -o DATA.filtered_uncentered.RD.txt \\
        --outputExcludedTargets DATA.filtered_centered.RD.txt.filtered_targets.txt \\
        --outputExcludedSamples DATA.filtered_centered.RD.txt.filtered_samples.txt \\
        --excludeTargets extreme_gc_targets.txt \\
        --minTargetSize 10 --maxTargetSize 10000 \\
        --minMeanTargetRD ${min_mean_target} --maxMeanTargetRD ${max_mean_target} \\
        --minMeanSampleRD ${min_mean_sample} --maxMeanSampleRD ${max_mean_sample} \\
        --maxSdSampleRD ${max_sd_sample}

    # 2. Compute per-target means strictly on certified reference controls (when >= 5 match) so
    #    DATA.ref_only.RD.txt has exact zero column means prior to SVD/PCA without query contamination.
    #    Streaming Python avoids mawk's 32,767-column fatal limit on whole-exome target matrices.
    python3 - "${has_ref}" "${ref_samples_file}" <<'PYEOF'
import sys

has_ref = sys.argv[1] == "true"
ref_file = sys.argv[2]
ref_set = set()
if has_ref:
    try:
        with open(ref_file, "r", encoding="utf-8") as rf:
            for line in rf:
                s = line.strip()
                if s.endswith(".md"):
                    s = s[:-3]
                if s:
                    ref_set.add(s)
    except OSError:
        pass

in_path = "DATA.filtered_uncentered.RD.txt"
out_path = "DATA.filtered_centered.RD.txt"

n_cols = 0
n_all = 0
n_ref = 0
sum_all = []
sum_ref = []

with open(in_path, "r", encoding="utf-8") as fin:
    header = fin.readline()
    if header:
        hdr_cols = header.rstrip("\\r\\n").split("\\t")
        n_cols = max(0, len(hdr_cols) - 1)
        sum_all = [0.0] * n_cols
        sum_ref = [0.0] * n_cols
    for line in fin:
        parts = line.rstrip("\\r\\n").split("\\t")
        if not parts or not parts[0]:
            continue
        sid = parts[0]
        in_r = sid in ref_set
        n_all += 1
        if in_r:
            n_ref += 1
        vals = parts[1:]
        m = min(len(vals), n_cols)
        for j in range(m):
            v = float(vals[j])
            sum_all[j] += v
            if in_r:
                sum_ref[j] += v

use_ref = n_ref >= 5
denom = float(n_ref if use_ref else n_all)
if denom > 0.0:
    src_sums = sum_ref if use_ref else sum_all
    means = [s / denom for s in src_sums]
else:
    means = [0.0] * n_cols

if use_ref:
    sys.stderr.write(
        f"[XHMM Two-Tier] Centered {n_cols} targets using {n_ref} certified reference controls (out of {n_all} retained samples).\\n"
    )
else:
    sys.stderr.write(
        f"[XHMM] Centered {n_cols} targets using all {n_all} retained cohort samples.\\n"
    )

with open(in_path, "r", encoding="utf-8") as fin, open(out_path, "w", encoding="utf-8") as fout:
    header = fin.readline()
    if header:
        fout.write(header)
    for line in fin:
        parts = line.rstrip("\\r\\n").split("\\t")
        if not parts or not parts[0]:
            continue
        vals = parts[1:]
        centered = [f"{float(v) - means[j]:.6f}" for j, v in enumerate(vals[:n_cols])]
        fout.write(parts[0] + "\\t" + "\\t".join(centered) + "\\n")
PYEOF

    rm -f DATA.filtered_uncentered.RD.txt
    """
}

// RUNS PCA ON MEAN-CENTERED DATA (restricted to certified reference controls when params.reference_samples is set):
process RUN_PCA {
    tag { 'run_pca' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(filtered_centered)
    path(ref_samples_file)

    output:
    tuple val("pca_data"), path("DATA.RD_PCA*"), emit: pca_data

    script:
    def has_ref = (ref_samples_file.name != 'NO_REF_SAMPLES_FILE')
    """
    if [ "${has_ref}" = "true" ] && [ -f "${ref_samples_file}" ]; then
        python3 - "${ref_samples_file}" <<'PYEOF'
import sys

ref_file = sys.argv[1]
keep = set()
with open(ref_file, "r", encoding="utf-8") as rf:
    for line in rf:
        s = line.strip()
        if s.endswith(".md"):
            s = s[:-3]
        if s:
            keep.add(s)

with open("DATA.filtered_centered.RD.txt", "r", encoding="utf-8") as fin, open("DATA.ref_only.RD.txt", "w", encoding="utf-8") as fout:
    for idx, line in enumerate(fin):
        if idx == 0:
            fout.write(line)
            continue
        sep = line.find("\\t")
        sid = line[:sep] if sep != -1 else line.rstrip("\\r\\n")
        if sid in keep:
            fout.write(line)
PYEOF
        n_ref=\$((\$(wc -l < DATA.ref_only.RD.txt) - 1))
        if [ "\${n_ref}" -ge 5 ]; then
            echo "[XHMM Two-Tier] Computing SVD/PCA strictly on \${n_ref} zero-mean certified reference controls from ${ref_samples_file}"
            xhmm --PCA -r DATA.ref_only.RD.txt --PCAfiles DATA.RD_PCA
        else
            echo "[XHMM WARNING] Only \${n_ref} certified samples matched in matrix (<5). Falling back to full cohort PCA."
            xhmm --PCA -r DATA.filtered_centered.RD.txt --PCAfiles DATA.RD_PCA
        fi
    else
        xhmm --PCA -r DATA.filtered_centered.RD.txt --PCAfiles DATA.RD_PCA
    fi
    """
}

// NORMALIZES MEAN-CENTERED DATA USING PCA INFORMATION:
process NORMALISE_PCA {
    tag { 'norm_pca' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(filtered_centered)
    tuple val(pca), path(pca_data)

    output:
    path("DATA.PCA_normalized.txt"), emit: data_pca_norm

    script:
    """
    xhmm --normalize -r DATA.filtered_centered.RD.txt \\
        --PCAfiles DATA.RD_PCA \\
        --normalizeOutput DATA.PCA_normalized.txt \\
        --PCnormalizeMethod PVE_mean --PVE_mean_factor 0.7
    """
}

// FILTERS AND Z-SCORE CENTERS (BY SAMPLE) THE PCA-NORMALIZED DATA:
process FILTER_ZSCORE {
    tag { 'filter_zscore' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(data_pca_norm)

    output:
    path("DATA.PCA_normalized.filtered.sample_zscores.RD.txt"), emit: pca_norm_zscore
    path("DATA.PCA_normalized.filtered.sample_zscores.RD.txt.filtered_targets.txt"), emit: excluded_zscore_targets
    path("DATA.PCA_normalized.filtered.sample_zscores.RD.txt.filtered_samples.txt"), emit: excluded_zscore_samples

    script:
    """
    xhmm --matrix -r DATA.PCA_normalized.txt \\
        --centerData --centerType sample --zScoreData \\
        -o DATA.PCA_normalized.filtered.sample_zscores.RD.txt \\
        --outputExcludedTargets DATA.PCA_normalized.filtered.sample_zscores.RD.txt.filtered_targets.txt \\
        --outputExcludedSamples DATA.PCA_normalized.filtered.sample_zscores.RD.txt.filtered_samples.txt \\
        --maxSdTargetRD 30
    """
}

// FILTERS ORIGINAL READ-DEPTH DATA TO BE THE SAME AS FILTERED, NORMALIZED DATA:
process FILTER_RD {
    tag { 'filter_rd' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(combined_doc)
    path(excluded_filtered_targets)
    path(excluded_zscore_targets)
    path(excluded_filtered_samples)
    path(excluded_zscore_samples)

    output:
    path("DATA.same_filtered.RD.txt"), emit: orig_filtered

    script:
    """
    xhmm --matrix -r DATA.RD.txt \\
        --excludeTargets DATA.filtered_centered.RD.txt.filtered_targets.txt \\
        --excludeTargets DATA.PCA_normalized.filtered.sample_zscores.RD.txt.filtered_targets.txt \\
        --excludeSamples DATA.filtered_centered.RD.txt.filtered_samples.txt \\
        --excludeSamples DATA.PCA_normalized.filtered.sample_zscores.RD.txt.filtered_samples.txt \\
        -o DATA.same_filtered.RD.txt
    """
}

// DISCOVERS CNVS IN NORMALIZED DATA:
process DISCOVER_CNVS {
    tag { 'discover_cnvs' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(orig_filtered)
    path(pca_norm_zscore)

    output:
    path("*"), emit: cnvs

    script:
    """
    xhmm --discover -p ${xhmm_conf} \\
        -r DATA.PCA_normalized.filtered.sample_zscores.RD.txt \\
        -R DATA.same_filtered.RD.txt \\
        -c DATA.xcnv -a DATA.aux_xcnv -s DATA
    """
}

// GENOTYPES DISCOVERED CNVS IN ALL SAMPLES:
process GENOTYPE_CNVS {
    tag { 'genotype_cnvs' }
    label 'xhmm'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(orig_filtered)
    path(pca_norm_zscore)
    path(cnvs)

    output:
    path("*"), emit: genotypes

    script:
    """
    xhmm --genotype -p ${xhmm_conf} \\
        -r DATA.PCA_normalized.filtered.sample_zscores.RD.txt \\
        -R DATA.same_filtered.RD.txt \\
        -g DATA.xcnv -F ${ref} \\
        -v DATA.vcf
    """
}

// SPLITS COMBINED VCF INTO VCFv4.2 COMPLIANT SINGLE-ALT PER-SAMPLE VCFs (Contract A: AUD-019, AUD-060)
process SPLIT_VCF {
    tag { 'split_vcf' }
    label 'bcftools'
    publishDir "${outdir}/out_XHMM", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path vcf_file
    path fasta_fai

    output:
    path("*_XHMM_output.vcf"), optional: true, emit: individual_vcfs

    script:
    """
    # Inject reference contig headers from FAI if not already present in DATA.vcf
    if ! grep -q '^##contig=' "${vcf_file}"; then
        awk '{printf("##contig=<ID=%s,length=%s>\\n", \$1, \$2)}' "${fasta_fai}" > contigs.hdr
        sed -e '/##fileformat/r contigs.hdr' "${vcf_file}" > temp.vcf
    else
        cp "${vcf_file}" temp.vcf
    fi

    # Split multi-sample XHMM VCF into strictly VCFv4.2 compliant single-ALT per-sample VCFs:
    #   - Resolve CHROM prefix strictly against fasta_fai (no blind chr-prefixing on GRCh37)
    #   - Rewrite ALT to single symbolic <DEL> or <DUP>
    #   - Slice all Number=A FORMAT fields (SQ, EQ, NQ, LQ, RQ) and Number=A INFO fields (AC, AF, DSCVR) to 1 scalar
    #   - Rewrite PL (Number=G) to 3 diploid 1-ALT values (pl_dip, pl_alt, pl_alt)
    #   - Emit diploid GT (1/1 for DEL with numeric ORD <= 1.0, else 0/1)
    #   - Emit INFO/SVTYPE (DEL|DUP) and signed INFO/SVLEN (negative for DEL, positive for DUP)
    for sample in \$(bcftools query -l temp.vcf); do
        sample_clean=\$(echo "\${sample}" | sed 's/\\.md\$//')
        bcftools view -s "\${sample}" -i 'GT!="." && GT!="0" && GT!="./." && GT!="0/0"' temp.vcf \\
        | awk -v smp_clean="\${sample_clean}" -v fai="${fasta_fai}" '
        BEGIN {
            FS = OFS = "\\t";
            has_svtype_hdr = 0;
            has_svlen_hdr  = 0;
            chr_pref = 0;
            bare_num = 0;

            # Load exact reference contigs from FAI
            while ((getline line < fai) > 0) {
                split(line, fp, "\\t");
                if (fp[1] != "") {
                    fai_contigs[fp[1]] = 1;
                    if (fp[1] ~ /^chr[0-9]+\$/) chr_pref++;
                    else if (fp[1] ~ /^[0-9]+\$/) bare_num++;
                }
            }
            close(fai);
            use_chr_prefix = (chr_pref >= bare_num);

            # Pre-seed canonical XHMM Number=A fields (augmented dynamically from VCF header)
            fmt_num_a["SQ"] = 1; fmt_num_a["EQ"] = 1; fmt_num_a["NQ"] = 1;
            fmt_num_a["LQ"] = 1; fmt_num_a["RQ"] = 1;
            info_num_a["AC"] = 1; info_num_a["AF"] = 1; info_num_a["DSCVR"] = 1;
        }
        /^##fileformat=/ {
            print "##fileformat=VCFv4.2";
            next;
        }
        /^##/ {
            if (\$0 ~ /^##INFO=<ID=SVTYPE,/) has_svtype_hdr = 1;
            if (\$0 ~ /^##INFO=<ID=SVLEN,/)  has_svlen_hdr  = 1;
            if (\$0 ~ /^##FORMAT=<ID=/ && \$0 ~ /Number=A/) {
                id = \$0; sub(/^##FORMAT=<ID=/, "", id); sub(/,.*/, "", id);
                fmt_num_a[id] = 1;
            }
            if (\$0 ~ /^##INFO=<ID=/ && \$0 ~ /Number=A/) {
                id = \$0; sub(/^##INFO=<ID=/, "", id); sub(/,.*/, "", id);
                info_num_a[id] = 1;
            }
            print;
            next;
        }
        /^#CHROM/ {
            if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant (DEL or DUP)\\">";
            if (!has_svlen_hdr)  print "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\\"Signed length of structural variant (negative for DEL, positive for DUP)\\">";
            print \$1, \$2, \$3, \$4, \$5, \$6, \$7, \$8, \$9, smp_clean;
            next;
        }
        {
            # 1. Resolve CHROM matching reference FAI
            raw_chr = \$1;
            bare = raw_chr;
            sub(/^chr/, "", bare);
            pref = "chr" bare;
            if (raw_chr in fai_contigs)      chrom = raw_chr;
            else if (pref in fai_contigs)    chrom = pref;
            else if (bare in fai_contigs)    chrom = bare;
            else                             chrom = use_chr_prefix ? pref : bare;

            # 2. Parse FORMAT and sample values
            n_fmt = split(\$9, fkeys, ":");
            n_val = split(\$10, fvals, ":");
            gt = (n_val >= 1) ? fvals[1] : ".";

            # 3. Determine called ALT allele (1 = DEL, 2 = DUP when multi-ALT; 1 if already single-ALT)
            alt_idx = 0;
            svtype  = "";
            alt_allele = "";
            if (\$5 == "<DEL>" || \$5 == "DEL") {
                alt_idx = 1; svtype = "DEL"; alt_allele = "<DEL>";
            } else if (\$5 == "<DUP>" || \$5 == "DUP") {
                alt_idx = 1; svtype = "DUP"; alt_allele = "<DUP>";
            } else if (gt == "1" || gt == "0/1" || gt == "1/1" || gt == "0|1" || gt == "1|0" || gt == "1|1") {
                alt_idx = 1; svtype = "DEL"; alt_allele = "<DEL>";
            } else if (gt == "2" || gt == "0/2" || gt == "2/2" || gt == "0|2" || gt == "2|0" || gt == "2|2") {
                alt_idx = 2; svtype = "DUP"; alt_allele = "<DUP>";
            } else {
                next;
            }

            # 4. Find ORD (original read depth) to assign diploid GT (1/1 for hom-DEL with ORD <= 1.0, else 0/1)
            ord_val = "";
            for (i = 1; i <= n_fmt; i++) {
                if (fkeys[i] == "ORD" && i <= n_val) {
                    ord_val = fvals[i];
                    break;
                }
            }
            if (svtype == "DEL" && ord_val ~ /^[-+]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)\$/ && (ord_val + 0.0) <= 1.0) {
                new_gt = "1/1";
            } else {
                new_gt = "0/1";
            }

            # 5. Slice Number=A FORMAT fields to 1 scalar and rewrite PL (Number=G) for diploid 1-ALT
            for (i = 1; i <= n_fmt; i++) {
                key = fkeys[i];
                val = (i <= n_val) ? fvals[i] : ".";
                if (key == "GT") {
                    fvals[i] = new_gt;
                } else if (key in fmt_num_a) {
                    nv = split(val, parts, ",");
                    if (nv >= alt_idx) fvals[i] = parts[alt_idx];
                    else if (nv >= 1)  fvals[i] = parts[1];
                } else if (key == "PL") {
                    np = split(val, plp, ",");
                    if (np == 3) {
                        p_alt = (alt_idx == 1) ? plp[2] : plp[3];
                        fvals[i] = plp[1] "," p_alt "," p_alt;
                    } else if (np == 6) {
                        if (alt_idx == 1) fvals[i] = plp[1] "," plp[2] "," plp[3];
                        else              fvals[i] = plp[1] "," plp[4] "," plp[6];
                    }
                }
            }
            new_sample = fvals[1];
            for (i = 2; i <= n_fmt; i++) {
                new_sample = new_sample ":" ((i <= n_val) ? fvals[i] : ".");
            }

            # 6. Slice Number=A INFO fields, extract END, and inject INFO/SVTYPE + signed INFO/SVLEN
            end_val = "";
            n_inf = split(\$8, inf_parts, ";");
            new_info = "";
            saw_svtype = 0;
            saw_svlen  = 0;
            for (i = 1; i <= n_inf; i++) {
                tok = inf_parts[i];
                if (tok == "" || tok == ".") continue;
                eq = index(tok, "=");
                if (eq > 0) {
                    ik = substr(tok, 1, eq - 1);
                    iv = substr(tok, eq + 1);
                    if (ik == "END") {
                        end_val = iv + 0;
                    } else if (ik == "SVTYPE") {
                        tok = "SVTYPE=" svtype;
                        saw_svtype = 1;
                    } else if (ik == "SVLEN") {
                        saw_svlen = 1;
                        continue;
                    } else if (ik in info_num_a) {
                        ni = split(iv, ivp, ",");
                        sel = (ni >= alt_idx) ? ivp[alt_idx] : ivp[1];
                        tok = ik "=" sel;
                    }
                }
                new_info = (new_info == "") ? tok : (new_info ";" tok);
            }

            pos_i = \$2 + 0;
            if (end_val == "" || end_val < pos_i) end_val = pos_i;
            span = end_val - pos_i + 1;
            svlen = (svtype == "DEL") ? -span : span;

            if (!saw_svtype) {
                new_info = (new_info == "") ? ("SVTYPE=" svtype) : (new_info ";SVTYPE=" svtype);
            }
            new_info = new_info ";SVLEN=" svlen;

            print chrom, \$2, \$3, \$4, alt_allele, \$6, \$7, new_info, \$9, new_sample;
        }
        ' > "\${sample_clean}_XHMM_output.vcf"
    done
    rm -f temp.vcf contigs.hdr
    """
}


// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

workflow XHMM {
    take:
    bam_ch  // channel: tuple(sample_id, bam, bai)

    main:
    // Step 1: Calculate depth of coverage per sample in parallel
    GATK_DOC(bam_ch)

    // Step 2: Combine all individual depth-of-coverage outputs
    COMBINE_DOC(GATK_DOC.out.doc_summary.collect())

    // Step 3: Calculate per-target GC content and identify extreme GC (+ optional sex/MT) targets
    CALC_GC_XHMM()

    // Resolve optional certified reference pool for uncontaminated target centering and SVD/PCA
    def ref_samples_path = (params.get('reference_samples', null) && file(params.reference_samples).exists())
        ? file(params.reference_samples)
        : file('NO_REF_SAMPLES_FILE')

    // Step 4: Filter samples/targets and mean-center targets strictly on certified controls when >= 5 match
    FILTER_SAMPLES(COMBINE_DOC.out.combined_doc, CALC_GC_XHMM.out.extreme_gc_targets, ref_samples_path)

    // Step 5: Run PCA on zero-mean certified reference matrix (or full cohort if undivided)
    RUN_PCA(FILTER_SAMPLES.out.filtered_centered, ref_samples_path)

    // Step 6: Normalize mean-centered data using PCA information
    NORMALISE_PCA(FILTER_SAMPLES.out.filtered_centered, RUN_PCA.out.pca_data)

    // Step 7: Filter and z-score center the PCA-normalized data
    FILTER_ZSCORE(NORMALISE_PCA.out.data_pca_norm)

    // Step 8: Filter original read-depth data to match the normalized filtered data
    FILTER_RD(
        COMBINE_DOC.out.combined_doc,
        FILTER_SAMPLES.out.excluded_filtered_targets,
        FILTER_ZSCORE.out.excluded_zscore_targets,
        FILTER_SAMPLES.out.excluded_filtered_samples,
        FILTER_ZSCORE.out.excluded_zscore_samples
    )

    // Step 9: Discover CNVs in the normalized data
    DISCOVER_CNVS(FILTER_RD.out.orig_filtered, FILTER_ZSCORE.out.pca_norm_zscore)

    // Step 10: Genotype discovered CNVs across all samples
    GENOTYPE_CNVS(
        FILTER_RD.out.orig_filtered,
        FILTER_ZSCORE.out.pca_norm_zscore,
        DISCOVER_CNVS.out.cnvs
    )

    // Step 11: Split the combined VCF into VCFv4.2 single-ALT per-sample VCFs (honoring params.fai)
    vcf_ch = GENOTYPE_CNVS.out.genotypes
        .flatten()
        .filter { it.name == 'DATA.vcf' }

    def xhmm_fai = (params.get('fai', null) && file(params.fai).exists())
        ? file(params.fai)
        : file((params.ref ?: 'NO_FILE') + '.fai')

    SPLIT_VCF(vcf_ch, xhmm_fai)

    // Step 12: Compress, sort, index, and annotate raw per-sample VCFs with TOOL=XHMM
    BGZIP_SORT_INDEX_VCF(SPLIT_VCF.out.individual_vcfs.flatten(), 'XHMM', 'out_XHMM')

    emit:
    sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
    sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
}
