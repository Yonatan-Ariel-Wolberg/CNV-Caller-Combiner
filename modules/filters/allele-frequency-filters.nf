#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: allele-frequency-filters.nf (Adaptive Cohort Rarity & Multi-Population Filtering)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & PURIFYING SELECTION GATING:
 * -------------------------------------------------------------------------------------------------
 * In clinical genomics and rare disease diagnostics, population allele frequency is the single most
 * effective orthogonal filter for isolating candidate pathogenic structural variants. High-penetrance
 * neurodevelopmental disorders are subject to intense negative selection, constraining causal variants
 * to ultra-rare frequencies (AF <= 1% or private singletons).
 *
 * This module executes two complementary filtering regimes:
 *   1. Adaptive Cohort-Size Dependent Internal Allele Frequency (AF_internal^thresh(N)):
 *      Applying a fixed static percentage (e.g. 1%) across variable cohort sizes introduces severe
 *      discretization artifacts: in small cohorts (N=20), a single heterozygous carrier (AC=1) has
 *      an allele frequency of 1/(2*20) = 2.5% > 1%, meaning a rigid 1% filter paradoxically destroys
 *      genuine private singletons!
 *      To solve this, our adaptive gating function scales with cohort size N:
 *          K_allowed(N) = 1 (if N < 30); max(1, floor(0.05 * N)) (if 30 <= N < 100); max(2, floor(0.01 * N)) (if N >= 100)
 *          AF_internal^thresh(N) = K_allowed(N) / (2 * N)
 *      This preserves singletons in small cohorts while enforcing strict rarity (<0.5%) in large cohorts.
 *   2. Multi-Population Maximum Allele Frequency (AF_POPMAX <= 1%):
 *      Cross-references external population reference catalogs (gnomAD-SV, 1000 Genomes, H3Africa)
 *      and decomposes them into constituent ancestral subpopulations (AFR, NFE, SAS, EAS, AMR, etc.).
 *      Variants exceeding 1% in ANY subpopulation are flagged with their exact exclusion driver
 *      (e.g., 'gnomAD_AFR (AF=0.065 > 0.010)') and segregated into benign polymorphic baselines.
 * =================================================================================================
 */

// =====================================================================================
// PARAMETERS FOR ALLELE FREQUENCY FILTERS
// =====================================================================================

params.total_samples        = 90
params.max_af               = 0.05
params.max_pop_af           = 0.01
params.pop_tracks           = null // Flexible string: "AFR=/path/afr.bed,NFE=/path/nfe.bed,..."
params.pop_tracks_manifest  = null // Manifest TSV/CSV: subpopulation_name, track_path
params.pop_vcf              = null // Multi-population VCF (e.g. gnomAD-SV)
params.gnomad_afr           = null
params.thousand_g_lwk       = null
params.gnomad_nfe           = null
params.gnomad_sas           = null
params.gnomad_eas           = null
params.gnomad_amr           = null
params.gnomad_fin           = null
params.gnomad_mid           = null
params.gnomad_asj           = null

process FILTER_RARE_CNVS {
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort", mode: 'copy'

    input:
    tuple val(run_name), path(cohort_tsv)

    output:
    tuple val(run_name), path('DDD_Cohort_Rare_CNVs.csv'), path('rare_regions.tsv'), emit: rare_data
    tuple val(run_name), path('DDD_Cohort_PopMax_Excluded_CNVs.csv'), emit: excluded_data, optional: true

    script:
    def pop_args = []
    if (params.pop_tracks)          pop_args << "--pop-tracks \"${params.pop_tracks}\""
    if (params.pop_tracks_manifest) pop_args << "--pop-tracks-manifest \"${params.pop_tracks_manifest}\""
    if (params.pop_vcf)             pop_args << "--pop-vcf \"${params.pop_vcf}\""
    if (params.gnomad_afr)          pop_args << "--gnomad-afr \"${params.gnomad_afr}\""
    if (params.thousand_g_lwk)      pop_args << "--thousand-g-lwk \"${params.thousand_g_lwk}\""
    if (params.gnomad_nfe)          pop_args << "--gnomad-nfe \"${params.gnomad_nfe}\""
    if (params.gnomad_sas)          pop_args << "--gnomad-sas \"${params.gnomad_sas}\""
    if (params.gnomad_eas)          pop_args << "--gnomad-eas \"${params.gnomad_eas}\""
    if (params.gnomad_amr)          pop_args << "--gnomad-amr \"${params.gnomad_amr}\""
    if (params.gnomad_fin)          pop_args << "--gnomad-fin \"${params.gnomad_fin}\""
    if (params.gnomad_mid)          pop_args << "--gnomad-mid \"${params.gnomad_mid}\""
    if (params.gnomad_asj)          pop_args << "--gnomad-asj \"${params.gnomad_asj}\""
    def pop_args_str = pop_args.join(" ")
    """
    python3 "${projectDir}/bin/filter-rare-cnvs-ddduk-90.py" \\
        --input-tsv "${cohort_tsv}" \\
        --output-csv "DDD_Cohort_Rare_CNVs.csv" \\
        --output-excluded-csv "DDD_Cohort_PopMax_Excluded_CNVs.csv" \\
        --total-samples ${params.get('total_samples', 90)} \\
        --max-af ${params.get('max_af', 0.05)} \\
        --max-pop-af ${params.get('max_pop_af', 0.01)} \\
        --output-regions "rare_regions.tsv" \\
        ${pop_args_str}
    """
}

process FILTER_VCF_BY_RARE_REGIONS {
    label 'bcftools'
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort", mode: 'copy'

    input:
    tuple val(run_name), path(merged_vcf), path(rare_regions)

    output:
    tuple val(run_name), path('cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz'), emit: rare_vcf
    tuple val(run_name), path('cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi'), emit: rare_tbi
    path('cohort_rare.vcf'), emit: uncompressed_vcf, optional: true
    path('frequency-filtered.cohort.cnv.vcf.gz'), emit: legacy_rare_vcf, optional: true

    script:
    def final_name = "cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    # Sort and compress regions
    sort -k1,1 -k2,2n ${rare_regions} | bgzip -c > regions.bed.gz
    tabix -p bed regions.bed.gz

    # Ensure input VCF is indexed for region querying
    if [ ! -f "${merged_vcf}.tbi" ] && [ ! -f "${merged_vcf}.csi" ]; then
        tabix -f -p vcf "${merged_vcf}"
    fi

    # Filter cohort VCF by rare regions, sort to guarantee coordinate order, outputting harmonized bgzipped and tabix-indexed VCF
    bcftools view -R regions.bed.gz ${merged_vcf} -O u | bcftools sort -O z -o ${final_name}
    tabix -f -p vcf ${final_name}

    # Backward-compatibility aliases
    cp ${final_name} frequency-filtered.cohort.cnv.vcf.gz
    cp ${final_name}.tbi frequency-filtered.cohort.cnv.vcf.gz.tbi
    bcftools view ${final_name} > cohort_rare.vcf
    """
}

// Backward-compatibility wrappers for legacy pipelines
workflow filterRareCnvs {
    take: cohort_ch
    main:
        FILTER_RARE_CNVS(cohort_ch)
    emit:
        rare_data = FILTER_RARE_CNVS.out.rare_data
}

workflow filterVcfByRareRegions {
    take: vcf_and_regions
    main:
        FILTER_VCF_BY_RARE_REGIONS(vcf_and_regions)
    emit:
        rare_vcf = FILTER_VCF_BY_RARE_REGIONS.out.rare_vcf
        rare_tbi = FILTER_VCF_BY_RARE_REGIONS.out.rare_tbi
}
