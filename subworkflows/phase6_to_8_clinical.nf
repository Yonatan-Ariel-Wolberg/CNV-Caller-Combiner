#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW: subworkflows/phase6_to_8_clinical.nf
 * =================================================================================================
 * Part 2: Clinical Utility (Phases 6-8, Stages 16-20)
 *
 *   - Phase 6, Stage 16 : Internal Allele Frequency (IAF) Filtering (`PHASE6_IAF_FILTER`)
 *                         Flattens cohort genotypes, computes adaptive cohort IAF (`max_af`), and
 *                         slices the cohort VCF strictly to rare clinical candidates.
 *   - Phase 7, Stage 17 : Variant Annotation & ACMG Scoring via AnnotSV (`PHASE7_ANNOTATE_AND_SCORE`)
 *                         Auto-downloads AnnotSV DB when `--annotsv_db` is omitted, stratifies
 *                         5-tier ACMG classes, and computes post-annotation clinical quality metrics.
 *   - Phase 7, Stage 18 : Independent ACMG Scoring via ClassifyCNV (`runClassifyCNV`).
 *   - Phase 8, Stage 19 : Static Visualisation via SeeNV (`PHASE8_VISUALISE`).
 *   - Phase 8, Stage 20 : Interactive Offline Visualisation via IGV (`PHASE8_VISUALISE`, strictly
 *                         carrier-only per-sample VCF slicing via `SPLIT_COHORT_VCF`).
 *
 * Every phase subworkflow here is shared directly between end-to-end (`local`, `diagnostic`, `full`)
 * and standalone (`--workflow iaf`, `annotate`, `classifycnv`, `seenv`, `igv`, `visualize`) modes,
 * guaranteeing 100% Staged == Continuous clinical parity.
 * =================================================================================================
 */

include { extract_sample_id_from_vcf } from '../modules/common/vcf_helpers.nf'

include {
    SPLIT_COHORT_VCF;
    bcftoolsFlattenCohort
} from '../modules/consensus/consensus-postprocess.nf'

include {
    filterRareCnvs;
    filterVcfByRareRegions
} from '../modules/filters/allele-frequency-filters.nf'

include { QUARANTINE_OUTLIER_SAMPLES } from '../modules/filters/sample-quarantine.nf'

include {
    DOWNLOAD_ANNOTSV_DB;
    SYNC_RARE_CSV_WITH_VCF;
    runAnnotSV;
    addACMGAnnotations;
    stratifyVcfByAcmg
} from '../modules/annotation/annotsv.nf'

include { runClassifyCNV }                from '../modules/annotation/classifycnv.nf'
include { SCORE_ANNOTSV_FUNCTIONAL }      from '../modules/annotation/functional-annotation-scoring.nf'
include { PHEN2GENE_COHORT_PRIORITIZATION } from '../modules/annotation/phen2gene.nf'
include { ANALYZE_CNV_QUALITY_METRICS }   from '../modules/evaluation/quality-metric-evaluation.nf'
include { EVALUATE_ACMG_CSV; PLOT_EVALUATION_METRICS } from '../modules/evaluation/performance-metric-evaluation.nf'
include { SEENV_BUILD_COHORT_DB; SEENV_GENERATE_INFOGRAPHICS } from '../modules/visualization/modules-seenv.nf'
include { GENERATE_IGV_REPORT }           from '../modules/visualization/modules-igv.nf'

/**
 * Phase 6, Stage 16: Internal Allele Frequency (IAF) Filtering
 */
workflow PHASE6_IAF_FILTER {
    take:
        cohort_vcf_ch   // [ run_name, cohort_vcf ]

    main:
        bcftoolsFlattenCohort(cohort_vcf_ch)
        filterRareCnvs(bcftoolsFlattenCohort.out.cohort_tsv)
        def slice_joined = cohort_vcf_ch.join(filterRareCnvs.out.rare_data)
        filterVcfByRareRegions(slice_joined.map { [ it[0], it[1], it[3] ] })

        def rare_vcf_out = filterVcfByRareRegions.out.rare_vcf
        if (params.get('quarantine_outlier_samples', false)) {
            def qc_pen_param = params.get('sample_qc_penalties', null)
            def qc_pen_ch = Channel.value(qc_pen_param && file(qc_pen_param).exists() ? file(qc_pen_param) : [])
            QUARANTINE_OUTLIER_SAMPLES(rare_vcf_out, qc_pen_ch)
            rare_vcf_out = QUARANTINE_OUTLIER_SAMPLES.out.quarantined_vcf
        }

    emit:
        rare_vcf  = rare_vcf_out
        rare_data = filterRareCnvs.out.rare_data
}

/**
 * Phase 7, Stages 17-18: Variant Annotation (AnnotSV) & Independent ACMG Scoring (ClassifyCNV)
 */
workflow PHASE7_ANNOTATE_AND_SCORE {
    take:
        vcf_for_annotsv          // [ run_name, vcf ]
        rare_data_ch             // [ run_name, rare_csv, rare_bed, ... ] (may be empty if IAF skipped)
        ch_refined_intrasample   // [ sample_id, vcf ] (optional, for quality metrics; may be empty)
        has_rare_csv             // boolean: whether Stage 16 rare_data_ch is populated
        sync_rare_csv            // boolean: true for Pathway IAF + CatBoost to prune CatBoost-rejected rows

    main:
        def annotsv_db_ch
        if (params.get('annotsv_db', false)) {
            annotsv_db_ch = Channel.value(file(params.annotsv_db))
        } else {
            DOWNLOAD_ANNOTSV_DB()
            annotsv_db_ch = DOWNLOAD_ANNOTSV_DB.out.db_dir.first()
        }

        // Stage 17a: AnnotSV Variant Annotation & ACMG 5-Tier Stratification
        runAnnotSV(vcf_for_annotsv, annotsv_db_ch)
        def vcf_acmg_joined = vcf_for_annotsv.join(runAnnotSV.out.annotated_tsv)
        stratifyVcfByAcmg(vcf_acmg_joined)

        // Stage 18: Independent ClassifyCNV ACMG/ClinGen Scoring
        runClassifyCNV(stratifyVcfByAcmg.out.annotated_vcf)

        // Stage 18b (Opt-in): Frequency-agnostic biological constraint scoring
        // (Collins pHaplo/pTriplo, EBI DDG2P, StrVCTVRE, intrinsic pLI/LOEUF/HI/TS/OMIM)
        // Strictly decoupled from Part 1 / Phase 4 CatBoost ML to prevent clinical-prior circularity.
        def want_functional = (
            params.get('enable_functional_scoring', false)
            || params.get('strvctvre_tabix', null) != null
            || params.get('strvctvre_script', null) != null
            || params.get('dosage_scores_tsv', null) != null
            || params.get('ddg2p_file', null) != null
        )
        def ch_prioritized_tsv = Channel.empty()
        if (want_functional) {
            SCORE_ANNOTSV_FUNCTIONAL(runAnnotSV.out.annotated_tsv)
            ch_prioritized_tsv = SCORE_ANNOTSV_FUNCTIONAL.out.prioritized_tsv
        }

        // Stage 18c (Opt-in): Per-proband HPO clinical prioritisation via Phen2Gene
        def ch_hpo_annotated = Channel.empty()
        if (params.get('hpo_manifest', null)) {
            def tsv_for_hpo = want_functional ? ch_prioritized_tsv : runAnnotSV.out.annotated_tsv
            PHEN2GENE_COHORT_PRIORITIZATION(Channel.value(file(params.hpo_manifest, checkIfExists: true)), tsv_for_hpo)
            ch_hpo_annotated = PHEN2GENE_COHORT_PRIORITIZATION.out.hpo_annotated
        }

        // Stage 17b: Merge ACMG tables & optional post-annotation quality/ACMG evaluation
        if (has_rare_csv) {
            def rare_csv_for_acmg = rare_data_ch.map { [ it[0], it[1] ] }
            if (sync_rare_csv) {
                SYNC_RARE_CSV_WITH_VCF(rare_csv_for_acmg.join(vcf_for_annotsv))
                rare_csv_for_acmg = SYNC_RARE_CSV_WITH_VCF.out.synced_csv
            }
            def acmg_joined = rare_csv_for_acmg.join(runAnnotSV.out.annotated_tsv)
            addACMGAnnotations(acmg_joined)

            def resolved_probes_p = params.probes_bed ?: params.probes ?: params.targets ?: params.target_bed
            if (resolved_probes_p) {
                def resolved_eval_probes = file(resolved_probes_p)
                def metrics_inputs = addACMGAnnotations.out.rare_cnvs_annotated
                    .join(runAnnotSV.out.annotated_tsv)
                    .combine(ch_refined_intrasample.map { it[1] }.collect().ifEmpty([]).map { [ it ] })
                    .map { run_id, rare_csv, annot_tsv, vcfs -> [ run_id, rare_csv, annot_tsv, vcfs ] }
                ANALYZE_CNV_QUALITY_METRICS(metrics_inputs, resolved_eval_probes)

                if (!params.get('skip_acmg_stratification', false) && params.get('map_file', false) && params.get('truth_bed', false)) {
                    def eval_inputs = addACMGAnnotations.out.score_separated_csvs.transpose()
                    def eval_joined = eval_inputs.combine(Channel.of(resolved_eval_probes))
                    EVALUATE_ACMG_CSV(
                        eval_joined.map { [ it[0], it[1], it[2] ] },
                        file(params.map_file),
                        file(params.truth_bed)
                    )
                    PLOT_EVALUATION_METRICS(EVALUATE_ACMG_CSV.out.report.collect())
                }
            }
        }

    emit:
        annotated_tsv   = runAnnotSV.out.annotated_tsv
        annotated_vcf   = stratifyVcfByAcmg.out.annotated_vcf
        acmg_vcfs       = stratifyVcfByAcmg.out.acmg_vcfs
        scored_vcf      = runClassifyCNV.out.scored_vcf
        prioritized_tsv = ch_prioritized_tsv
        hpo_annotated   = ch_hpo_annotated
}

/**
 * Phase 8, Stages 19-20: Static Visualisation (SeeNV) & Interactive Visualisation (IGV)
 * Slices multi-sample cohort VCFs via `SPLIT_COHORT_VCF` so each patient BAM receives strictly
 * its own alt-carrier calls (clinical safety invariant AUD-044).
 */
workflow PHASE8_VISUALISE {
    take:
        ch_samplesheet_bams      // [ sample_id, bam, bai ]
        ch_cohort_or_scored_vcf  // [ run_name, cohort_vcf ] (or per-sample [sample_id, vcf])
        ch_fallback_sample_vcf   // [ sample_id, vcf ] when cohort annotation was skipped
        rare_data_ch             // [ run_name, rare_csv, ... ] (optional)
        ref_fa_common            // path(ref_fasta)
        ref_fai_common           // path(ref_fai)
        is_cohort_vcf            // boolean: true -> slice via SPLIT_COHORT_VCF; false -> per-sample join
        use_persample_annotated  // boolean: true -> join ch_cohort_or_scored_vcf directly by sample_id
        has_rare_csv             // boolean: true -> pass rare_data_ch into SEENV_BUILD_COHORT_DB
        enable_seenv             // boolean
        enable_igv               // boolean

    main:
        def ch_vis_bams = ch_samplesheet_bams.map { id, bam, bai -> [id, bam, bai] }
        def ch_vis_vcf
        if (is_cohort_vcf) {
            def ch_split_in = ch_vis_bams.map { id, bam, bai -> id }.combine(ch_cohort_or_scored_vcf.map { it[1] })
            SPLIT_COHORT_VCF(ch_split_in)
            ch_vis_vcf = SPLIT_COHORT_VCF.out.rare_vcf
                .join(ch_vis_bams)
                .map { id, vcf, bam, bai -> [id, vcf, bam, bai] }
        } else if (use_persample_annotated) {
            ch_vis_vcf = ch_cohort_or_scored_vcf
                .join(ch_vis_bams)
                .map { id, vcf, bam, bai -> [id, vcf, bam, bai] }
        } else {
            ch_vis_vcf = ch_fallback_sample_vcf
                .join(ch_vis_bams)
                .map { id, vcf, bam, bai -> [id, vcf, bam, bai] }
        }

        // Stage 19: Static Visualisation (SeeNV Infographics)
        if (enable_seenv) {
            def seenv_probes  = file(params.probes_bed ?: params.probes ?: params.targets ?: params.target_bed)
            def cohort_prefix = params.get('cohort_prefix', 'Cohort')
            def cand_prefixed = file("${params.outdir}/consensus_cohort/${cohort_prefix}_Rare_CNVs.csv")
            def cand_legacy   = file("${params.outdir}/consensus_cohort/DDD_Cohort_Rare_CNVs.csv")
            def calls_bed_ch
            if (has_rare_csv) {
                calls_bed_ch = rare_data_ch.map { it[1] }
            } else if (params.get('calls_bed', false) && file(params.calls_bed).exists()) {
                calls_bed_ch = Channel.value(file(params.calls_bed))
            } else if (cand_prefixed.exists()) {
                calls_bed_ch = Channel.value(cand_prefixed)
            } else if (cand_legacy.exists()) {
                calls_bed_ch = Channel.value(cand_legacy)
            } else {
                calls_bed_ch = Channel.of("").collectFile(name: 'empty_seenv_calls.bed')
            }

            def seenv_samples_tsv = ch_samplesheet_bams.collectFile(
                name: 'samples.tsv',
                seed: "SampleID\tBAM\n",
                sort: true
            ) { it -> "${it[0]}\t${it[1]}\n" }

            SEENV_BUILD_COHORT_DB(seenv_samples_tsv, seenv_probes, calls_bed_ch)
            SEENV_GENERATE_INFOGRAPHICS(ch_vis_vcf, seenv_probes, ref_fa_common, ref_fai_common, SEENV_BUILD_COHORT_DB.out.reference_db)
        }

        // Stage 20: Interactive Offline Visualisation (IGV HTML Reports)
        if (enable_igv) {
            GENERATE_IGV_REPORT(ch_vis_vcf, ref_fa_common, ref_fai_common)
        }
}
