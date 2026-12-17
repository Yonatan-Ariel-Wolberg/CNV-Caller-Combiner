#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW ORCHESTRATION HUB: workflows.nf
 * =================================================================================================
 *
 * PURPOSE & ARCHITECTURAL PATTERN:
 * -------------------------------------------------------------------------------------------------
 * This file serves as the modular wiring hub for the CNV-Caller-Combiner pipeline. It encapsulates
 * caller execution, benchmark evaluation, quality assessment, and machine learning training into
 * independent, reusable Nextflow DSL2 subworkflows (RUN_CANOES, RUN_XHMM, RUN_CLAMMS, RUN_DRAGEN,
 * RUN_CNVKIT, RUN_GCNV, RUN_EXOMEDEPTH, RUN_QC, RUN_SURVIVOR, RUN_TRUVARI, RUN_TRAIN, etc.).
 *
 * KEY RESPONSIBILITIES:
 * -------------------------------------------------------------------------------------------------
 * 1. Data Channel Adaption: Maps upstream sample alignments into the specific input tuple shapes
 *    expected by each caller module (e.g., grouped BAM lists for CANOES/ExomeDepth, sharded tuples
 *    for GATK-gCNV, or paired CRAM/CRAI channels for DRAGEN).
 * 2. Automated Diagnostic Evaluation: Conditionally attaches the EVALUATE process whenever truthset
 *    BED files (params.truth_bed) and target interval definitions (params.probes_bed) are specified,
 *    enabling immediate probe-level performance profiling (TP, FP, FN, Precision, Recall, F1).
 * 3. Feature Extraction Integration: Pipes caller-merged consensus callsets directly into
 *    RUN_SURVIVOR_WITH_FEATURES and RUN_TRUVARI_WITH_FEATURES to extract the 27 biophysical features.
 * =================================================================================================
 */

// Import shared VCF/grouping/feature helpers (single source of truth shared with main.nf)
include {
    extract_sample_id_from_vcf;
    infer_caller_from_vcf;
    build_tool_vcfs_str;
    group_caller_vcfs;
    build_feature_inputs;
    resolve_merger_mode;
    detect_autosomes
} from '../common/vcf_helpers.nf'

// Import all process modules
include { CANOES } from '../callers/modules-canoes.nf'
include { XHMM } from '../callers/modules-xhmm.nf'
include { CLAMMS } from '../callers/modules-clamms.nf'
include { DRAGEN } from '../callers/modules-icav2-dragen.nf'
include { CNVKIT } from '../callers/modules-cnvkit.nf'
include { GATK_GCNV } from '../callers/modules-gatk-gcnv.nf'
include { EXOMEDEPTH } from '../callers/modules-exomedepth.nf'
include { SURVIVOR } from '../sv-mergers/modules-survivor.nf'
include { TRUVARI } from '../sv-mergers/modules-truvari.nf'
include { FEATURE_EXTRACTION } from '../ml/modules-feature-extraction.nf'
include { NORMALISE } from '../normalise/modules-normalise.nf'
include { TRAIN } from '../ml/modules-train.nf'
include { EVALUATE; EVALUATE_COMPARATIVE; EVALUATE_ACMG_CSV; PLOT_EVALUATION_METRICS } from '../evaluation/performance-metric-evaluation.nf'
include { SAMTOOLS_QC_BAM; SAMTOOLS_QC_CRAM; QUALIMAP; MULTIQC; INFER_SEX_AND_PLOIDY; ESTIMATE_CONTAMINATION } from '../sample-qc/target-aware-exome-sequencing-quality-assess.nf'
include { SVABA; RUN_SVABA } from '../callers/modules-svaba.nf'
include { REFINE_CONSENSUS_BREAKPOINTS; RUN_BREAKPOINT_REFINEMENT } from '../refinement/breakpoint-refinement.nf'

include { MERGE_CONSENSUS_COHORT; SPLIT_COHORT_VCF; SANITIZE_COHORT_VCF; BCFTOOLS_FLATTEN_COHORT; sanitizeCohortVcf; bcftoolsFlattenCohort } from '../consensus/consensus-postprocess.nf'
include { DOWNLOAD_ANNOTSV_DB; RUN_ANNOTSV; ADD_ACMG_ANNOTATIONS; STRATIFY_VCF_BY_ACMG; runAnnotSV; addACMGAnnotations; stratifyVcfByAcmg } from '../annotation/annotsv.nf'
include { RUN_CLASSIFYCNV; runClassifyCNV } from '../annotation/classifycnv.nf'
include { FILTER_RARE_CNVS; FILTER_VCF_BY_RARE_REGIONS; filterRareCnvs; filterVcfByRareRegions } from '../filters/allele-frequency-filters.nf'
include { ANALYZE_CNV_QUALITY_METRICS } from '../evaluation/quality-metric-evaluation.nf'
include { RUN_CATBOOST_PREDICT } from '../ml/modules-predict.nf'
include { CONVERT_CRAM_TO_BAM_VERIFIED; CONVERT_BAM_TO_CRAM_VERIFIED; RUN_CRAM_TO_BAM_CONVERSION; RUN_BAM_TO_CRAM_CONVERSION; CONVERT_CRAM_TO_TARGET_PADDED_BAM; RUN_CRAM_TO_TARGET_PADDED_BAM_CONVERSION } from '../conversions/modules-conversions.nf'

/**
 * Standalone Stage 4 wrapper for CANOES (Negative Binomial HMM caller).
 * Serialises `[sample_id, bam, bai]` inputs into a deterministic SampleID<TAB>BAM manifest,
 * runs autosomal calling across `chroms`, and evaluates against `truth_bed` when supplied.
 */
workflow RUN_CANOES {
    take: 
        bams
        chroms
        fai
    main:
        // Preserve explicit samplesheet SampleID<TAB>BAM manifest (AUD-071)
        bam_list = bams.collectFile(sort: true) { item -> [ 'bam_list_unsorted.txt', "${item[0]}\t${item[1]}\n" ] }
        CANOES(bam_list, fai, Channel.from(chroms))
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                CANOES.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'CANOES'
            )
        }
}

/**
 * Standalone Stage 4 wrapper for XHMM (PCA/SVD matrix-denoising HMM caller).
 * Dispatches `XHMM` over staged BAM tuples and conditionally runs probe-level benchmarking.
 */
workflow RUN_XHMM {
    take: 
        bams
    main:
        XHMM(bams)
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                XHMM.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'XHMM'
            )
        }
}

/**
 * Standalone Stage 4 wrapper for CLAMMS (mappability-aware mixture-model caller).
 * Emits a cohort sample-ID list for BED-to-VCF conversion, executes `CLAMMS`, and
 * optionally benchmarks outputs against a supplied truth BED.
 */
workflow RUN_CLAMMS {
    take: 
        bams
        fai
    main:
        sample_list = bams.map { it -> it[0] + '\n' }.collectFile(name: 'sample_list.txt')
        CLAMMS(bams, fai, sample_list)
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                CLAMMS.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'CLAMMS'
            )
        }
}

/**
 * Standalone Stage 4 wrapper for Illumina DRAGEN Germline Enrichment on ICAv2.
 * Orchestrates cloud CRAM/CRAI staging, FPGA batch CNV+SV calling, and optional benchmarking.
 */
workflow RUN_DRAGEN {
    take: 
        cramPairs
    main:
        DRAGEN(cramPairs)
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                DRAGEN.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'DRAGEN'
            )
        }
}

/**
 * Standalone Stage 4 wrapper for CNVkit (dual on-target and antitarget CBS segmentation).
 * Enforces a non-empty BAM guard, selects an autobin representative, invokes `CNVKIT`,
 * and optionally runs truthset performance evaluation.
 */
workflow RUN_CNVKIT {
    take: 
        bams
        fasta
        targets
        refflat
    main:
        // Guard against empty BAM input so workflow fails fast with a clear error.
        bams_nonempty = bams.ifEmpty { error "RUN_CNVKIT received no BAMs. Check --bams input/glob." }
        CNVKIT(bams_nonempty, fasta, targets, refflat, bams_nonempty.first().map { it[1] })
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                CNVKIT.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'CNVKIT'
            )
        }
}

/**
 * Standalone Stage 4 wrapper for GATK-gCNV (sharded hierarchical Bayesian CNV caller).
 * Invokes `GATK_GCNV` with reference assets and target BED, then evaluates when truth BED is set.
 */
workflow RUN_GCNV {
    take: 
        bams
        fasta
        fai
        dict
        targets
    main:
        GATK_GCNV(bams, fasta, fai, dict, targets)
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                GATK_GCNV.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'GCNV'
            )
        }
}

/**
 * Standalone Stage 4 wrapper for ExomeDepth (Beta-Binomial dynamic reference caller).
 * Builds a deterministic SampleID<TAB>BAM manifest, resolves target probes, runs `EXOMEDEPTH`,
 * and conditionally executes truthset benchmarking.
 */
workflow RUN_EXOMEDEPTH {
    take:
        bams
        fai
    main:
        // Preserve explicit samplesheet SampleID<TAB>BAM manifest (AUD-071)
        bam_list = bams.collectFile(sort: true) { item -> [ 'bam_list_unsorted.txt', "${item[0]}\t${item[1]}\n" ] }
        probes_f = file(params.get('probes', params.get('targets', params.get('exome_targets', params.get('probes_bed', '')))))
        EXOMEDEPTH(bam_list, probes_f, fai)
        if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
            EVALUATE(
                EXOMEDEPTH.out.sorted_vcf.flatten(),
                file(params.truth_bed),
                file(params.probes_bed),
                'EXOMEDEPTH'
            )
        }
}

/**
 * Standalone Stage 15 wrapper computing probe-level TP/FP/FN, Recall, Precision, and F1
 * for a labelled caller VCF channel against ground-truth and target-probe BED tracks.
 */
workflow RUN_EVALUATE {
    take:
        vcf_ch
        truth_bed
        probes_bed
        caller_name
    main:
        EVALUATE(vcf_ch, truth_bed, probes_bed, caller_name)
}

/**
 * Standalone Stage 7 intra-sample merger wrapper using SURVIVOR breakpoint-distance union.
 * Deterministically groups per-sample caller VCFs before invoking `SURVIVOR`.
 */
workflow RUN_SURVIVOR {
    take: 
        vcf_ch
    main:
        grouped_vcfs = group_caller_vcfs(vcf_ch)
        SURVIVOR(grouped_vcfs)
    emit:
        union_vcf = SURVIVOR.out.union_vcf
}

/**
 * Standalone Stage 7 intra-sample merger wrapper using Truvari reciprocal-overlap collapsing.
 * Deterministically groups per-sample caller VCFs before invoking `TRUVARI`.
 */
workflow RUN_TRUVARI {
    take: 
        vcf_ch
    main:
        grouped_vcfs = group_caller_vcfs(vcf_ch)
        TRUVARI(grouped_vcfs)
    emit:
        merged_vcf = TRUVARI.out.merged_vcf
}

/**
 * Standalone Stage 10 wrapper forwarding pre-assembled 10-element per-sample tuples into
 * `FEATURE_EXTRACTION` for biophysical, coverage, and caller-concordance feature computation.
 */
workflow RUN_FEATURE_EXTRACTION {
    take:
        // Channel of tuples:
        // [ sample_id, merged_vcf, collapsed_vcf, tool_vcfs_str, merger_mode,
        //   bam_file, reference_fasta, bed_file, mappability_file, coverage_file ]
        // collapsed_vcf and coverage_file should be [] when not available.
        feature_inputs_ch
    main:
        FEATURE_EXTRACTION(feature_inputs_ch)
}

/**
 * Standalone Stage 6 wrapper invoking unified Phred quality score normalisation over
 * `[sample_name, vcf_path, caller_name]` tuples.
 */
workflow RUN_NORMALISE {
    take:
        // Channel of tuples: [ sample_name, vcf_path, caller_name ]
        vcf_ch
    main:
        NORMALISE(vcf_ch)
}

/**
 * Standalone Stage 12 wrapper dispatching supervised classifier training over extracted
 * per-sample feature TSVs, truth labels, and optional probe BED coordinates.
 */
workflow RUN_TRAIN {
    take:
        // Channel of individual *_features.tsv file paths (one per sample).
        features_tsv_ch
        // Single-element channel containing the path to the truth-labels TSV.
        // Required columns: sample_id, chrom, start, end, cnv_type, truth_label
        truth_labels_ch
        // Optional single-element channel containing probes BED.
        // Used for probe-overlap fallback when feature/truth CNV coordinates differ.
        probes_bed_ch
    main:
        TRAIN(features_tsv_ch, truth_labels_ch, probes_bed_ch)
}

/**
 * Combined Stage 7 + Stage 10 wrapper running SURVIVOR intra-sample merging immediately
 * followed by multidimensional biophysical and concordance feature extraction.
 */
workflow RUN_SURVIVOR_WITH_FEATURES {
    take:
        vcf_ch
    main:
        grouped_vcfs = group_caller_vcfs(vcf_ch)
        SURVIVOR(grouped_vcfs)
        feature_inputs_ch = SURVIVOR.out.union_vcf
            .map { sample_id, merged_vcf -> build_feature_inputs(sample_id, merged_vcf, []) }
        FEATURE_EXTRACTION(feature_inputs_ch)
}

/**
 * Combined Stage 7 + Stage 10 wrapper running Truvari intra-sample merging (retaining
 * collapsed member VCFs for MatchId provenance) followed by feature extraction.
 */
workflow RUN_TRUVARI_WITH_FEATURES {
    take:
        vcf_ch
    main:
        grouped_vcfs = group_caller_vcfs(vcf_ch)
        TRUVARI(grouped_vcfs)
        feature_inputs_ch = TRUVARI.out.merged_vcf
            .join(TRUVARI.out.collapsed_vcf)
            .map { sample_id, merged_vcf, collapsed_vcf -> build_feature_inputs(sample_id, merged_vcf, collapsed_vcf) }
        FEATURE_EXTRACTION(feature_inputs_ch)
}

/**
 * Standalone Stage 2 target-aware cohort alignment QC subworkflow (`--workflow qc`).
 * Branches BAM and CRAM inputs through Samtools QC, QualiMap (BAM-only), MultiQC aggregation,
 * automated sex/ploidy inference, and polymorphic-locus cross-sample contamination estimation.
 */
workflow RUN_QC {
    take:
        input_dir
        output_dir
        ref_genome
        target_bed
        mapq_threshold
        threads
    main:
        // Scoped CRAM reference check (only executes when RUN_QC is invoked)
        def cram_files = file("${input_dir}/*.cram")
        if (cram_files.size() > 0 && !ref_genome) {
            error "ERROR: CRAM files found in '${input_dir}', but no reference genome was provided (--ref_genome)."
        }

        input_ch = Channel.fromPath("${input_dir}/*.{bam,cram}")

        input_ch.branch {
            bams: it.name.endsWith('.bam')
            crams: it.name.endsWith('.cram')
        }.set { branched_files }

        // Channel for optional target BED and reference FASTA (use [] instead of nonexistent sentinel files)
        bed_ch = target_bed ? Channel.fromPath(target_bed).collect() : Channel.value([])
        ref_ch = ref_genome ? Channel.fromPath(ref_genome).collect() : Channel.value([])

        // Execute BAM pipeline
        SAMTOOLS_QC_BAM(branched_files.bams, bed_ch)

        // Execute CRAM pipeline
        if (ref_genome) {
            SAMTOOLS_QC_CRAM(branched_files.crams, ref_ch, bed_ch)
        }

        // QualiMap only supports BAM format (HTSJDK limitation; crashes on CRAM)
        QUALIMAP(SAMTOOLS_QC_BAM.out.bam_and_index, bed_ch)

        // Collect all raw reports for MultiQC (.ifEmpty([]) guards CRAM-only cohorts)
        bam_metrics = SAMTOOLS_QC_BAM.out.flagstat.mix(SAMTOOLS_QC_BAM.out.stats).mix(SAMTOOLS_QC_BAM.out.idxstats)
        cram_metrics = ref_genome ? SAMTOOLS_QC_CRAM.out.flagstat.mix(SAMTOOLS_QC_CRAM.out.stats).mix(SAMTOOLS_QC_CRAM.out.idxstats) : Channel.empty()

        all_qc_metrics = bam_metrics.mix(cram_metrics).mix(QUALIMAP.out.qc_dir.ifEmpty([])).collect()

        MULTIQC(all_qc_metrics)

        // Automated target-aware Sex & Ploidy Inference (uses on-target probe_depth + idxstats + target_bed)
        idxstats_ch = SAMTOOLS_QC_BAM.out.idxstats.mix(ref_genome ? SAMTOOLS_QC_CRAM.out.idxstats : Channel.empty()).collect()
        probe_depth_ch = SAMTOOLS_QC_BAM.out.probe_depth.mix(ref_genome ? SAMTOOLS_QC_CRAM.out.probe_depth : Channel.empty()).collect().ifEmpty([])
        INFER_SEX_AND_PLOIDY(idxstats_ch, probe_depth_ch, bed_ch)

        // Automated Polymorphic-Locus Contamination Estimator (stages alignments + .bai/.crai indices + optional ref)
        all_indexed = SAMTOOLS_QC_BAM.out.bam_and_index.mix(ref_genome ? SAMTOOLS_QC_CRAM.out.cram_and_index : Channel.empty())
        all_alignments = all_indexed.map { aln, idx -> aln }.collect()
        all_indices    = all_indexed.map { aln, idx -> idx }.collect()
        ESTIMATE_CONTAMINATION(all_alignments, all_indices, bed_ch, ref_ch)
}

/**
 * End-to-end clinical consensus annotation subworkflow chaining Stage 9 inter-sample cohort
 * merging, Stage 16 internal allele-frequency filtering, Stage 17 AnnotSV + ACMG tiering,
 * Stage 18 independent ClassifyCNV scoring, and longitudinal quality/ACMG benchmarking.
 */
workflow RUN_CONSENSUS_ANNOTATION {
    take:
        run_name
        sample_vcfs_ch
        annotsv_db_ch
        probes_bed
    main:
        // Cohort-wide merge
        MERGE_CONSENSUS_COHORT(sample_vcfs_ch.collect())
        
        // Pair cohort run label with merged VCF, flatten carriers, and apply cohort-internal AF filter
        cohort_ch = Channel.of(run_name).combine(MERGE_CONSENSUS_COHORT.out.merged_vcf)
        
        bcftoolsFlattenCohort(cohort_ch)
        filterRareCnvs(bcftoolsFlattenCohort.out.cohort_tsv)
        
        // Slice rare cohort loci, annotate with AnnotSV, and stratify VCF/CSV outputs by ACMG tier
        slice_joined = cohort_ch.join(filterRareCnvs.out.rare_data)
        filterVcfByRareRegions(slice_joined.map { [ it[0], it[1], it[3] ] })
        
        runAnnotSV(filterVcfByRareRegions.out.rare_vcf, annotsv_db_ch)
        
        acmg_joined = filterRareCnvs.out.rare_data.join(runAnnotSV.out.annotated_tsv)
        addACMGAnnotations(acmg_joined.map { [ it[0], it[1], it[3] ] })

        vcf_acmg_joined = filterVcfByRareRegions.out.rare_vcf.join(runAnnotSV.out.annotated_tsv)
        stratifyVcfByAcmg(vcf_acmg_joined)

        // Stage 15: Independent ClassifyCNV ACMG/ClinGen scoring (AUD-043)
        runClassifyCNV(stratifyVcfByAcmg.out.annotated_vcf)

        // Quality assessment
        metrics_inputs = addACMGAnnotations.out.rare_cnvs_annotated
            .join(runAnnotSV.out.annotated_tsv)
            .combine(sample_vcfs_ch.collect().map { [ it ] })
            .map { run_id, rare_csv, annot_tsv, vcfs ->
                [ run_id, rare_csv, annot_tsv, vcfs ]
            }
        
        ANALYZE_CNV_QUALITY_METRICS(
            metrics_inputs,
            file(probes_bed)
        )

        // ACMG Evaluators
        if (params.get('map_file', false) && params.get('truth_bed', false)) {
            eval_inputs = addACMGAnnotations.out.score_separated_csvs.transpose()
            eval_joined = eval_inputs.combine(Channel.of(probes_bed))
            
            EVALUATE_ACMG_CSV(
                eval_joined.map { [ it[0], it[1], it[2] ] },
                file(params.map_file),
                file(params.truth_bed)
            )

            PLOT_EVALUATION_METRICS(EVALUATE_ACMG_CSV.out.report.collect())
        }

    emit:
        annotated_vcf = stratifyVcfByAcmg.out.annotated_vcf
        scored_vcf    = runClassifyCNV.out.scored_vcf
}
