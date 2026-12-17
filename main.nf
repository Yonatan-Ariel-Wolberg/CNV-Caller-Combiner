#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MASTER PIPELINE ORCHESTRATOR: CNV-Caller-Combiner
 * =================================================================================================
 *
 * ARCHITECTURE AT A GLANCE — 2 PARTS | 8 PHASES | 20 STAGES
 * -------------------------------------------------------------------------------------------------
 * This file is a clean, readable entry-point router. All heavy pipeline logic is modularised into
 * six phase subworkflows under `subworkflows/` plus shared utilities in `lib/WorkflowUtils.groovy`:
 *
 *   PART 1 — ANALYTICAL VALIDITY (Phases 1-5, Stages 1-15)
 *     - Phase 1 (Stages  1-3)  `subworkflows/phase1_preprocessing.nf`
 *         Stage 1 : Pangenome surjection (`vg giraffe`) & GRCh38 BAM conversion
 *         Stage 2 : Cohort QC (Soft Penalisation / Enabled / Disabled)
 *         Stage 3 : Target BED (Soft Penalisation / Control / Mosdepth Consensus BED)
 *     - Phase 2 (Stages  4-6)  `subworkflows/phase2_calling.nf`
 *         Stage 4 : CNV Calling (CANOES, CLAMMS, CNVkit, ExomeDepth, GATK-gCNV, XHMM; DRAGEN)
 *                   & SV Calling (SvABA local; DRAGEN SV cloud) — or `--prebuilt_caller_vcfs` reuse
 *         Stage 5 : Caller-Specific Quality Score Filtering
 *         Stage 6 : Caller-Specific Quality Score Normalisation (adjusted Lander-Waterman)
 *     - Phase 3 (Stages  7-9)  `subworkflows/phase3_merging.nf`
 *         Stage 7 : Intra-Sample, Inter-Tool CNV Merging (`Truvari` or `SURVIVOR`)
 *         Stage 8 : Breakpoint Refinement (local CNV+SV or cloud CNV+SV)
 *         Stage 9 : Inter-Sample Cohort CNV Merging (`Truvari` or `SURVIVOR`)
 *     - Phase 4 (Stages 10-13) `subworkflows/phase4_ml.nf`
 *         Stage 10: Feature Extraction (biophysical, depth-ratio, concordance & MAPQ features)
 *         Stage 11: Cohort-Level Feature Database Construction (DuckDB / SQLite / Parquet)
 *         Stage 12: CatBoost Classifier Training
 *         Stage 13: CatBoost in silico Validation & Diagnostic Inference
 *     - Phase 5 (Stages 14-15) `subworkflows/phase5_evaluation.nf`
 *         Stage 14: Quality Metric Extraction, Calculation & Plotting
 *         Stage 15: Performance Metric Calculation & Plotting (when truthset provided)
 *
 *   PART 2 — CLINICAL UTILITY (Phases 6-8, Stages 16-20)
 *     - Phases 6-8 (Stages 16-20) `subworkflows/phase6_to_8_clinical.nf`
 *         Stage 16: Internal Allele Frequency (IAF) Filtering
 *         Stage 17: Variant Annotation & ACMG Scoring (`AnnotSV`)
 *         Stage 18: Independent ACMG Scoring (`ClassifyCNV`)
 *         Stage 19: Static Visualisation (`SeeNV`)
 *         Stage 20: Interactive Offline Visualisation (`IGV`)
 *
 * STAGED == CONTINUOUS PARITY:
 *   Run end-to-end (`--workflow local`, `diagnostic`, `full`, `full_with_dragen`) OR run any
 *   individual stage standalone (`--workflow <stage>`). Both modes invoke the exact same phase
 *   subworkflows and process parameters. See `docs/ARCHITECTURE_20_STAGES.md` for the full table.
 * =================================================================================================
 */

import groovy.transform.Field

// -------------------------------------------------------------------------------------
// 1. MODULAR PHASE SUBWORKFLOWS (2 Parts, 8 Phases, 20 Stages)
// -------------------------------------------------------------------------------------
include { PHASE1_PREPROCESSING; PHASE1_MOSDEPTH_CONSENSUS } from './subworkflows/phase1_preprocessing.nf'
include { PHASE2_CALLING; PHASE2_FILTER_NORMALISE }         from './subworkflows/phase2_calling.nf'
include { PHASE3_MERGING }                                  from './subworkflows/phase3_merging.nf'
include { PHASE4_FEATURES_AND_DB; PHASE4_CATBOOST }         from './subworkflows/phase4_ml.nf'
include { PHASE5_EVALUATION }                               from './subworkflows/phase5_evaluation.nf'
include {
    PHASE6_IAF_FILTER;
    PHASE7_ANNOTATE_AND_SCORE;
    PHASE8_VISUALISE
} from './subworkflows/phase6_to_8_clinical.nf'

// -------------------------------------------------------------------------------------
// 2. STANDALONE MODULE & HELPER INCLUDES
// -------------------------------------------------------------------------------------
include {  // Shared VCF provenance, caller inference, canonical deduplication, and autosome discovery
    extract_sample_id_from_vcf;
    infer_caller_from_vcf;
    build_tool_vcfs_str;
    group_caller_vcfs;
    build_feature_inputs;
    resolve_merger_mode;
    detect_autosomes
} from './modules/common/vcf_helpers.nf'

include {  // Reusable single-caller, merger, QC, and clinical annotation wrapper subworkflows
    RUN_CANOES; RUN_XHMM; RUN_CLAMMS; RUN_DRAGEN; RUN_CNVKIT; RUN_GCNV; RUN_EXOMEDEPTH;
    RUN_EVALUATE; RUN_SURVIVOR; RUN_TRUVARI; RUN_FEATURE_EXTRACTION;
    RUN_SURVIVOR_WITH_FEATURES; RUN_TRUVARI_WITH_FEATURES; RUN_QC; RUN_CONSENSUS_ANNOTATION
} from './modules/workflows/workflows.nf'

include { NORMALISE }                from './modules/normalise/modules-normalise.nf'  // Individual process/subworkflow modules for standalone stage execution (Stages 4-18)
include { FEATURE_EXTRACTION }       from './modules/ml/modules-feature-extraction.nf'
include { BUILD_COHORT_FEATURE_DATABASE } from './modules/ml/modules-cohort-database.nf'
include { TRAIN }                    from './modules/ml/modules-train.nf'
include { RUN_CATBOOST_PREDICT }     from './modules/ml/modules-predict.nf'
include { CATBOOST_ABLATION }        from './modules/ml/modules-ablation.nf'
include { SVABA }                    from './modules/callers/modules-svaba.nf'
include { RUN_BREAKPOINT_REFINEMENT } from './modules/refinement/breakpoint-refinement.nf'
include { MERGE_CONSENSUS_COHORT }   from './modules/consensus/consensus-postprocess.nf'
include { SCORE_ANNOTSV_FUNCTIONAL; FUNCTIONAL_ANNOTATION_SCORING } from './modules/annotation/functional-annotation-scoring.nf'
include { PHEN2GENE_COHORT_PRIORITIZATION } from './modules/annotation/phen2gene.nf'
include { DOWNLOAD_ANNOTSV_DB }      from './modules/annotation/annotsv.nf'
include { runClassifyCNV }           from './modules/annotation/classifycnv.nf'
include { BGZIP_SORT_INDEX_SV_VCF }  from './modules/common/bgzip-sort-index.nf'
include { EVALUATE_COMPARATIVE }     from './modules/evaluation/performance-metric-evaluation.nf'
include { ASSESS_CALLSET_QUALITY_METRICS } from './modules/evaluation/quality-metric-evaluation.nf'

include {  // Phase 1 verified alignment format conversions, BWA-MEM alignment, and 1KGP S3 acquisition
    RUN_CRAM_TO_BAM_CONVERSION;
    RUN_BAM_TO_CRAM_CONVERSION;
    RUN_CRAM_TO_TARGET_PADDED_BAM_CONVERSION;
    RUN_FASTQ_TO_BAM_ALIGNMENT;
    RUN_FASTQ_TO_CRAM_ALIGNMENT;
    RUN_FASTQ_TO_BAM_SANGER_ALIGNMENT;
    RUN_FASTQ_TO_CRAM_SANGER_ALIGNMENT;
    RUN_BAM_TO_FASTQ_EXTRACTION;
    RUN_CRAM_TO_FASTQ_EXTRACTION;
    RUN_1KGP_FASTQ_ACQUISITION
} from './modules/conversions/modules-conversions.nf'

include {  // Phase 1 open-source HPRC pangenome graph realignment & GRCh38 BAM surjection wrappers
    RUN_PANGENOME_BAM_REALIGNMENT;
    RUN_PANGENOME_CRAM_REALIGNMENT;
    RUN_PANGENOME_FASTQ_ALIGNMENT
} from './modules/alignment/modules-pangenome.nf'

// Backward-compatible standalone Stage 6 quality-normalisation wrapper preserved for downstream callers, legacy entrypoints, and automated unit tests.
workflow RUN_NORMALISE {
    take: vcf_ch
    main: NORMALISE(vcf_ch)
}

// Backward-compatible standalone Stage 12 supervised classifier training wrapper preserved for downstream callers and legacy XGBoost/CatBoost regression suites.
workflow RUN_TRAIN {
    take:
        features_tsv_ch
        truth_labels_ch
        probes_bed_ch
    main:
        TRAIN(features_tsv_ch, truth_labels_ch, probes_bed_ch)
}

// -------------------------------------------------------------------------------------
// 3. GLOBAL PARAMETER HARMONISATION & OPTIONAL TELEMETRY BOOTSTRAP
// -------------------------------------------------------------------------------------
workflow_mode    = params.workflow
params.test_size = params.get('test_size', -1)

WorkflowUtils.harmoniseParams(params)  // Harmonise aliases (--samplesheet, --ref/--fasta, --probes/--targets/--target_bed) & auto-derive .fai/.dict

if (params.get('enable_denet_telemetry', false)) {  // Opt-in global denet process telemetry bootstrap (Apptainer / Singularity / Docker / Podman)
    def requestedBin = new File(params.get('denet_bin', "${projectDir}/bin/denet").toString())  // Resolve requested static denet binary path, falling back under params.outdir if projectDir is read-only
    def denetBinFile = requestedBin
    if ((!denetBinFile.exists() || !denetBinFile.canExecute()) && params.outdir) {
        if (!(denetBinFile.parentFile?.canWrite() ?: false)) {
            denetBinFile     = new File("${params.outdir}/telemetry/denet/bin/denet")
            params.denet_bin = denetBinFile.absolutePath
        }
    }
    def localSifFile  = new File("${projectDir}/containers/denet.sif")  // Prefer local Singularity/Apptainer SIF image before falling back to remote Docker URI
    def denetImageUri = localSifFile.exists() ? localSifFile.absolutePath : params.get('denet_container', 'docker://ywolberg/cnv-caller-combiner:denet-1.0.0').toString()
    if (!denetBinFile.exists() || !denetBinFile.canExecute()) {
        try {  // Extract the static denet binary once on the head node using the active container runtime
            denetBinFile.parentFile?.mkdirs()
            def engine = (workflow.containerEngine ?: '').toString().toLowerCase()
            def extractCmd = (engine in ['docker', 'podman'])
                ? [engine, 'run', '--rm', '--entrypoint', 'sh', '-v', "${denetBinFile.parentFile.absolutePath}:/out", denetImageUri.replaceFirst('^docker://', ''), '-c', "cp /usr/local/bin/denet /out/${denetBinFile.name}"]
                : [(engine == 'singularity' ? 'singularity' : 'apptainer'), 'exec', denetImageUri, 'cp', '/usr/local/bin/denet', denetBinFile.absolutePath]
            def extractProc = extractCmd.execute()
            def outBuf = new StringBuilder(); def errBuf = new StringBuilder()
            extractProc.consumeProcessOutput(outBuf, errBuf)
            extractProc.waitFor()
            if (extractProc.exitValue() == 0 && denetBinFile.exists()) {
                denetBinFile.setExecutable(true, false)
            } else {
                log.warn "[denet] Auto-extraction exited ${extractProc.exitValue()}: ${errBuf.toString().trim()}"
            }
        } catch (Exception e) {
            log.warn "[denet] Could not auto-extract static denet binary from ${denetImageUri}: ${e.message}"
        }
    }
    if (params.outdir) { new File("${params.outdir}/telemetry/denet/raw").mkdirs() }  // Pre-create raw telemetry output folder and report whether process wrapping is active
    if (denetBinFile.exists() && denetBinFile.canExecute()) {
        log.info "[denet] Global process telemetry ENABLED (binary=${denetBinFile}, interval=${params.get('denet_interval_ms', 500)}ms)"
    } else {
        log.warn "[denet] enable_denet_telemetry=true, but executable binary not found at ${denetBinFile}."
    }
}

// -------------------------------------------------------------------------------------
// 4. PRE-FLIGHT VALIDATION (Beginner-Friendly Errors & Strict Input Checks)
// -------------------------------------------------------------------------------------
@Field def CALLER_DIR_PARAMS               = WorkflowUtils.CALLER_DIR_PARAMS  // Shared pre-flight validation constants (disk floor, caller lists, VCF sampling cap)
@Field def VALID_NORMALISE_CALLERS         = WorkflowUtils.VALID_NORMALISE_CALLERS
@Field def BYTES_PER_GIB                   = 1024D * 1024D * 1024D
@Field def DEFAULT_MIN_FREE_GB             = 5
@Field def MAX_VCF_SCHEMA_VALIDATION_FILES = 5

@Field def REQUIRED_PARAMS_BY_WORKFLOW = [  // Declarative table of mandatory CLI parameters per standalone and end-to-end workflow mode
    'qc':                 ['input_dir'],  // Phase 1 (Stages 1-3)
    'mosdepth_consensus': ['outdir', 'samplesheet_bams', 'ref', 'fai', 'dict', 'target_bed'],
    'canoes':     ['outdir', 'samplesheet_bams', 'ref', 'fai', 'probes', 'canoes_batch_size'],  // Phase 2 (Stages 4-6)
    'xhmm':       ['outdir', 'samplesheet_bams', 'ref', 'probes', 'xhmm_conf', 'xhmm_batch_size'],
    'clamms':     ['outdir', 'samplesheet_bams', 'ref', 'fai', 'probes', 'interval_list', 'mappability', 'special_reg', 'sexinfo'],
    'dragen':     ['outdir', 'projectId', 'pipelineId', 'userReference', 'storageSize',
                   'referenceAnalysisDataCode', 'targetBedAnalysisDataCode', 'cramAnalysisDataCode',
                   'cramIndexAnalysisDataCode', 'cramReferenceAnalysisDataCode', 'referenceFileId',
                   'cramReferenceFileId', 'targetBedFileId', 'localDownloadPath',
                   'cramFilePairsUploadPath', 'icaUploadPath', 'maxUploadForks', 'uploadRetries',
                   'fileStatusCheckInterval', 'fileStatusCheckLimit', 'analysisStatusCheckInterval',
                   'analysisStatusCheckLimit'],
    'cnvkit':     ['outdir', 'bams', 'fasta', 'targets', 'refflat', 'test_size', 'test_list'],
    'gcnv':       ['outdir', 'samples_path', 'fasta', 'fai', 'dict', 'exome_targets', 'bin_length', 'padding', 'is_wgs', 'scatter_count'],
    'exomedepth': ['outdir', 'samplesheet_bams', 'ref', 'fai', 'probes'],
    'svaba':      ['outdir', 'samplesheet_bams', 'ref', 'fai', 'target_bed'],
    'filter':     ['outdir'],
    'normalise':  ['outdir', 'vcf_dir', 'caller'],
    'merge':                  ['outdir', 'canoes_dir', 'clamms_dir'],  // Phase 3 (Stages 7-9)
    'survivor':               ['outdir', 'canoes_dir', 'clamms_dir'],
    'truvari':                ['outdir', 'canoes_dir', 'clamms_dir'],
    'survivor_with_features': ['outdir', 'canoes_dir', 'clamms_dir'],
    'truvari_with_features':  ['outdir', 'canoes_dir', 'clamms_dir'],
    'refine':                 ['outdir', 'merged_vcf_dir', 'sv_vcf_dir'],
    'cohort_merge':           ['outdir', 'vcf_dir'],
    'feature_extraction': ['outdir', 'merged_vcf_dir'],  // Phase 4 (Stages 10-13)
    'cohort_db':          ['outdir', 'cohort_vcf', 'features_dir'],
    'train':              ['outdir', 'features_dir', 'truth_labels'],
    'predict':            ['outdir', 'features_dir', 'vcf_dir', 'truth_labels'],
    'ablation':           ['outdir', 'ablation_pangenome_features_dir', 'ablation_truth_bed'],
    'evaluate': ['outdir', 'vcf_dir', 'caller', 'truth_bed', 'probes_bed'],  // Phase 5 (Stages 14-15)
    'iaf':         ['outdir'],  // Part 2: Clinical Utility (Phases 6-8, Stages 16-20)
    'annotate':    ['outdir', 'probes_bed'],
    'classifycnv': ['outdir'],
    'seenv':       ['outdir', 'samplesheet_bams', 'ref', 'probes_bed'],
    'igv':         ['outdir', 'samplesheet_bams', 'ref'],
    'visualize':   ['outdir', 'samplesheet_bams', 'ref', 'probes_bed'],
    'full':             ['truth_labels'],  // End-to-End Orchestration
    'local':            ['truth_labels'],
    'diagnostic':       ['truth_labels'],
    'full_with_dragen': ['truth_labels'],
]

def is_param_set(param_name) { WorkflowUtils.isParamSet(params, param_name.toString()) }  // Convenience delegates to WorkflowUtils parameter and caller-toggle predicates
def is_caller_enabled(caller_name, workflow_name) { WorkflowUtils.isCallerEnabled(params, caller_name.toString(), workflow_name?.toString()) }

def validate_required_params(workflow_name) {  // Validate required CLI parameters, minimum caller counts, numeric parameter bounds, and merger-engine compatibility before launching any Nextflow task.
    if (REQUIRED_PARAMS_BY_WORKFLOW.containsKey(workflow_name)) {  // 1. Check workflow-specific mandatory parameter keys (relaxing truth_labels for pretrained/skip-ML runs)
        def required_keys = ['merge', 'survivor', 'truvari', 'survivor_with_features', 'truvari_with_features'].contains(workflow_name)
            ? REQUIRED_PARAMS_BY_WORKFLOW[workflow_name].findAll { !it.endsWith('_dir') }
            : REQUIRED_PARAMS_BY_WORKFLOW[workflow_name]
        if (['full', 'local', 'diagnostic', 'full_with_dragen', 'predict', 'train'].contains(workflow_name) && (params.get('skip_ml_training', false) || is_param_set('catboost_pretrained_model') || is_param_set('truth_bed'))) {
            required_keys = required_keys.findAll { it != 'truth_labels' }
        }
        def missing = required_keys.findAll { !is_param_set(it) }
        if (!missing.isEmpty()) {
            exit 1, "Error: Missing required parameter(s) for --workflow ${workflow_name}: ${missing.collect { '--' + it }.join(', ')}\n  Hint: Run `nextflow run main.nf --help` or see docs/ARCHITECTURE_20_STAGES.md for an example command."
        }
    }

    if (['filter', 'merge', 'survivor', 'truvari', 'survivor_with_features', 'truvari_with_features'].contains(workflow_name)) {  // 2. Enforce minimum caller VCF directory count for standalone filter/merge workflows
        def configured_caller_dirs = CALLER_DIR_PARAMS.findAll { is_param_set(it) }
        def min_callers = params.get('min_callers', 1) as int
        if (workflow_name != 'filter' && min_callers > 1 && configured_caller_dirs.size() < 2) {
            exit 1, "Error: --workflow ${workflow_name} requires at least TWO caller VCF directories. Configure at least 2 of: ${CALLER_DIR_PARAMS.collect { '--' + it }.join(', ')}"
        } else if (configured_caller_dirs.size() < (workflow_name == 'filter' ? 1 : min_callers)) {
            exit 1, "Error: --workflow ${workflow_name} requires at least ${workflow_name == 'filter' ? 1 : min_callers} caller VCF directory. Configure at least one of: ${CALLER_DIR_PARAMS.collect { '--' + it }.join(', ')}"
        }
    }

    if (['iaf', 'annotate', 'classifycnv', 'seenv', 'igv', 'visualize'].contains(workflow_name)) {  // 3. Verify Part 2 clinical standalone stages receive either --cohort_vcf, --vcf_dir, or --annotated_tsv
        if (!is_param_set('cohort_vcf') && !is_param_set('vcf_dir')) {
            exit 1, "Error: --workflow ${workflow_name} requires either --cohort_vcf <cohort.vcf.gz> or --vcf_dir <dir_of_vcfs>."
        }
    }
    if (workflow_name == 'functional_scoring' && !is_param_set('annotated_tsv') && !is_param_set('cohort_vcf') && !is_param_set('vcf_dir')) {
        exit 1, "Error: --workflow functional_scoring requires --annotated_tsv <annotsv.tsv>, --cohort_vcf <cohort.vcf.gz>, or --vcf_dir <dir_of_vcfs>."
    }
    if (workflow_name == 'phen2gene' && (!is_param_set('hpo_manifest') || !is_param_set('annotated_tsv'))) {
        exit 1, "Error: --workflow phen2gene requires both --hpo_manifest <manifest.tsv> and --annotated_tsv <annotsv_or_prioritized.tsv>."
    }

    if (['full', 'local', 'diagnostic', 'full_with_dragen'].contains(workflow_name)) {  // 4. Count enabled & input-satisfied CNV callers for end-to-end orchestration modes
        def configured_caller_count = 0
        def has_prebuilt    = is_param_set('prebuilt_caller_vcfs')
        def has_samplesheet = is_param_set('samplesheet_bams') || is_param_set('samplesheet_crams')

        if (is_caller_enabled('canoes', workflow_name) && (has_prebuilt || (has_samplesheet && (is_param_set('fai') || is_param_set('ref') || is_param_set('fasta'))))) configured_caller_count++
        if (is_caller_enabled('clamms', workflow_name) && (has_prebuilt || (has_samplesheet && (is_param_set('fai') || is_param_set('ref') || is_param_set('fasta'))))) configured_caller_count++
        if (is_caller_enabled('xhmm', workflow_name) && (has_prebuilt || has_samplesheet)) configured_caller_count++

        def has_cnvkit_bams    = is_param_set('bams') || has_samplesheet
        def has_cnvkit_fasta   = is_param_set('fasta') || is_param_set('ref') || is_param_set('reference_fasta')
        def has_cnvkit_targets = is_param_set('targets') || is_param_set('exome_targets') || is_param_set('probes') || is_param_set('probes_bed')
        if (is_caller_enabled('cnvkit', workflow_name) && (has_prebuilt || (has_cnvkit_bams && has_cnvkit_fasta && has_cnvkit_targets && is_param_set('refflat')))) configured_caller_count++

        def has_gatk_bams    = is_param_set('samples_path') || has_samplesheet
        def has_gatk_fasta   = is_param_set('fasta') || is_param_set('ref') || is_param_set('reference_fasta')
        def has_gatk_targets = is_param_set('exome_targets') || is_param_set('targets') || is_param_set('probes') || is_param_set('probes_bed')
        if (is_caller_enabled('gatk', workflow_name) && (has_prebuilt || (has_gatk_bams && has_gatk_fasta && is_param_set('dict') && has_gatk_targets))) configured_caller_count++

        if (is_caller_enabled('dragen', workflow_name) && workflow_name != 'local' && workflow_name != 'diagnostic' && (has_prebuilt || is_param_set('cramFilePairsUploadPath'))) configured_caller_count++

        def has_ed_probes = is_param_set('probes') || is_param_set('targets') || is_param_set('exome_targets') || is_param_set('probes_bed')
        if (is_caller_enabled('exomedepth', workflow_name) && (has_prebuilt || (has_samplesheet && has_ed_probes))) configured_caller_count++

        def default_min = (workflow_name == 'dragen' || (params.get('enable_cnv', true) == false && is_param_set('cramFilePairsUploadPath'))) ? 0 : 1
        def min_callers = params.get('min_callers', default_min) as int
        if (min_callers > 1 && configured_caller_count < 2) {
            exit 1, "Error: --workflow full requires at least 2 configured CNV callers out of 7."
        } else if (configured_caller_count < min_callers) {
            exit 1, "Error: --workflow ${workflow_name} requires at least ${min_callers} configured and enabled CNV caller(s)."
        }
    }

    if (workflow_name == 'normalise' && is_param_set('caller')) {  // 5. Validate caller enum, numeric batch/scatter bounds, and SV merger mode names
        def caller_val = params.caller.toString().trim().toUpperCase()
        if (!VALID_NORMALISE_CALLERS.contains(caller_val)) {
            exit 1, "Error: --caller '${params.caller}' is not a supported caller for --workflow normalise. Valid values are: ${VALID_NORMALISE_CALLERS.collect { "'${it}'" }.join(', ')}"
        }
    }

    if (workflow_name == 'gcnv') {
        if (is_param_set('bin_length') && params.bin_length.toString().toInteger() < 0)       exit 1, "Error: --bin_length must be a non-negative integer for --workflow gcnv. Got: ${params.bin_length}"
        if (is_param_set('padding') && params.padding.toString().toInteger() < 0)             exit 1, "Error: --padding must be a non-negative integer for --workflow gcnv. Got: ${params.padding}"
        if (is_param_set('scatter_count') && params.scatter_count.toString().toInteger() <= 0) exit 1, "Error: --scatter_count must be a positive integer for --workflow gcnv. Got: ${params.scatter_count}"
    }
    if (workflow_name == 'canoes' && is_param_set('canoes_batch_size') && params.canoes_batch_size.toString().toInteger() <= 0) {
        exit 1, "Error: --canoes_batch_size must be a positive integer for --workflow canoes. Got: ${params.canoes_batch_size}"
    }
    if (workflow_name == 'xhmm' && is_param_set('xhmm_batch_size') && params.xhmm_batch_size.toString().toInteger() <= 0) {
        exit 1, "Error: --xhmm_batch_size must be a positive integer for --workflow xhmm. Got: ${params.xhmm_batch_size}"
    }
    if (workflow_name == 'cnvkit' && is_param_set('test_size')) {
        def test_size_val = params.test_size.toString().toInteger()
        if (test_size_val != -1 && test_size_val <= 0) {
            exit 1, "Error: --test_size must be -1 (disabled) or a positive integer for --workflow cnvkit. Got: ${params.test_size}"
        }
    }
    if (['merge', 'feature_extraction', 'survivor_with_features', 'truvari_with_features'].contains(workflow_name)) {
        def valid_merger_modes = ['survivor', 'truvari']
        def merger_mode_val = resolve_merger_mode('truvari')
        if (!valid_merger_modes.contains(merger_mode_val)) {
            exit 1, "Error: --merger / --merger_mode '${merger_mode_val}' is not valid for --workflow ${workflow_name}. Valid values are: 'survivor', 'truvari'"
        }
    }
}

def to_java_file(def path_value) { path_value == null ? null : ((path_value instanceof File) ? path_value : new File(path_value.toString())) }  // Low-level filesystem assertion helpers for pre-flight input/output validation
def resolve_input_path(def raw_path, File base_dir = null) {  // Resolve relative samplesheet paths against their containing parent directory when base_dir is provided
    if (raw_path == null) return null
    def p = raw_path.toString().trim()
    if (!p) return null
    def f = new File(p)
    return (f.isAbsolute() || base_dir == null) ? f : new File(base_dir, p)
}
def fail_validation(String message) { exit 1, message }  // Terminate Nextflow immediately with exit status 1 and a clear diagnostic message
def require_readable_file(def path_value, String param_name) {  // Assert that a parameter points to an existing, readable regular file
    if (!path_value) fail_validation("Error: missing required path for ${param_name}")
    def p = to_java_file(path_value)
    if (!p.exists() || !p.isFile() || !p.canRead()) fail_validation("Error: unreadable file for ${param_name}: ${path_value}")
    return p
}
def require_readable_dir(def path_value, String param_name) {  // Assert that a parameter points to an existing, readable directory
    if (!path_value) fail_validation("Error: missing required directory for ${param_name}")
    def p = to_java_file(path_value)
    if (!p.exists() || !p.isDirectory() || !p.canRead()) fail_validation("Error: unreadable directory for ${param_name}: ${path_value}")
    return p
}
def require_writable_dir(def path_value, String label) {  // Assert that an output directory exists (creating parents if needed) and is writable
    if (!path_value) fail_validation("Error: output path not writable (${label}): ${path_value}")
    def p = to_java_file(path_value)
    if (!p.exists() && !p.mkdirs()) fail_validation("Error: output path not writable (${label}): ${path_value}")
    if (!p.exists() || !p.isDirectory() || !p.canWrite()) fail_validation("Error: output path not writable (${label}): ${path_value}")
    return p
}

def validate_truth_labels_schema(def truth_labels_path) {  // Validate truth_labels TSV/CSV or headerless 5-column truth BED schema prior to Stage 12/13.
    def truth_labels_file = require_readable_file(truth_labels_path, 'truth_labels')
    def header_line = null
    truth_labels_file.withReader { reader -> header_line = reader.readLine() }
    if (header_line == null || header_line.trim().isEmpty()) {
        fail_validation("Error: malformed truth_labels '${truth_labels_path}': file is empty or missing header")
    }
    def header_cols = header_line.trim().split(/[\t,]+|\s+/).collect { it.trim().toLowerCase() }  // Accept either a headerless 5-column BED or a headered table containing required coordinate/label columns
    def is_headerless_5col_bed = (header_cols.size() >= 5 && header_cols[1].isInteger() && header_cols[2].isInteger())
    if (!is_headerless_5col_bed) {
        def missing = []
        if (!header_cols.any { it in ['sample_id', 'egan_id', 'sample', 'egaf', 'egan'] }) missing << 'sample_id'
        if (!header_cols.any { it in ['chrom', 'chr', 'chromosome'] })                      missing << 'chrom'
        if (!header_cols.any { it in ['start', 'pos', 'start_pos', 'begin'] })              missing << 'start'
        if (!header_cols.any { it in ['end', 'stop', 'end_pos'] })                          missing << 'end'
        if (!header_cols.any { it in ['cnv_type', 'svtype', 'type', 'event_type'] })        missing << 'cnv_type'
        if (!missing.isEmpty()) {
            fail_validation("Error: malformed truth_labels '${truth_labels_path}': missing required columns ${missing.join(', ')}")
        }
    }
}

def validate_samplesheet_and_bam_indices(def samplesheet_path) {  // Validate BAM/CRAM samplesheet headers, SampleID uniqueness, file readability, and companion `.bai`/`.crai` index availability before dispatching any alignment or calling jobs.
    def samplesheet_file = require_readable_file(samplesheet_path, 'samplesheet_bams')
    def header_line = null
    samplesheet_file.withReader { reader -> header_line = reader.readLine() }
    if (header_line == null || header_line.trim().isEmpty()) {
        fail_validation("Error: malformed samplesheet '${samplesheet_path}': file is empty or missing header")
    }
    def header_cols = header_line.split('\t', -1).collect { it.trim() }  // Verify mandatory tab-separated SampleID and BAM header columns
    if (!header_cols.contains('SampleID') || !header_cols.contains('BAM')) {
        fail_validation("Error: malformed samplesheet '${samplesheet_path}': expected tab-separated columns 'SampleID' and 'BAM'")
    }
    def sample_idx = header_cols.indexOf('SampleID')
    def bam_idx    = header_cols.indexOf('BAM')
    def seen_ids   = [] as Set
    def row_count  = 0
    samplesheet_file.eachLine { line, line_number ->  // Audit every data row for non-empty unique SampleIDs, readable alignments, and sibling indices
        if (line_number == 1 || line.trim().isEmpty()) return
        def fields = line.split('\t', -1)
        if (fields.size() <= Math.max(sample_idx, bam_idx)) fail_validation("Error: malformed samplesheet '${samplesheet_path}': line ${line_number} has missing columns")
        def sample_id = fields[sample_idx].trim()
        def bam_raw   = fields[bam_idx].trim()
        if (!sample_id || !bam_raw) fail_validation("Error: malformed samplesheet '${samplesheet_path}': line ${line_number} has empty SampleID/BAM value")
        if (!seen_ids.add(sample_id)) fail_validation("Error: malformed samplesheet '${samplesheet_path}': duplicate SampleID '${sample_id}'")
        def bam_path = resolve_input_path(bam_raw, samplesheet_file.parentFile)
        if (bam_path == null || !bam_path.exists() || !bam_path.isFile() || !bam_path.canRead()) {
            fail_validation("Error: malformed samplesheet '${samplesheet_path}': unreadable BAM path '${bam_raw}' for sample '${sample_id}'")
        }
        def index_candidates = []  // Check both foo.bam.bai / foo.bai (and .cram.crai / .crai) naming conventions
        if (bam_path.name.toLowerCase().endsWith('.bam')) {
            index_candidates << new File(bam_path.toString() + '.bai')
            index_candidates << new File(bam_path.parentFile, bam_path.name.replaceAll(/(?i)\.bam$/, '.bai'))
        } else if (bam_path.name.toLowerCase().endsWith('.cram')) {
            index_candidates << new File(bam_path.toString() + '.crai')
            index_candidates << new File(bam_path.parentFile, bam_path.name.replaceAll(/(?i)\.cram$/, '.crai'))
        }
        if (!index_candidates.isEmpty() && !index_candidates.any { it.exists() && it.isFile() && it.canRead() }) {
            fail_validation("Error: missing BAM index for sample '${sample_id}' in samplesheet '${samplesheet_path}'")
        }
        row_count++
    }
    if (row_count == 0) fail_validation("Error: malformed samplesheet '${samplesheet_path}': no data rows found")
}

def validate_full_reference_assets_consistency() {  // Verify readability and cross-asset completeness of reference FASTA, FAI, dict, targets, and refFlat
    ['fasta', 'fai', 'dict', 'targets', 'refflat', 'exome_targets'].each { param_name ->
        if (is_param_set(param_name)) require_readable_file(params[param_name], param_name)
    }
    if (is_param_set('samples_path') && (!is_param_set('fasta') || !is_param_set('fai') || !is_param_set('dict') || !is_param_set('exome_targets'))) {
        fail_validation("Error: inconsistent reference assets for --workflow full: gCNV input requires --fasta, --fai, --dict, and --exome_targets together with --samples_path")
    }
    if (is_param_set('bams') && (!is_param_set('fasta') || !is_param_set('targets') || !is_param_set('refflat'))) {
        fail_validation("Error: inconsistent reference assets for --workflow full: CNVkit input requires --fasta, --targets, and --refflat together with --bams")
    }
}

def validate_icav2_runtime_assets() {  // Verify local ICAv2 container SIF readability, credentials mount directory, and mirror download directory
    if (is_param_set('icav2_container')) {
        def container_str = params.icav2_container.toString()
        if (!container_str.startsWith('docker://') && !container_str.startsWith('shub://') && !container_str.startsWith('oras://')) {
            def container_file = require_readable_file(params.icav2_container, 'icav2_container')
            if (!container_file.name.toLowerCase().endsWith('.sif')) {
                fail_validation("Error: ICAv2 asset unreadable or invalid: --icav2_container must point to a .sif file or remote container URI (${params.icav2_container})")
            }
        }
    }
    if (is_param_set('icav2_creds_dir'))        require_readable_dir(params.icav2_creds_dir, 'icav2_creds_dir')
    else if (is_param_set('ica_credentials_dir')) require_readable_dir(params.ica_credentials_dir, 'ica_credentials_dir')
    if (is_param_set('localDownloadPath'))      require_writable_dir(params.localDownloadPath, 'localDownloadPath')
}

// Open a BufferedReader transparently over plain-text or gzip/BGZF-compressed VCF files
def open_maybe_gzip_reader(File f) {
    if (f.name.toLowerCase().endsWith('.gz')) {
        FileInputStream fis = new FileInputStream(f)
        try {
            return new BufferedReader(new InputStreamReader(new java.util.zip.GZIPInputStream(fis)))
        } catch (Throwable t) { fis.close(); throw t }
    }
    return new BufferedReader(new FileReader(f))
}

// Confirm that a VCF contains a valid 8-column mandatory #CHROM..INFO header row
def validate_single_vcf_schema(File vcf_file, String context_label) {
    def saw_header = false; def valid_header = false
    def reader = open_maybe_gzip_reader(vcf_file)
    try {
        String line
        while ((line = reader.readLine()) != null) {
            if (line.startsWith('#CHROM')) {
                saw_header = true
                def fields = line.split('\t', -1)
                valid_header = (fields.size() >= 8 && fields[0] == '#CHROM' && fields[1] == 'POS' && fields[2] == 'ID' && fields[3] == 'REF' && fields[4] == 'ALT' && fields[5] == 'QUAL' && fields[6] == 'FILTER' && fields[7] == 'INFO')
                break
            }
        }
    } finally { reader.close() }
    if (!saw_header || !valid_header) fail_validation("Error: VCF schema incompatibility in ${context_label}: ${vcf_file}")
}

// Spot-check up to MAX_VCF_SCHEMA_VALIDATION_FILES VCF headers in standalone downstream modes
def validate_vcf_schema_preconditions() {
    if (['normalise', 'evaluate'].contains(workflow_mode) && is_param_set('vcf_dir')) {
        def vcf_dir = require_readable_dir(params.vcf_dir, 'vcf_dir')
        def vcfs = vcf_dir.listFiles()?.findAll { it.isFile() && (it.name.toLowerCase().endsWith('.vcf') || it.name.toLowerCase().endsWith('.vcf.gz')) } ?: []
        vcfs.take(MAX_VCF_SCHEMA_VALIDATION_FILES).each { validate_single_vcf_schema(it, "--workflow ${workflow_mode} --vcf_dir") }
    }
    if (['feature_extraction', 'survivor_with_features', 'truvari_with_features'].contains(workflow_mode) && is_param_set('merged_vcf_dir')) {
        def merged_vcf_dir = require_readable_dir(params.merged_vcf_dir, 'merged_vcf_dir')
        def suffix = (resolve_merger_mode('truvari') == 'truvari') ? '_truvari_merged' : '_survivor_union'
        def merged_vcfs = merged_vcf_dir.listFiles()?.findAll {
            it.isFile() &&
            (it.name.contains(suffix) || it.name.contains('.intra-merge.') || it.name.contains('.intra-sample-merged.') || it.name.contains('.breakpoint-refined.')) &&
            (it.name.toLowerCase().endsWith('.vcf') || it.name.toLowerCase().endsWith('.vcf.gz'))
        } ?: []
        merged_vcfs.take(MAX_VCF_SCHEMA_VALIDATION_FILES).each { validate_single_vcf_schema(it, "--workflow ${workflow_mode} --merged_vcf_dir") }
    }
}

// Ensure output directory is writable and meets the minimum free-space threshold (default 5 GiB)
def validate_io_permissions_and_disk(def output_dir_path, Integer min_free_gb = DEFAULT_MIN_FREE_GB) {
    if (output_dir_path) {
        def output_dir = require_writable_dir(output_dir_path, 'outdir')
        def free_gb = (output_dir.usableSpace / BYTES_PER_GIB)
        if (free_gb < min_free_gb) {
            fail_validation("Error: insufficient disk space in output path '${output_dir_path}'. Required at least ${min_free_gb} GB, found ${String.format('%.2f', free_gb)} GB.")
        }
    }
}

// Orchestrate all filesystem, samplesheet, schema, reference, and ICAv2 pre-flight checks applicable to the active `--workflow` mode before task submission begins.
def validate_runtime_inputs(String workflow_name) {
    validate_io_permissions_and_disk(params.get('outdir', null))
    if (['canoes', 'xhmm', 'clamms', 'exomedepth', 'svaba', 'mosdepth_consensus', 'seenv', 'igv', 'visualize', 'full', 'local', 'diagnostic', 'full_with_dragen'].contains(workflow_name) && is_param_set('samplesheet_bams')) {
        validate_samplesheet_and_bam_indices(params.samplesheet_bams)
    }
    if (!params.skip_ml_training && ['train', 'predict', 'full', 'local', 'diagnostic', 'full_with_dragen'].contains(workflow_name) && is_param_set('truth_labels')) {
        validate_truth_labels_schema(params.truth_labels)
    }
    if (['full', 'local', 'diagnostic', 'full_with_dragen'].contains(workflow_name)) {
        validate_full_reference_assets_consistency()
    }
    if (workflow_name == 'dragen' || workflow_name == 'full_with_dragen' || (workflow_name == 'full' && is_caller_enabled('dragen', workflow_name) && is_param_set('cramFilePairsUploadPath'))) {
        validate_icav2_runtime_assets()
    }
    if (['normalise', 'evaluate', 'feature_extraction', 'survivor_with_features', 'truvari_with_features'].contains(workflow_name)) {
        validate_vcf_schema_preconditions()
    }
    if (workflow_name == 'qc') {
        validate_io_permissions_and_disk(params.get('output_dir', null))
        require_readable_dir(params.input_dir, 'input_dir')
    }
}

// Return true when --validate_only or -stub-run (without --run_stub_dag) requests dry pre-flight only
def is_validation_only_mode() {
    if (params.get('validate_only', false)) return true
    return workflow.stubRun && !params.get('run_stub_dag', false)
}

// Shared helper for standalone merge workflows: enforces min caller dirs and runs Stages 5-6
def gather_vcfs() {
    def dir_count = CALLER_DIR_PARAMS.count { params.get(it, false) }
    def min_dirs  = (params.get('min_callers', 1) != null ? params.get('min_callers', 1) : 1) as int
    if (dir_count < min_dirs) {
        exit 1, "Error: You must provide VCF directories for at least ${min_dirs} caller(s) (e.g., --canoes_dir and --clamms_dir) to run consensus modules."
    }
    PHASE2_FILTER_NORMALISE()
    return PHASE2_FILTER_NORMALISE.out.vcfs
}

// Emit formatted CLI usage banner from WorkflowUtils
def print_pipeline_help() {
    log.info WorkflowUtils.formatHelpBanner()
}

// -------------------------------------------------------------------------------------
// 5. END-TO-END 20-STAGE PIPELINE (Reads Top-to-Bottom: Phases 1 -> 8)
// -------------------------------------------------------------------------------------
// Master continuous 8-phase / 20-stage orchestration subworkflow (`local`, `diagnostic`, `full`, `full_with_dragen`). Chains Phase 1 alignment/pangenome staging through Phase 2 multi-caller discovery, Phase 3 merging/refinement, Phase 4 feature DB & CatBoost ML (Pathway CatBoost [ML -> IAF] or Pathway IAF [IAF -> ML]), Phases 6-8 clinical annotation and visualisation, and Phase 5 longitudinal quality/truthset benchmarking.
workflow RUN_BENCHMARK_PIPELINE {
    // Resolve active intra-sample SV merger engine and Pathway CatBoost (default ML -> IAF) vs Pathway IAF ordering
    def mergerMode   = resolve_merger_mode('truvari')
    def is_pathway_b = !((params.get('ml_pathway', 'B') ?: 'B').toString().trim().toLowerCase() in ['a', 'iaf', 'pathway_iaf', 'iaf_first'])

    // PART 1, PHASE 1 (Stages 1-3): Alignment Staging, Pangenome Surjection & Reference Resolution
    PHASE1_PREPROCESSING()

    // PART 1, PHASE 2 (Stages 4-6): Multi-Caller Discovery, Quality Filtering & Lander-Waterman Normalisation
    PHASE2_CALLING(
        PHASE1_PREPROCESSING.out.bams,
        PHASE1_PREPROCESSING.out.unsliced_bams,
        PHASE1_PREPROCESSING.out.ref_fasta,
        PHASE1_PREPROCESSING.out.ref_fai,
        workflow_mode
    )

    // Compute DAG activation flags for CNV callers, SV breakpoint refinement, and CatBoost ML
    boolean has_cnv_callers = ['canoes', 'clamms', 'xhmm', 'cnvkit', 'gatk', 'dragen', 'exomedepth'].any { is_caller_enabled(it, workflow_mode) }
    boolean sv_ran          = (params.get('run_svaba', false) || params.get('dragen_sv_dir', false) || (is_caller_enabled('dragen', workflow_mode) && workflow_mode != 'local' && workflow_mode != 'diagnostic' && params.get('cramFilePairsUploadPath', false)))
    boolean ran_catboost    = !params.skip_ml_training && (is_param_set('truth_labels') || is_param_set('truth_bed') || is_param_set('catboost_pretrained_model'))

    // Initialise downstream checkpoint channels to empty so Phase 5 evaluation stays safely wired
    def ch_intrasample_merged  = Channel.empty()
    def ch_refined_intrasample = Channel.empty()
    def ch_cohort_merged_raw   = Channel.empty()
    def ch_catboost_predicted  = Channel.empty()
    def ch_af_filtered         = Channel.empty()
    def ch_annotated_vcf       = Channel.empty()
    def ch_classifycnv_scored  = Channel.empty()
    def ch_acmg_vcfs           = Channel.empty()

    if (has_cnv_callers) {
        // PART 1, PHASE 3 (Stages 7-9): Intra-Sample Merge -> Breakpoint Refinement -> Inter-Sample Cohort Merge
        PHASE3_MERGING(
            PHASE2_CALLING.out.normalised_vcfs,
            PHASE2_CALLING.out.sv_vcfs,
            sv_ran,
            mergerMode
        )
        ch_intrasample_merged  = PHASE3_MERGING.out.intrasample_merged
        ch_refined_intrasample = PHASE3_MERGING.out.refined_intrasample
        ch_cohort_merged_raw   = PHASE3_MERGING.out.cohort_merged_raw

        // PART 1, PHASE 4 (Stages 10-11): Feature Extraction & Cohort Feature Database
        PHASE4_FEATURES_AND_DB(
            ch_refined_intrasample,
            PHASE3_MERGING.out.collapsed_vcf,
            PHASE3_MERGING.out.grouped_vcfs,
            PHASE2_CALLING.out.coverage_cnn,
            PHASE1_PREPROCESSING.out.bams,
            PHASE3_MERGING.out.cohort_merged,
            mergerMode
        )

        // Collect all per-sample feature tables and determine whether Stage 16 IAF filtering is active
        def ch_features_list = PHASE4_FEATURES_AND_DB.out.features_tsv.map { it[1] }.collect()
        def ch_rare_data     = Channel.empty()
        boolean has_rare_csv = !params.get('skip_cohort_merge', false) && !params.get('skip_af_filtering', false)

        if (is_pathway_b) {
            // PATHWAY CATBOOST (Canonical, legacy B): Stages 12-13 CatBoost -> Stage 16 IAF Filtering
            // ML triage suppresses technical noise across the full cohort before internal AF computation
            def vcfs_for_ml = !params.get('skip_cohort_merge', false)
                ? PHASE3_MERGING.out.cohort_merged.map { it[1] }.collect()
                : ch_refined_intrasample.map { it[1] }.collect()
            PHASE4_CATBOOST(ch_features_list, vcfs_for_ml)
            ch_catboost_predicted = PHASE4_CATBOOST.out.predicted_vcfs

            if (has_rare_csv) {
                def vcf_for_iaf = ran_catboost
                    ? ch_catboost_predicted.flatten().filter { f -> !f.name.endsWith('.tbi') && !f.name.endsWith('.csi') }.map { f -> ['full_cohort', f] }
                    : PHASE3_MERGING.out.cohort_merged
                PHASE6_IAF_FILTER(vcf_for_iaf)
                ch_af_filtered = PHASE6_IAF_FILTER.out.rare_vcf
                ch_rare_data   = PHASE6_IAF_FILTER.out.rare_data
            }
        } else {
            // PATHWAY IAF (Exploratory, legacy A): Stage 16 IAF Filtering -> Stages 12-13 CatBoost
            if (has_rare_csv) {  // Isolates rare cohort variants first, then scores the rare callset with CatBoost
                PHASE6_IAF_FILTER(PHASE3_MERGING.out.cohort_merged)
                ch_af_filtered = PHASE6_IAF_FILTER.out.rare_vcf
                ch_rare_data   = PHASE6_IAF_FILTER.out.rare_data
            }
            def vcfs_for_ml = has_rare_csv
                ? ch_af_filtered.map { it[1] }.collect()
                : (!params.get('skip_cohort_merge', false)
                    ? PHASE3_MERGING.out.cohort_merged.map { it[1] }.collect()
                    : ch_refined_intrasample.map { it[1] }.collect())
            PHASE4_CATBOOST(ch_features_list, vcfs_for_ml)
            ch_catboost_predicted = PHASE4_CATBOOST.out.predicted_vcfs
        }

        // PART 2, PHASE 7 (Stages 17-18): AnnotSV Variant Annotation & ClassifyCNV ACMG Scoring
        def has_cohort_or_af = !params.get('skip_cohort_merge', false) || ran_catboost
        if (!params.get('skip_annotation', false) && has_cohort_or_af) {
            // Re-key CatBoost predicted VCFs to 'full_cohort' (cohort mode) or SampleID (per-sample mode)
            def catboost_keyed = { ch_pred ->
                def cohort_mode = !params.get('skip_cohort_merge', false)
                ch_pred.flatten()
                    .filter { f -> !f.name.endsWith('.tbi') && !f.name.endsWith('.csi') }
                    .map { f -> [cohort_mode ? 'full_cohort' : extract_sample_id_from_vcf(f), f] }
            }
            // Select the terminal filtered/validated VCF matching Pathway CatBoost vs Pathway IAF order
            def vcf_for_annotsv = is_pathway_b
                ? (has_rare_csv ? ch_af_filtered : (ran_catboost ? catboost_keyed(ch_catboost_predicted) : PHASE3_MERGING.out.cohort_merged))
                : (ran_catboost ? catboost_keyed(ch_catboost_predicted) : (has_rare_csv ? ch_af_filtered : PHASE3_MERGING.out.cohort_merged))

            PHASE7_ANNOTATE_AND_SCORE(
                vcf_for_annotsv,
                ch_rare_data,
                ch_refined_intrasample,
                has_rare_csv,
                ((!is_pathway_b && ran_catboost) || params.get('quarantine_outlier_samples', false))
            )
            ch_annotated_vcf      = PHASE7_ANNOTATE_AND_SCORE.out.annotated_vcf
            ch_acmg_vcfs          = PHASE7_ANNOTATE_AND_SCORE.out.acmg_vcfs
            ch_classifycnv_scored = PHASE7_ANNOTATE_AND_SCORE.out.scored_vcf
        }

        // PART 2, PHASE 8 (Stages 19-20): SeeNV Static Infographics & Offline Interactive IGV Reports
        def want_seenv = params.get('run_seenv', false) || params.get('visualize', false)
        def want_igv   = params.get('generate_igv_reports', false) || params.get('run_igv', false) || params.get('visualize', false)
        if (want_seenv || want_igv) {
            // Determine whether visualisations consume the annotated cohort VCF or per-sample VCFs
            def use_cohort_vis    = (!params.get('skip_annotation', false) && !params.get('skip_cohort_merge', false))
            def use_persample_vis = (!params.get('skip_annotation', false) && params.get('skip_cohort_merge', false) && ran_catboost)
            PHASE8_VISUALISE(
                PHASE1_PREPROCESSING.out.bams,
                ch_classifycnv_scored,
                ch_refined_intrasample,
                ch_rare_data,
                PHASE1_PREPROCESSING.out.ref_fasta,
                PHASE1_PREPROCESSING.out.ref_fai,
                use_cohort_vis,
                use_persample_vis,
                has_rare_csv,
                want_seenv,
                want_igv
            )
        }
    }

    // PART 1, PHASE 5 (Stages 14-15): Quality Metrics, Attrition Funnel & Truthset Performance Evaluation
    PHASE5_EVALUATION(
        PHASE2_CALLING.out.raw_vcfs_comp,
        PHASE2_CALLING.out.filtered_vcfs_comp,
        PHASE2_CALLING.out.normalised_vcfs_comp,
        ch_intrasample_merged,
        ch_refined_intrasample,
        ch_cohort_merged_raw,
        ch_catboost_predicted,
        ch_af_filtered,
        ch_annotated_vcf,
        ch_classifycnv_scored,
        ch_acmg_vcfs,
        has_cnv_callers ? 1 : 0,
        sv_ran,
        ran_catboost,
        is_pathway_b,
        mergerMode
    )
}

// -------------------------------------------------------------------------------------
// 6. TOP-LEVEL WORKFLOW ROUTER (End-to-End OR Any Single Stage 1..20)
// -------------------------------------------------------------------------------------
// Unnamed root Nextflow DSL2 entry workflow. Handles `--help`, executes strict pre-flight parameter and filesystem validation, short-circuits on `--validate_only` / stub validation, and dispatches either a single standalone stage (Stages 1-20) or the continuous end-to-end pipeline via `--workflow`.
workflow {
    if (params.get('help', false)) {  // Print formatted help banner and exit cleanly when --help is requested
        print_pipeline_help()
        return
    }
    validate_required_params(workflow_mode)  // Execute strict pre-flight CLI, samplesheet, schema, and disk-space gates
    validate_runtime_inputs(workflow_mode)
    if (is_validation_only_mode()) {
        log.info "Validation-only execution mode detected (stub-run); exiting before process execution."
        return
    }

    switch (params.workflow ?: workflow_mode) {

        // =========================================================================
        // PART 1, PHASE 1 (Stages 1-3): Pre-Processing, Pangenome, QC & Target BED
        // =========================================================================
        case['qc']:  // Standalone Stage 2: Target-aware BAM/CRAM QC, MultiQC, sex/ploidy & contamination
            RUN_QC(params.input_dir, params.output_dir, params.ref_genome, params.target_bed, params.mapq_threshold, params.threads)
            break

        case['mosdepth_consensus']:  // Standalone Stage 3: Mosdepth empirical consensus target BED + Picard interval_list
            PHASE1_MOSDEPTH_CONSENSUS()
            break

        case ['cram_to_bam', 'cram_to_target_bam']:  // Standalone Stage 1: Forensically verified CRAM -> BAM (unsliced or target-padded)
            def ref_fa_c2b  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_c2b = file(WorkflowUtils.resolveParam(params, 'fai'))
            if (params.get('samplesheet_crams', false)) {
                Channel.fromPath(params.samplesheet_crams).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.CRAM}"), file(WorkflowUtils.resolveIndexPath("${row.CRAM}", row.CRAI ?: null)) ] }
                    .set { ch_cram_pairs }
            } else if (params.get('input_dir', false)) {
                Channel.fromFilePairs("${params.input_dir}/*.{cram,cram.crai}", size: 2)
                    .map { id, files -> [ id.replaceAll(/\.md$/, ''), files.find { it.name.endsWith('.cram') }, files.find { it.name.endsWith('.crai') } ] }
                    .set { ch_cram_pairs }
            } else {
                exit 1, "Please provide --samplesheet_crams or --input_dir for cram_to_bam conversion."
            }
            if (workflow_mode == 'cram_to_target_bam' || params.get('enable_target_slicing', false)) {
                def target_bed_p = params.get('target_bed', params.get('probes', params.get('probes_bed', params.get('targets', ''))))
                if (!target_bed_p) exit 1, "cram_to_target_bam requires --target_bed or --probes."
                RUN_CRAM_TO_TARGET_PADDED_BAM_CONVERSION(ch_cram_pairs, ref_fa_c2b, ref_fai_c2b, file(target_bed_p))
            } else {
                RUN_CRAM_TO_BAM_CONVERSION(ch_cram_pairs, ref_fa_c2b, ref_fai_c2b)
            }
            break

        case['bam_to_cram']:  // Standalone Stage 1: Forensically verified BAM -> reference-compressed CRAM + CRAI
            def ref_fa_b2c  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_b2c = file(WorkflowUtils.resolveParam(params, 'fai'))
            if (params.get('samplesheet_bams', false)) {
                Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.BAM}"), file(WorkflowUtils.resolveIndexPath("${row.BAM}", row.BAI ?: null)) ] }
                    .set { ch_bam_pairs }
            } else if (params.get('input_dir', false)) {
                Channel.fromFilePairs("${params.input_dir}/*.{bam,bam.bai}", size: 2)
                    .map { id, files -> [ id.replaceAll(/\.md$/, ''), files.find { it.name.endsWith('.bam') }, files.find { it.name.endsWith('.bai') } ] }
                    .set { ch_bam_pairs }
            } else {
                exit 1, "Please provide --samplesheet_bams or --input_dir for bam_to_cram conversion."
            }
            RUN_BAM_TO_CRAM_CONVERSION(ch_bam_pairs, ref_fa_b2c, ref_fai_b2c)
            break

        case ['fastq_to_bam', 'align_fastq', 'fastq_to_cram', 'fastq_to_sanger_bam', 'fastq_to_bam_sanger', 'fastq_to_sanger_cram', 'fastq_to_cram_sanger']:  // Standalone Stage 1: Verified FASTQ -> BAM/CRAM alignment (standard BWA-MEM or Sanger protocol)
            def active_wf = params.workflow ?: workflow_mode
            if (active_wf.contains('sanger')) log.warn "DEPRECATION: '--workflow ${active_wf}' is a legacy alias; prefer '--workflow fastq_to_bam' or 'fastq_to_cram'."
            def ref_fa_fq  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_fq = file(WorkflowUtils.resolveParam(params, 'fai'))
            if (params.get('manifest', false) && active_wf in ['fastq_to_bam', 'align_fastq']) {
                Channel.fromPath(params.manifest).splitCsv(header: true, sep: '\t')  // Acquire 1KGP exome FASTQs from S3 manifest prior to alignment
                    .map { row -> [ "${row.SampleID}", "${row.RunAccession ?: (row.RunID ?: row.Run)}", "${row.FastqR1_URL ?: ''}", "${row.FastqR2_URL ?: ''}" ] }
                    .set { ch_manifest_f2b }
                RUN_1KGP_FASTQ_ACQUISITION(ch_manifest_f2b)
                ch_fastq_pairs = RUN_1KGP_FASTQ_ACQUISITION.out.fastq_pairs
            } else if (params.get('samplesheet_fastqs', false)) {
                Channel.fromPath(params.samplesheet_fastqs).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}", file("${row.FastqR1}"), file("${row.FastqR2}") ] }
                    .set { ch_fastq_pairs }
            } else if (params.get('input_dir', false)) {
                Channel.fromFilePairs("${params.input_dir}/*_{1,2}.fastq.gz", size: 2)
                    .map { id, files -> [ id, files[0], files[1] ] }
                    .set { ch_fastq_pairs }
            } else {
                exit 1, "Please provide --samplesheet_fastqs or --input_dir for --workflow ${active_wf}."
            }
            if (active_wf in ['fastq_to_sanger_bam', 'fastq_to_bam_sanger'])       RUN_FASTQ_TO_BAM_SANGER_ALIGNMENT(ch_fastq_pairs, ref_fa_fq, ref_fai_fq)
            else if (active_wf in ['fastq_to_sanger_cram', 'fastq_to_cram_sanger']) RUN_FASTQ_TO_CRAM_SANGER_ALIGNMENT(ch_fastq_pairs, ref_fa_fq, ref_fai_fq)
            else if (active_wf == 'fastq_to_cram')                                  RUN_FASTQ_TO_CRAM_ALIGNMENT(ch_fastq_pairs, ref_fa_fq, ref_fai_fq)
            else                                                                    RUN_FASTQ_TO_BAM_ALIGNMENT(ch_fastq_pairs, ref_fa_fq, ref_fai_fq)
            break

        case ['bam_to_fastq']:  // Standalone Stage 1: Read-count verified BAM -> paired R1/R2 FASTQ extraction
            if (params.get('samplesheet_bams', false)) {
                Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.BAM}"), file(WorkflowUtils.resolveIndexPath("${row.BAM}", row.BAI ?: null)) ] }
                    .set { ch_bam_pairs_f }
            } else if (params.get('input_dir', false)) {
                Channel.fromFilePairs("${params.input_dir}/*.{bam,bam.bai}", size: 2)
                    .map { id, files -> [ id.replaceAll(/\.md$/, ''), files.find { it.name.endsWith('.bam') }, files.find { it.name.endsWith('.bai') } ] }
                    .set { ch_bam_pairs_f }
            } else {
                exit 1, "Please provide --samplesheet_bams or --input_dir for bam_to_fastq extraction."
            }
            RUN_BAM_TO_FASTQ_EXTRACTION(ch_bam_pairs_f)
            break

        case ['cram_to_fastq']:  // Standalone Stage 1: Read-count verified CRAM -> paired R1/R2 FASTQ extraction
            def ref_fa_c2f  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_c2f = file(WorkflowUtils.resolveParam(params, 'fai'))
            if (params.get('samplesheet_crams', false)) {
                Channel.fromPath(params.samplesheet_crams).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.CRAM}"), file(WorkflowUtils.resolveIndexPath("${row.CRAM}", row.CRAI ?: null)) ] }
                    .set { ch_cram_pairs_f }
            } else if (params.get('input_dir', false)) {
                Channel.fromFilePairs("${params.input_dir}/*.{cram,cram.crai}", size: 2)
                    .map { id, files -> [ id.replaceAll(/\.md$/, ''), files.find { it.name.endsWith('.cram') }, files.find { it.name.endsWith('.crai') } ] }
                    .set { ch_cram_pairs_f }
            } else {
                exit 1, "Please provide --samplesheet_crams or --input_dir for cram_to_fastq extraction."
            }
            RUN_CRAM_TO_FASTQ_EXTRACTION(ch_cram_pairs_f, ref_fa_c2f, ref_fai_c2f)
            break

        case ['pangenome_realign']:  // Standalone Stage 1: HPRC pangenome graph realignment + GRCh38 BAM surjection from BAM/CRAM
            def ref_fa_pg  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_pg = file(WorkflowUtils.resolveParam(params, 'fai'))
            if (params.get('samplesheet_crams', false)) {
                Channel.fromPath(params.samplesheet_crams).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.CRAM}"), file(WorkflowUtils.resolveIndexPath("${row.CRAM}", row.CRAI ?: null)) ] }
                    .set { ch_pg_crams }
                RUN_PANGENOME_CRAM_REALIGNMENT(ch_pg_crams, ref_fa_pg, ref_fai_pg)
            } else if (params.get('samplesheet_bams', false)) {
                // Auto-detect CRAM rows inside --samplesheet_bams and route to matching extraction path
                def pg_ss_file = file(params.samplesheet_bams)
                def pg_first   = pg_ss_file.exists() ? pg_ss_file.readLines().find { it.trim() && !it.startsWith('SampleID') } : null
                if (pg_first && pg_first.trim().toLowerCase().split('\t').any { it.endsWith('.cram') }) {
                    Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                        .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.BAM}"), file(WorkflowUtils.resolveIndexPath("${row.BAM}", row.CRAI ?: null)) ] }
                        .set { ch_pg_crams }
                    RUN_PANGENOME_CRAM_REALIGNMENT(ch_pg_crams, ref_fa_pg, ref_fai_pg)
                } else {
                    Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                        .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.BAM}"), file(WorkflowUtils.resolveIndexPath("${row.BAM}", row.BAI ?: null)) ] }
                        .set { ch_pg_bams }
                    RUN_PANGENOME_BAM_REALIGNMENT(ch_pg_bams, ref_fa_pg, ref_fai_pg)
                }
            } else if (params.get('input_dir', false)) {
                if (file("${params.input_dir}/*.cram")) {
                    Channel.fromFilePairs("${params.input_dir}/*.{cram,cram.crai}", size: 2)
                        .map { id, files -> [ id.replaceAll(/\.md$/, ''), files.find { it.name.endsWith('.cram') }, files.find { it.name.endsWith('.crai') } ] }
                        .set { ch_pg_crams }
                    RUN_PANGENOME_CRAM_REALIGNMENT(ch_pg_crams, ref_fa_pg, ref_fai_pg)
                } else {
                    Channel.fromFilePairs("${params.input_dir}/*.{bam,bam.bai}", size: 2)
                        .map { id, files -> [ id.replaceAll(/\.md$/, ''), files.find { it.name.endsWith('.bam') }, files.find { it.name.endsWith('.bai') } ] }
                        .set { ch_pg_bams }
                    RUN_PANGENOME_BAM_REALIGNMENT(ch_pg_bams, ref_fa_pg, ref_fai_pg)
                }
            } else {
                exit 1, "Please provide --samplesheet_bams, --samplesheet_crams, or --input_dir for --workflow pangenome_realign."
            }
            break

        case ['pangenome_align_fastq']:  // Standalone Stage 1: Direct paired FASTQ -> HPRC pangenome graph -> linear GRCh38 BAM
            def ref_fa_pgf  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_pgf = file(WorkflowUtils.resolveParam(params, 'fai'))
            if (params.get('samplesheet_fastqs', false)) {
                Channel.fromPath(params.samplesheet_fastqs).splitCsv(header: true, sep: '\t')
                    .map { row -> [ "${row.SampleID}", file("${row.FastqR1}"), file("${row.FastqR2}") ] }
                    .set { ch_pg_fastqs }
            } else if (params.get('input_dir', false)) {
                Channel.fromFilePairs("${params.input_dir}/*_{1,2}.fastq.gz", size: 2)
                    .map { id, files -> [ id, files[0], files[1] ] }
                    .set { ch_pg_fastqs }
            } else {
                exit 1, "Please provide --samplesheet_fastqs or --input_dir for --workflow pangenome_align_fastq."
            }
            RUN_PANGENOME_FASTQ_ALIGNMENT(ch_pg_fastqs, ref_fa_pgf, ref_fai_pgf)
            break

        // =========================================================================
        // PART 1, PHASE 2 (Stages 4-6): Single Callers, Filtering & Normalisation
        // =========================================================================
        case['canoes']:  // Standalone Stage 4: CANOES Negative Binomial HMM caller across detected autosomes
            def canoes_chroms = detect_autosomes(params.probes ?: params.probes_bed ?: params.targets)
            Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                .map { row ->
                    def bai_p = row.BAI ?: (file("${row.BAM}.bai").exists() ? "${row.BAM}.bai" : "${row.BAM}".replaceAll(/\.bam$/, '.bai'))
                    [ "${row.SampleID}".replaceAll(/\.md$/, ''), "${row.BAM}", bai_p ]
                }
                .ifEmpty { error "canoes workflow: no samples found in samplesheet '${params.samplesheet_bams}'." }
                .set { ch_bams }
            RUN_CANOES(ch_bams, canoes_chroms, file(params.fai))
            break

        case['xhmm']:  // Standalone Stage 4: XHMM PCA/SVD denoising + Viterbi HMM caller
            Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                .map { row ->
                    def bai_p = row.BAI ?: (file("${row.BAM}.bai").exists() ? "${row.BAM}.bai" : "${row.BAM}".replaceAll(/\.bam$/, '.bai'))
                    [ "${row.SampleID}".replaceAll(/\.md$/, ''), "${row.BAM}", bai_p ]
                }
                .ifEmpty { error "xhmm workflow: no samples found in samplesheet '${params.samplesheet_bams}'." }
                .set { ch_bams }
            RUN_XHMM(ch_bams)
            break

        case['clamms']:  // Standalone Stage 4: CLAMMS mappability-aware mixture-model caller
            Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                .map { row ->
                    def bai_p = row.BAI ?: (file("${row.BAM}.bai").exists() ? "${row.BAM}.bai" : "${row.BAM}".replaceAll(/\.bam$/, '.bai'))
                    [ "${row.SampleID}".replaceAll(/\.md$/, ''), "${row.BAM}", bai_p ]
                }
                .ifEmpty { error "clamms workflow: no samples found in samplesheet '${params.samplesheet_bams}'." }
                .set { ch_bams }
            RUN_CLAMMS(ch_bams, file(params.fai))
            break

        case['dragen']:  // Standalone Stage 4: Illumina ICAv2 DRAGEN Germline Enrichment cloud caller
            Channel.fromPath(params.cramFilePairsUploadPath, checkIfExists: true)
                .filter { f -> f.name.endsWith('.cram') || f.name.endsWith('.bam') }
                .map { primary ->
                    def sampleId  = primary.name.replaceAll(/\.(cram|bam)$/, '').replaceAll(/\.md$/, '')
                    def indexFile = file(WorkflowUtils.resolveIndexPath(primary.toString(), null))
                    [sampleId, [primary, indexFile.exists() ? indexFile : null]]
                }
                .filter { sampleId, pair -> pair[1] != null }
                .ifEmpty { error "dragen workflow: no indexed CRAM/BAM pairs found in '${params.cramFilePairsUploadPath}'." }
                .set { ch_cramPairs }
            RUN_DRAGEN(ch_cramPairs)
            break

        case['cnvkit']:  // Standalone Stage 4: CNVkit dual on-target + antitarget CBS segmentation caller
            def glob_pattern = params.bams.contains('{') ? params.bams : params.bams.replaceAll(/\.bam$/, '.{bam,bai,bam.bai}')
            Channel.fromPath(glob_pattern)
                .map { it ->
                    def sample_id = it.name.replaceAll(/\.bam\.bai$/, '').replaceAll(/\.bam$/, '').replaceAll(/\.bai$/, '').replaceAll(/\.md$/, '')
                    [sample_id, it]
                }
                .groupTuple(size: 2)
                .map { id, files -> [id, files.find { it.extension == 'bam' }, files.find { it.extension == 'bai' }] }
                .filter { id, bam, bai ->
                    def tl = params.get('test_list', 'all')
                    (tl != "all" && tl != "") ? tl.tokenize(',').contains(id) : true
                }
                .set { ch_bams_filtered }
            ch_bams_final = (params.get('test_size', -1).toInteger() > 0) ? ch_bams_filtered.take(params.get('test_size', -1).toInteger()) : ch_bams_filtered
            RUN_CNVKIT(ch_bams_final, file(params.fasta), file(params.targets), file(params.refflat))
            break

        case['gcnv']:  // Standalone Stage 4: GATK-gCNV sharded hierarchical Bayesian CNV caller
            Channel.fromPath(params.samples_path)
                .filter { it.name.endsWith('.bam') || it.name.endsWith('.cram') }
                .map { it -> [ it.baseName.replaceAll(/\.md$/, ''), it, file(WorkflowUtils.resolveIndexPath(it.toString(), null)) ] }
                .ifEmpty { error "gcnv workflow: no BAM/CRAM files found matching '${params.samples_path}'." }
                .set { ch_bams }
            RUN_GCNV(ch_bams, file(params.fasta), file(params.fai), file(params.dict), file(params.exome_targets))
            break

        case['exomedepth']:  // Standalone Stage 4: ExomeDepth Beta-Binomial dynamic-reference CNV caller
            Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                .map { row ->
                    def sid   = "${row.SampleID}".replaceAll(/\.md$/, '')
                    def bai_p = row.BAI ?: (file("${row.BAM}.bai").exists() ? "${row.BAM}.bai" : "${row.BAM}".replaceAll(/\.bam$/, '.bai'))
                    [ sid, "${row.BAM}", bai_p ]
                }
                .ifEmpty { error "exomedepth workflow: no samples found in samplesheet '${params.samplesheet_bams}'." }
                .set { ch_bams }
            RUN_EXOMEDEPTH(ch_bams, file(params.fai))
            break

        case['svaba']:  // Standalone Stage 4b: SvABA local de novo assembly SV caller for Stage 8 refinement
            def svaba_bams = Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                .map { row -> [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.BAM}"), file(WorkflowUtils.resolveIndexPath("${row.BAM}", row.BAI ?: null)) ] }
            SVABA(svaba_bams, file(params.fasta ?: params.ref), file(params.fai), file(params.target_bed ?: params.probes ?: params.exome_targets))
            break

        case['filter']:
            // Standalone Stage 5: Caller-Specific Quality Score Filtering (optionally + Stage 6 unless --skip_normalisation)
            params.skip_normalisation = params.containsKey('skip_normalisation') ? params.skip_normalisation : true
            PHASE2_FILTER_NORMALISE()
            break

        case['normalise']:
            // Standalone Stage 6: Adjusted Lander-Waterman Quality Score Normalisation
            Channel.fromPath(params.vcf_dir + '/*.vcf*')
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                .map { f -> [extract_sample_id_from_vcf(f), f, params.caller.toUpperCase()] }
                .ifEmpty { error "normalise workflow: no VCF files found in '${params.vcf_dir}'." }
                .set { ch_vcfs }
            RUN_NORMALISE(ch_vcfs)
            break

        // =========================================================================
        // PART 1, PHASE 3 (Stages 7-9): Merging, Breakpoint Refinement & Cohort Merge
        // =========================================================================
        case['merge']:  // Standalone Stage 7: Merger-agnostic intra-sample consensus merge (+ optional features)
            def ch_merge_vcfs = gather_vcfs()
            def m_mode  = resolve_merger_mode('truvari')
            def do_feat = params.get('extract_features', false).toString().toBoolean()
            if (m_mode == 'survivor') {
                if (do_feat) RUN_SURVIVOR_WITH_FEATURES(ch_merge_vcfs) else RUN_SURVIVOR(ch_merge_vcfs)
            } else {
                if (do_feat) RUN_TRUVARI_WITH_FEATURES(ch_merge_vcfs) else RUN_TRUVARI(ch_merge_vcfs)
            }
            break

        case['survivor']:  // Standalone Stage 7: SURVIVOR intra-sample merge + optional truthset evaluation & annotation
            def ch_surv_vcfs = gather_vcfs()
            RUN_SURVIVOR(ch_surv_vcfs)
            def qc_str      = params.get('run_qc', false) ? "QC" : "NoQC"
            def bed_str     = ((params.probes_bed ?: '').toString().contains('mosdepth') || (params.standard_bed ?: '').toString().contains('mosdepth')) ? "Mosdepth" : "Control"
            def run_name    = "${bed_str}_${qc_str}_SURVIVOR"
            if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
                def filtered_comp = PHASE2_FILTER_NORMALISE.out.labeled_vcfs.map { label, f -> ["${label}_${run_name}", f] }
                def merged_comp   = RUN_SURVIVOR.out.union_vcf.map { sample_id, f -> ["merged_intrasample_${run_name}", f] }
                EVALUATE_COMPARATIVE(filtered_comp.mix(merged_comp), file(params.truth_bed), file(params.probes_bed))
            }
            if (!params.get('skip_annotation', false)) {
                def annotsv_db_ch = params.get('annotsv_db', false) ? Channel.value(file(params.annotsv_db)) : (DOWNLOAD_ANNOTSV_DB() ? DOWNLOAD_ANNOTSV_DB.out.db_dir.first() : Channel.empty())
                def probes_bed_file = params.probes_bed ?: params.probes ?: params.target_bed ?: params.targets
                if (!probes_bed_file) error "ERROR: Must provide --probes_bed, --probes, or --target_bed."
                RUN_CONSENSUS_ANNOTATION(run_name, RUN_SURVIVOR.out.union_vcf.map { sample_id, vcf -> vcf }, annotsv_db_ch, file(probes_bed_file))
            }
            break

        case['truvari']:  // Standalone Stage 7: Truvari intra-sample merge + optional truthset evaluation & annotation
            def ch_truv_vcfs = gather_vcfs()
            RUN_TRUVARI(ch_truv_vcfs)
            def qc_str_tr   = params.get('run_qc', false) ? "QC" : "NoQC"
            def bed_str_tr  = ((params.probes_bed ?: '').toString().contains('mosdepth') || (params.standard_bed ?: '').toString().contains('mosdepth')) ? "Mosdepth" : "Control"
            def run_name_tr = "${bed_str_tr}_${qc_str_tr}_TRUVARI"
            if (params.get('truth_bed', false) && params.get('probes_bed', false)) {
                def filtered_comp = PHASE2_FILTER_NORMALISE.out.labeled_vcfs.map { label, f -> ["${label}_${run_name_tr}", f] }
                def merged_comp   = RUN_TRUVARI.out.merged_vcf.map { sample_id, f -> ["merged_intrasample_${run_name_tr}", f] }
                EVALUATE_COMPARATIVE(filtered_comp.mix(merged_comp), file(params.truth_bed), file(params.probes_bed))
            }
            if (!params.get('skip_annotation', false)) {
                def annotsv_db_ch = params.get('annotsv_db', false) ? Channel.value(file(params.annotsv_db)) : (DOWNLOAD_ANNOTSV_DB() ? DOWNLOAD_ANNOTSV_DB.out.db_dir.first() : Channel.empty())
                def probes_bed_file = params.probes_bed ?: params.probes ?: params.target_bed ?: params.targets
                if (!probes_bed_file) error "ERROR: Must provide --probes_bed, --probes, or --target_bed."
                RUN_CONSENSUS_ANNOTATION(run_name_tr, RUN_TRUVARI.out.merged_vcf.map { sample_id, vcf -> vcf }, annotsv_db_ch, file(probes_bed_file))
            }
            break

        case['survivor_with_features']:  // Standalone Stage 7+10: SURVIVOR merge chained directly into biophysical feature extraction
            RUN_SURVIVOR_WITH_FEATURES(gather_vcfs())
            break

        case['truvari_with_features']:  // Standalone Stage 7+10: Truvari merge chained directly into biophysical feature extraction
            RUN_TRUVARI_WITH_FEATURES(gather_vcfs())
            break

        case['refine']:
            // Standalone Stage 8: Breakpoint Refinement (CNV merged VCFs + SvABA/DRAGEN SV VCFs)
            def ch_cnv_to_refine = Channel.fromPath("${params.merged_vcf_dir}/*.vcf*")
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                .map { f ->
                    def sid = extract_sample_id_from_vcf(f)
                    def tbi = file("${f}.tbi").exists() ? file("${f}.tbi") : []
                    [ sid, f, tbi ]
                }
                .ifEmpty { error "refine workflow: no merged CNV VCFs found in '${params.merged_vcf_dir}'." }
            def sv_raw = Channel.fromPath("${params.sv_vcf_dir}/*.vcf*")
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                .ifEmpty { error "refine workflow: no SV VCFs found in '${params.sv_vcf_dir}'." }
            BGZIP_SORT_INDEX_SV_VCF(sv_raw, params.get('sv_caller', 'SVABA'), 'out_SV/sv_vcfs')
            RUN_BREAKPOINT_REFINEMENT(ch_cnv_to_refine, BGZIP_SORT_INDEX_SV_VCF.out.sv_vcf_tuple)
            break

        case['cohort_merge']:
            // Standalone Stage 9: Inter-Sample Cohort CNV Merging
            def ch_sample_vcfs = Channel.fromPath("${params.vcf_dir}/*.vcf*")
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                .ifEmpty { error "cohort_merge workflow: no per-sample VCFs found in '${params.vcf_dir}'." }
                .collect()
            MERGE_CONSENSUS_COHORT(ch_sample_vcfs)
            break

        // =========================================================================
        // PART 1, PHASE 4 (Stages 10-13): Feature Extraction, Cohort DB & CatBoost
        // =========================================================================
        case['feature_extraction']:  // Standalone Stage 10: Extract multidimensional genomic/coverage/concordance features
            if (resolve_merger_mode('truvari') == 'truvari') {
                // Truvari branch: pair each merged/refined VCF with its sibling _truvari_collapsed VCF if present
                Channel.fromPath(params.merged_vcf_dir + '/**/*{_truvari_merged.vcf*,.intra-merge*.vcf*,.intra-sample-merged*.vcf*,.breakpoint-refined*.vcf*}')
                    .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                    .map { f ->
                        def sample_id = extract_sample_id_from_vcf(f)
                        def collapsed_vcf_f = [file("${f.parent}/${sample_id}_truvari_collapsed.vcf.gz"), file("${f.parent}/${sample_id}_truvari_collapsed.vcf")].find { it.exists() } ?: []
                        build_feature_inputs(sample_id, f, collapsed_vcf_f)
                    }
                    .ifEmpty { error "feature_extraction workflow (truvari): no merged/refined VCF files found in '${params.merged_vcf_dir}'." }
                    .set { feature_inputs_ch }
                FEATURE_EXTRACTION(feature_inputs_ch)
            } else {
                // SURVIVOR branch: read caller provenance directly from INFO/SUPP_VEC without collapsed VCFs
                Channel.fromPath(params.merged_vcf_dir + '/**/*{_survivor_union.vcf*,.intra-merge*.vcf*,.intra-sample-merged*.vcf*,.breakpoint-refined*.vcf*}')
                    .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                    .map { f ->
                        def sample_id = extract_sample_id_from_vcf(f)
                        build_feature_inputs(sample_id, f, [])
                    }
                    .ifEmpty { error "feature_extraction workflow (survivor): no merged/refined VCF files found in '${params.merged_vcf_dir}'." }
                    .set { feature_inputs_ch }
                FEATURE_EXTRACTION(feature_inputs_ch)
            }
            break

        case['cohort_db']:
            // Standalone Stage 11: Cohort-Level Feature Database Construction
            def db_feats = Channel.fromPath("${params.features_dir}/**/*_features.tsv")
                .ifEmpty { error "cohort_db workflow: no *_features.tsv files found under '${params.features_dir}'." }
                .collect()
            def db_cohort_ch = Channel.of([params.get('run_name', 'full_cohort'), file(params.cohort_vcf, checkIfExists: true)])
            def db_fasta     = WorkflowUtils.resolveParam(params, 'ref') ? file(WorkflowUtils.resolveParam(params, 'ref')) : []
            def db_bed       = WorkflowUtils.resolveParam(params, 'probes_bed') ? file(WorkflowUtils.resolveParam(params, 'probes_bed')) : []
            BUILD_COHORT_FEATURE_DATABASE(db_cohort_ch, db_feats, db_fasta, db_bed)
            break

        case['train']:
            // Standalone Stage 12: CatBoost training (when --vcf_dir supplied for full continuous parity) or legacy XGBoost
            def train_feats = Channel.fromPath(params.features_dir + '/**/*_features.tsv')
                .ifEmpty { error "train workflow: no *_features.tsv files found under '${params.features_dir}'." }
                .collect()
            if (is_param_set('vcf_dir') && !params.get('ml_engine', 'catboost').toString().equalsIgnoreCase('xgboost')) {
                def train_vcfs = Channel.fromPath("${params.vcf_dir}/*.vcf*")
                    .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                    .collect()
                PHASE4_CATBOOST(train_feats, train_vcfs)
            } else {
                def ch_truth  = Channel.value(file(params.truth_labels))
                def ch_probes = Channel.value(params.get('probes_bed', false) ? file(params.probes_bed) : [])
                RUN_TRAIN(train_feats, ch_truth, ch_probes)
            }
            break

        case['predict']:
            // Standalone Stage 13: CatBoost in silico Validation & Diagnostic Inference
            def pred_feats = Channel.fromPath("${params.features_dir}/**/*_features.tsv")
                .ifEmpty { error "predict workflow: no *_features.tsv files found under '${params.features_dir}'." }
                .collect()
            def pred_vcfs = Channel.fromPath("${params.vcf_dir}/*.vcf*")
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                .ifEmpty { error "predict workflow: no VCF files found under '${params.vcf_dir}'." }
                .collect()
            PHASE4_CATBOOST(pred_feats, pred_vcfs)
            break

        case['ablation']:
            // Native Nextflow 8-Arm Linear vs. Pangenome CatBoost Feature Ablation
            def abl_name   = Channel.value((params.get('ablation_cohort_name', 'Cohort') ?: 'Cohort').toString())
            def abl_pg_f   = Channel.fromPath("${params.ablation_pangenome_features_dir}/**/*_features.tsv")
                .ifEmpty { error "ablation workflow: no *_features.tsv files found under '${params.ablation_pangenome_features_dir}'." }
                .collect()
            def abl_lin_f  = is_param_set('ablation_linear_features_dir')
                ? Channel.fromPath("${params.ablation_linear_features_dir}/**/*_features.tsv")
                    .ifEmpty { error "ablation workflow: no *_features.tsv files found under '${params.ablation_linear_features_dir}'." }
                    .collect()
                : Channel.value([])
            def abl_truth  = Channel.value(file(params.ablation_truth_bed))
            def abl_probes_p = WorkflowUtils.resolveParam(params, 'probes_bed')
            def abl_probes = Channel.value(abl_probes_p ? file(abl_probes_p) : [])
            def abl_map    = Channel.value((is_param_set('map_file') && file(params.map_file).exists()) ? file(params.map_file) : [])
            def abl_fam    = Channel.value((is_param_set('ablation_family_map') && file(params.ablation_family_map).exists()) ? file(params.ablation_family_map) : [])
            def abl_zs     = Channel.value((is_param_set('ablation_zero_shot_model') && file(params.ablation_zero_shot_model).exists()) ? file(params.ablation_zero_shot_model) : [])
            CATBOOST_ABLATION(abl_name, abl_pg_f, abl_lin_f, abl_truth, abl_probes, abl_map, abl_fam, abl_zs)
            break

        // =========================================================================
        // PART 1, PHASE 5 (Stages 14-15): Quality & Performance Benchmarking
        // =========================================================================
        case['evaluate']:  // Standalone Stage 15: Probe-level truthset evaluation for a single caller VCF directory
            Channel.fromPath(params.vcf_dir + '/*.vcf*')
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                .ifEmpty { error "evaluate workflow: no VCF files found in '${params.vcf_dir}'." }
                .set { ch_vcfs }
            RUN_EVALUATE(ch_vcfs, file(params.truth_bed), file(params.probes_bed), params.caller.toUpperCase())
            break

        // =========================================================================
        // PART 2, PHASES 6-8 (Stages 16-20): Clinical Utility (IAF, ACMG, Vis)
        // =========================================================================
        case['iaf']:
            // Standalone Stage 16: Internal Allele Frequency Filtering on an existing cohort VCF
            def iaf_run = params.get('run_name', 'full_cohort')
            def iaf_in  = is_param_set('cohort_vcf')
                ? Channel.of([iaf_run, file(params.cohort_vcf, checkIfExists: true)])
                : Channel.fromPath("${params.vcf_dir}/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.first().map { f -> [iaf_run, f] }
            PHASE6_IAF_FILTER(iaf_in)
            break

        case['annotate']:
            // Standalone Stages 16-18: Smart double-merge guard!
            // If --cohort_vcf is supplied (or --skip_cohort_merge true), runs Stage 16->17->18 directly
            // without re-running Stage 9 cohort merge; otherwise merges per-sample VCFs first.
            def ann_name = params.get('run_name', 'full_cohort')
            if (is_param_set('cohort_vcf') || params.get('skip_cohort_merge', false)) {
                def ch_coh = is_param_set('cohort_vcf')
                    ? Channel.of([ann_name, file(params.cohort_vcf, checkIfExists: true)])
                    : Channel.fromPath("${params.vcf_dir}/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.first().map { f -> [ann_name, f] }
                def vcf_for_stage17 = ch_coh
                def rare_data_ch    = Channel.empty()
                boolean has_rare    = !params.get('skip_af_filtering', false)
                if (has_rare) {
                    PHASE6_IAF_FILTER(ch_coh)
                    vcf_for_stage17 = PHASE6_IAF_FILTER.out.rare_vcf
                    rare_data_ch    = PHASE6_IAF_FILTER.out.rare_data
                }
                PHASE7_ANNOTATE_AND_SCORE(vcf_for_stage17, rare_data_ch, Channel.empty(), has_rare, params.get('quarantine_outlier_samples', false))
            } else {
                def ann_vcfs = Channel.fromPath("${params.vcf_dir}/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
                def ann_db   = params.get('annotsv_db', false) ? Channel.value(file(params.annotsv_db)) : (DOWNLOAD_ANNOTSV_DB() ? DOWNLOAD_ANNOTSV_DB.out.db_dir.first() : Channel.empty())
                RUN_CONSENSUS_ANNOTATION(ann_name, ann_vcfs, ann_db, file(params.probes_bed ?: params.probes ?: params.target_bed))
            }
            break

        case['classifycnv']:
            // Standalone Stage 18: Independent ClassifyCNV ACMG/ClinGen Scoring
            def cls_run = params.get('run_name', 'full_cohort')
            def cls_in  = is_param_set('cohort_vcf')
                ? Channel.of([cls_run, file(params.cohort_vcf, checkIfExists: true)])
                : Channel.fromPath("${params.vcf_dir}/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> [extract_sample_id_from_vcf(f), f] }
            runClassifyCNV(cls_in)
            break

        case['functional_scoring']:
            // Standalone Stage 18b: Frequency-agnostic biological constraint scoring (Collins pHaplo/pTriplo, DDG2P, StrVCTVRE)
            def fs_run = params.get('run_name', 'full_cohort')
            if (is_param_set('annotated_tsv')) {
                SCORE_ANNOTSV_FUNCTIONAL(Channel.of([fs_run, file(params.annotated_tsv, checkIfExists: true)]))
            } else {
                def fs_vcfs = is_param_set('cohort_vcf')
                    ? Channel.of([fs_run, file(params.cohort_vcf, checkIfExists: true)])
                    : Channel.fromPath("${params.vcf_dir}/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> [extract_sample_id_from_vcf(f), f] }
                FUNCTIONAL_ANNOTATION_SCORING(fs_vcfs)
            }
            break

        case['phen2gene']:
            // Standalone Stage 18c: Per-proband HPO clinical prioritisation via Phen2Gene
            PHEN2GENE_COHORT_PRIORITIZATION(
                Channel.value(file(params.hpo_manifest, checkIfExists: true)),
                Channel.of([params.get('run_name', 'full_cohort'), file(params.annotated_tsv, checkIfExists: true)])
            )
            break

        case ['seenv', 'igv', 'visualize']:
            // Standalone Phase 8 (Stage 19 SeeNV, Stage 20 IGV, or both via --workflow visualize)
            def vis_mode = params.workflow ?: workflow_mode
            def vis_bams = Channel.fromPath(params.samplesheet_bams).splitCsv(header: true, sep: '\t')
                .map { row ->
                    def sid   = "${row.SampleID}".replaceAll(/\.md$/, '')
                    def bai_p = WorkflowUtils.resolveIndexPath("${row.BAM}", row.BAI ?: null)
                    [ sid, file("${row.BAM}"), file(bai_p) ]
                }
            def ref_fa_v  = file(WorkflowUtils.resolveParam(params, 'ref'))
            def ref_fai_v = file(WorkflowUtils.resolveParam(params, 'fai'))
            boolean is_cohort_input = is_param_set('cohort_vcf')
            def ch_vis_in = is_cohort_input
                ? Channel.of([params.get('run_name', 'full_cohort'), file(params.cohort_vcf, checkIfExists: true)])
                : Channel.fromPath("${params.vcf_dir}/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> [extract_sample_id_from_vcf(f), f] }
            PHASE8_VISUALISE(
                vis_bams,
                ch_vis_in,
                ch_vis_in,
                Channel.empty(),
                ref_fa_v,
                ref_fai_v,
                is_cohort_input,
                !is_cohort_input,
                false,
                (vis_mode in ['seenv', 'visualize']),
                (vis_mode in ['igv', 'visualize'])
            )
            break

        // =========================================================================
        // END-TO-END MODES (All 20 Stages Orchestrated Automatically)
        // =========================================================================
        case['full']:
        case['local']:
        case['diagnostic']:
        case['full_with_dragen']:
            RUN_BENCHMARK_PIPELINE()
            break

        default:
            exit 1, """
Error: Invalid or missing `--workflow` mode ('${params.workflow ?: workflow_mode}').

Run end-to-end:
    --workflow local | --workflow diagnostic | --workflow full | --workflow full_with_dragen

Or run any single stage (Part 1 Stages 1-15 | Part 2 Stages 16-20):
    Phase 1 (Stages  1-3) : --workflow pangenome_realign | --workflow cram_to_bam | --workflow bam_to_cram | --workflow qc | --workflow mosdepth_consensus
    Phase 2 (Stages  4-6) : --workflow canoes | --workflow xhmm | --workflow clamms | --workflow dragen | --workflow cnvkit | --workflow gcnv | --workflow exomedepth | --workflow svaba | --workflow filter | --workflow normalise
    Phase 3 (Stages  7-9) : --workflow merge | --workflow survivor | --workflow truvari | --workflow survivor_with_features | --workflow truvari_with_features | --workflow refine | --workflow cohort_merge
    Phase 4 (Stages 10-13): --workflow feature_extraction | --workflow cohort_db | --workflow train | --workflow predict | --workflow ablation
    Phase 5 (Stages 14-15): --workflow evaluate
    Phase 6 (Stage  16)   : --workflow iaf
    Phase 7 (Stages 17-18): --workflow annotate | --workflow classifycnv
    Phase 8 (Stages 19-20): --workflow seenv | --workflow igv | --workflow visualize

Tip: Run `nextflow run main.nf --help` or `nextflow run main.nf -profile test,docker` to get started!
""".stripIndent()
            break
    }
}

// -------------------------------------------------------------------------------------
// 7. COMPLETION & FAILURE HOOKS (Telemetry Aggregation + Automated Root-Cause Diagnosis)
// -------------------------------------------------------------------------------------
// Post-run summary banner + opt-in denet process telemetry aggregation and resource tuning
workflow.onComplete {
    // Emit run metadata, container/FIPS mode, and next-step summary or resume command
    def statusBanner = workflow.success ? "COMPLETED SUCCESSFULLY" : "COMPLETED WITH ERRORS (exit=${workflow.exitStatus})"
    def nextLines = workflow.success
        ? "  Next Step       : python3 ${projectDir}/bin/summarize_results.py --results-dir ${params.outdir}"
        : "  Debug Command   : bash ${projectDir}/debug_last_failed.sh -w ${workflow.workDir}" + System.lineSeparator() + "  Resume Command  : ${workflow.commandLine} -resume"
    log.info """
===============================================================================
CNV-Caller-Combiner Run Summary — ${statusBanner}
===============================================================================
  Workflow Mode   : ${params.workflow}
  Profile(s)      : ${workflow.profile}
  Container Engine: ${workflow.containerEngine ?: 'none'} (FIPS strategy: ${params.get('fips_strategy', 'auto')})
  Duration        : ${workflow.duration}
  Output Dir      : ${params.outdir}
  Pipeline Info   : ${params.outdir}/pipeline_info/
  Work Dir        : ${workflow.workDir}
${nextLines}
===============================================================================
""".stripIndent()

    if (params.get('enable_denet_telemetry', false) && params.outdir) {  // Aggregate per-task denet telemetry traces and synthesise right-sized SLURM resource recommendations
        def rawDir    = new File("${params.outdir}/telemetry/denet/raw")
        def outDir    = new File("${params.outdir}/telemetry/denet")
        def aggScript = new File("${projectDir}/bin/aggregate_denet_telemetry.py")
        if (rawDir.exists() && aggScript.exists()) {
            // Step 1: Roll up raw per-process JSONL telemetry into cohort summary TSV
            try {
                def proc = ['python3', aggScript.absolutePath, '--input-dir', rawDir.absolutePath, '--outdir', outDir.absolutePath].execute()
                def outBuf = new StringBuilder(); def errBuf = new StringBuilder()
                proc.consumeProcessOutput(outBuf, errBuf)
                proc.waitFor()
                if (proc.exitValue() == 0) log.info "[denet] Telemetry aggregation complete -> ${outDir}/denet_cohort_telemetry_summary.tsv"
                else                       log.warn "[denet] Telemetry aggregation exited ${proc.exitValue()}: ${errBuf}"
            } catch (Exception e) { log.warn "[denet] Failed to aggregate telemetry traces: ${e.message}" }
        }
        // Step 2: Combine denet peak RSS/CPU with latest Nextflow execution trace for resource tuning
        def optScript = new File("${projectDir}/bin/optimise_resources_from_denet.py")
        if (optScript.exists() && (params.get('denet_auto_optimise', false) || rawDir.exists())) {
            try {
                def cmd = ['python3', optScript.absolutePath, '--outdir', outDir.absolutePath]
                if (rawDir.exists()) cmd.addAll(['--denet-dir', rawDir.absolutePath])
                def pinfoDir = new File("${params.outdir}/pipeline_info")
                if (pinfoDir.exists()) {
                    def traces = pinfoDir.listFiles()?.findAll { it.name.endsWith('_trace.txt') }?.sort { it.lastModified() }
                    if (traces) cmd.addAll(['--trace', traces[-1].absolutePath])
                }
                def oproc = cmd.execute()
                def oOut = new StringBuilder(); def oErr = new StringBuilder()
                oproc.consumeProcessOutput(oOut, oErr)
                oproc.waitFor()
                if (oproc.exitValue() == 0) log.info "[denet] Resource optimisation written -> ${outDir}/resources.recommended.config"
                else                        log.warn "[denet] Resource optimiser exited ${oproc.exitValue()}: ${oErr}"
            } catch (Exception e) { log.warn "[denet] Failed to generate resource optimisation recommendations: ${e.message}" }
        }
    }
}

// Failure hook: emit actionable diagnostics and invoke automated root-cause failure classifier
workflow.onError {
    log.error """
===============================================================================
CNV-Caller-Combiner Execution Failed
===============================================================================
  Error Message   : ${workflow.errorMessage ?: 'See .nextflow.log for task stderr'}
  Work Directory  : ${workflow.workDir}
  Auto-Diagnose   : python3 ${projectDir}/bin/diagnose_failure.py --outdir ${params.outdir} -w ${workflow.workDir}
  Inspect Failure : bash ${projectDir}/debug_last_failed.sh -w ${workflow.workDir}
  Live Status     : python3 ${projectDir}/bin/monitor_run.py --outdir ${params.outdir}
  Debug Re-Run    : ${workflow.commandLine} -profile debug -resume
===============================================================================
""".stripIndent()

    def diagScript = new File("${projectDir}/bin/diagnose_failure.py")  // Execute automated failure classifier against failed workdir stderr/exit logs if available
    if (diagScript.exists() && params.outdir) {
        try {
            def proc = ['python3', diagScript.absolutePath, '--outdir', params.outdir.toString(), '--work-dir', workflow.workDir.toString(), '--report-dir', "${params.outdir}/pipeline_info"].execute()
            def outBuf = new StringBuilder(); def errBuf = new StringBuilder()
            proc.consumeProcessOutput(outBuf, errBuf)
            proc.waitFor()
            if (outBuf.toString().trim()) log.error "\n" + outBuf.toString().trim()
        } catch (Exception e) { log.warn "[diagnose] Could not run automated failure classifier: ${e.message}" }
    }
}
