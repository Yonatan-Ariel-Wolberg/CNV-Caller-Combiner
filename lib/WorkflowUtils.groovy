/**
 * =================================================================================================
 * LIBRARY: lib/WorkflowUtils.groovy
 * =================================================================================================
 * Purpose:
 *   Centralises shared parameter harmonisation, caller activation rules, BAM/CRAM index resolution,
 *   canonical 2-Part / 8-Phase / 20-Stage workflow metadata, beginner-friendly error messages, and
 *   CLI help formatting.
 *
 *   Nextflow automatically loads all Groovy classes placed in `lib/` across `main.nf` and every
 *   file in `subworkflows/` — no extra `import` boilerplate required.
 *
 * Audience:
 *   - Novice / clinical users : receive clearer error messages, automatic parameter alias mapping
 *     (`--target_bed` / `--probes` / `--targets`, `--ref` / `--fasta`), and a clean `--help` guide.
 *   - Beginner / senior devs  : single place to add a new caller, parameter alias, or stage entry.
 * =================================================================================================
 */
class WorkflowUtils {

    /**
     * Authoritative 2-Part, 8-Phase, 20-Stage pipeline architecture map.
     * Single source of truth for CLI banners, validation hints, and developer documentation.
     */
    static final List<Map> CANONICAL_STAGES = [
        // Part 1: Analytical Validity (Phases 1-5, Stages 1-15)
        [part: 1, phase: 1, stage:  1, name: 'Pangenome surjection & GRCh38 BAM conversion',          standalone: 'pangenome_realign / cram_to_bam', subworkflow: 'subworkflows/phase1_preprocessing.nf'],
        [part: 1, phase: 1, stage:  2, name: 'Cohort QC (Soft Penalisation / Enabled / Disabled)',    standalone: 'qc',                              subworkflow: 'subworkflows/phase1_preprocessing.nf'],
        [part: 1, phase: 1, stage:  3, name: 'Target BED (Soft Penalisation / Control / Mosdepth)',   standalone: 'mosdepth_consensus',              subworkflow: 'subworkflows/phase1_preprocessing.nf'],
        [part: 1, phase: 2, stage:  4, name: 'CNV Calling (6 local + DRAGEN) & SV Calling (SvABA)',   standalone: 'canoes / clamms / cnvkit / exomedepth / gcnv / xhmm / dragen / svaba', subworkflow: 'subworkflows/phase2_calling.nf'],
        [part: 1, phase: 2, stage:  5, name: 'Caller-Specific Quality Score Filtering',                standalone: 'filter',                          subworkflow: 'subworkflows/phase2_calling.nf'],
        [part: 1, phase: 2, stage:  6, name: 'Caller-Specific Quality Score Normalisation (L-W)',     standalone: 'normalise',                       subworkflow: 'subworkflows/phase2_calling.nf'],
        [part: 1, phase: 3, stage:  7, name: 'Intra-Sample, Inter-Tool CNV Merging (Truvari/SURVIVOR)', standalone: 'merge / truvari / survivor',    subworkflow: 'subworkflows/phase3_merging.nf'],
        [part: 1, phase: 3, stage:  8, name: 'Breakpoint Refinement (Local CNV+SV / Cloud CNV+SV)',   standalone: 'refine',                          subworkflow: 'subworkflows/phase3_merging.nf'],
        [part: 1, phase: 3, stage:  9, name: 'Inter-Sample Cohort CNV Merging (Truvari/SURVIVOR)',    standalone: 'cohort_merge',                    subworkflow: 'subworkflows/phase3_merging.nf'],
        [part: 1, phase: 4, stage: 10, name: 'Feature Extraction (biophysical + coverage + votes)',   standalone: 'feature_extraction',              subworkflow: 'subworkflows/phase4_ml.nf'],
        [part: 1, phase: 4, stage: 11, name: 'Cohort-Level Feature Database Construction',            standalone: 'cohort_db',                       subworkflow: 'subworkflows/phase4_ml.nf'],
        [part: 1, phase: 4, stage: 12, name: 'CatBoost Classifier Training',                          standalone: 'train',                           subworkflow: 'subworkflows/phase4_ml.nf'],
        [part: 1, phase: 4, stage: 13, name: 'CatBoost in silico Validation & Inference',             standalone: 'predict',                         subworkflow: 'subworkflows/phase4_ml.nf'],
        [part: 1, phase: 5, stage: 14, name: 'Quality Metric Extraction, Calculation & Plotting',     standalone: 'evaluate',                        subworkflow: 'subworkflows/phase5_evaluation.nf'],
        [part: 1, phase: 5, stage: 15, name: 'Performance Metric Calculation & Plotting (truthset)',  standalone: 'evaluate',                        subworkflow: 'subworkflows/phase5_evaluation.nf'],
        // Part 2: Clinical Utility (Phases 6-8, Stages 16-20)
        [part: 2, phase: 6, stage: 16, name: 'Internal Allele Frequency (IAF) Filtering',             standalone: 'iaf',                             subworkflow: 'subworkflows/phase6_to_8_clinical.nf'],
        [part: 2, phase: 7, stage: 17, name: 'Variant Annotation & ACMG Scoring (AnnotSV)',           standalone: 'annotate',                        subworkflow: 'subworkflows/phase6_to_8_clinical.nf'],
        [part: 2, phase: 7, stage: 18, name: 'Independent ACMG Scoring (ClassifyCNV)',                standalone: 'classifycnv',                     subworkflow: 'subworkflows/phase6_to_8_clinical.nf'],
        [part: 2, phase: 8, stage: 19, name: 'Static Visualisation (SeeNV Infographics)',             standalone: 'seenv / visualize',               subworkflow: 'subworkflows/phase6_to_8_clinical.nf'],
        [part: 2, phase: 8, stage: 20, name: 'Interactive Visualisation (Offline IGV HTML Reports)',  standalone: 'igv / visualize',                 subworkflow: 'subworkflows/phase6_to_8_clinical.nf'],
    ]

    static final List<String> CALLER_DIR_PARAMS = [
        'canoes_dir', 'clamms_dir', 'xhmm_dir', 'cnvkit_dir',
        'gcnv_dir', 'dragen_dir', 'exomedepth_dir'
    ]

    static final List<String> VALID_NORMALISE_CALLERS = [
        'CANOES', 'CLAMMS', 'XHMM', 'GATK', 'CNVKIT', 'DRAGEN', 'EXOMEDEPTH'
    ]

    /**
     * Resolve beginner-friendly and legacy parameter aliases without mutating Nextflow 25+
     * immutable `ParamsMap` entries (which otherwise emit "defined multiple times" warnings).
     *   - Reference FASTA : --ref | --fasta | --reference_fasta (+ auto-derived .fai & .dict)
     *   - Target BED      : --probes_bed | --probes | --targets | --target_bed | --exome_targets
     *   - Samplesheet     : --samplesheet | --samplesheet_bams
     */
    static def resolveParam(Map params, String paramName) {
        def direct = params.get(paramName, null)
        if (direct != null && (!(direct instanceof CharSequence) || direct.toString().trim().length() > 0)) {
            return direct
        }
        switch (paramName) {
            case 'samplesheet_bams':
                return params.get('samplesheet', null)
            case 'ref':
            case 'fasta':
            case 'reference_fasta':
                return params.get('ref', null) ?: params.get('fasta', null) ?: params.get('reference_fasta', null)
            case 'fai':
                def resolvedRef = resolveParam(params, 'ref')
                return resolvedRef ? "${resolvedRef}.fai" : null
            case 'dict':
                def resolvedRef = resolveParam(params, 'ref')
                if (!resolvedRef) return null
                def refStr = resolvedRef.toString()
                def derivedDict = refStr.replaceFirst(/\.(fa|fasta|fna)$/, '.dict')
                return (derivedDict != refStr) ? derivedDict : "${refStr}.dict"
            case 'probes_bed':
            case 'probes':
            case 'targets':
            case 'target_bed':
            case 'exome_targets':
                return params.get('probes_bed', null)
                    ?: params.get('probes', null)
                    ?: params.get('targets', null)
                    ?: params.get('target_bed', null)
                    ?: params.get('exome_targets', null)
            default:
                return null
        }
    }

    /**
     * Read-only parameter alias harmonisation check (Nextflow 25+ ParamsMap ignores post-init
     * mutations on keys already declared in nextflow.config; callers use resolveParam() directly).
     */
    static void harmoniseParams(Map params) {
        // Intentionally non-mutating to prevent Nextflow 25+ "defined multiple times" warnings.
        // All aliases (--ref/--fasta, --fai, --dict, --probes/--probes_bed/--targets, --samplesheet)
        // are resolved lazily via WorkflowUtils.resolveParam(params, key).
    }

    static boolean isParamSet(Map params, String paramName) {
        def value = resolveParam(params, paramName)
        if (value == null) return false
        if (value instanceof CharSequence) return value.toString().trim().length() > 0
        return true
    }

    /**
     * Determine whether a specific CNV caller should execute for the active workflow mode.
     * Priority order:
     *   1. Explicit `--skip_<caller>` flag (always wins)
     *   2. Explicit `--callers canoes,cnvkit,...` comma-separated allowlist
     *   3. Explicit `--run_<caller> true|false` override
     *   4. Workflow defaults (`local`/`diagnostic` -> 6 local callers; `full`/`full_with_dragen` -> +DRAGEN)
     */
    static boolean isCallerEnabled(Map params, String callerName, String workflowName) {
        def caller  = callerName.toString().toLowerCase().trim()
        def wf      = workflowName ? workflowName.toString().trim() : ''
        def skipKey = "skip_${caller}".toString()
        def runKey  = "run_${caller}".toString()

        if (params.get(skipKey, false) || (caller == 'gatk' && (
            params.get('skip_gcnv', false) ||
            params.get('skip_gatk_gcnv', false) ||
            params.get('skip_gcnv_training', false)
        ))) {
            return false
        }

        if (params.get('callers', false)) {
            def requested = params.callers.toString().toLowerCase().tokenize(',').collect { it.trim() }
            if (requested.contains('all')) return true
            if (requested.contains('local')) return caller != 'dragen'
            if (caller == 'gatk' && (requested.contains('gatk') || requested.contains('gcnv') || requested.contains('gatk_gcnv') || requested.contains('gatk-gcnv'))) {
                return true
            }
            return requested.contains(caller)
        }

        if (params.containsKey(runKey)) {
            return params[runKey].toString().toBoolean()
        }
        if (caller == 'gatk' && (params.containsKey('run_gcnv') || params.containsKey('run_gatk_gcnv'))) {
            return (params.get('run_gcnv', false) || params.get('run_gatk_gcnv', false)).toString().toBoolean()
        }

        if (caller == 'dragen') {
            return wf == 'full_with_dragen' || (wf == 'full' && params.get('cramFilePairsUploadPath', false))
        }
        if (wf == 'local' || wf == 'diagnostic') {
            return caller != 'dragen'
        }
        if (wf in ['full', 'full_with_dragen']) {
            return true
        }
        return false
    }

    /**
     * Resolve BAM (.bai) or CRAM (.crai) index path cleanly, supporting both `sample.bam.bai`
     * and `sample.bai` conventions without duplicating regex logic across subworkflows.
     */
    static String resolveIndexPath(String alnPath, String explicitIdx = null) {
        if (explicitIdx && explicitIdx.trim()) {
            return explicitIdx.trim()
        }
        def lower = alnPath.toLowerCase()
        if (lower.endsWith('.cram')) {
            def primary = "${alnPath}.crai"
            if (new File(primary).exists()) return primary
            def alt = alnPath.replaceAll(/(?i)\.cram$/, '.crai')
            return new File(alt).exists() ? alt : primary
        }
        def primary = "${alnPath}.bai"
        if (new File(primary).exists()) return primary
        def alt = alnPath.replaceAll(/(?i)\.bam$/, '.bai')
        return new File(alt).exists() ? alt : primary
    }

    /**
     * Clean, concise, 20-stage CLI help banner designed for both novices and HPC specialists.
     */
    static String formatHelpBanner() {
        return """
===============================================================================
CNV-Caller-Combiner: Multi-Caller Exome CNV Discovery, ML & Clinical Pipeline
  Architecture: 2 Parts | 8 Phases | 20 Stages (End-to-End OR Stage-by-Stage)
===============================================================================

Quickstart (Choose Your Entry Point):
    # 1. Self-contained 10-second verification test (no external data needed!)
    nextflow run main.nf -profile test,docker         # or: -profile test,apptainer

    # 2. Guided interactive launcher (recommended for first-time users)
    ./launch.sh

    # 3. Full local end-to-end run on HPC SLURM + Apptainer
    nextflow run main.nf -profile slurm,apptainer,medium,balanced \\
        -params-file templates/params-portable.json --workflow local -resume

    # 4. Clinical diagnostic inference using frozen GATK-gCNV & CatBoost models
    nextflow run main.nf -profile slurm,apptainer,medium,balanced \\
        --workflow diagnostic --catboost_pretrained_model model.cbm \\
        --samplesheet_bams cohort.tsv --ref GRCh38.fa --probes targets.bed

Composable Profiles (-profile, comma-separated):
    Infrastructure : standard (local) | slurm | pbs | sge | wits | awsbatch | google_batch | azurebatch
    Containers     : apptainer (default) | singularity | docker | podman
    FIPS & I/O     : fips_auto (default) | fips_env | fips_bind | fips_off | strict | scratch | low_disk
    Cohort Scale   : test | small | medium | large | biobank
    Quality Filter : balanced (default) | high_precision | max_sensitivity

The 20-Stage Architecture (--workflow <mode>):
  End-to-End Modes : local (6 local callers) | diagnostic (pre-trained ML) | full | full_with_dragen
  Part 1 — Analytical Validity (Phases 1-5, Stages 1-15):
    Phase 1 (Stages  1-3)  Pre-processing : pangenome_realign | pangenome_align_fastq | cram_to_bam | qc | mosdepth_consensus
    Phase 2 (Stages  4-6)  Calling & Norm : canoes | clamms | cnvkit | exomedepth | gcnv | xhmm | dragen | svaba | filter | normalise
    Phase 3 (Stages  7-9)  Merging & Ref. : merge | truvari | survivor | refine | cohort_merge
    Phase 4 (Stages 10-13) ML & Triage    : feature_extraction | cohort_db | train | predict | ablation
    Phase 5 (Stages 14-15) Benchmarking   : evaluate
  Part 2 — Clinical Utility (Phases 6-8, Stages 16-20):
    Phase 6 (Stage  16)    Rare Filtering : iaf
    Phase 7 (Stages 17-18) ACMG Scoring   : annotate (AnnotSV+ClassifyCNV) | classifycnv
    Phase 8 (Stages 19-20) Visualisation  : seenv | igv | visualize (SeeNV + IGV)

Key Options (full schema in nextflow_schema.json):
    --samplesheet_bams <tsv>          Tab-separated SampleID\\tBAM (alias: --samplesheet; auto-detects CRAM)
    --ref <fasta>                     Reference FASTA (.fai and .dict auto-derived; alias: --fasta)
    --probes <bed>                    Exome capture target BED (aliases: --probes_bed, --targets, --target_bed)
    --outdir <dir>                    Output directory [default: ./results]
    --callers <list>                  Subset of callers (e.g. canoes,cnvkit,exomedepth,gcnv) or --skip_<caller>
    --prebuilt_caller_vcfs <dir>      Reuse existing Stage 4 raw caller VCFs (out_CANOES..out_XHMM) & run Stages 5-20
    --merger <truvari|survivor>       Consensus SV merger [default: truvari]
    --ml_pathway <catboost|iaf|B|A>   Pathway CatBoost (ML -> IAF, default) or Pathway IAF (IAF -> ML)
    --catboost_pretrained_model <cbm> Pre-trained CatBoost model for zero-truth diagnostic inference
    --run_seenv / --run_igv           Enable Stage 19 SeeNV PNGs / Stage 20 offline IGV HTML reports
    --max_cpus / --max_memory / --max_time  Per-task ceilings [default: 32 / 120.GB / 72.h]
    --help                            Print this help message

Guides & Troubleshooting:
    Novice Guide      : BEGINNER_GUIDE.md
    20-Stage Map      : docs/ARCHITECTURE_20_STAGES.md
    Developer Guide   : docs/DEVELOPER_GUIDE.md
    Live Monitor      : python3 bin/monitor_run.py --outdir <outdir>
    Debug Last Error  : ./debug_last_failed.sh
    Clinical Summary  : python3 bin/summarize_results.py -r <outdir>
""".stripIndent()
    }
}
