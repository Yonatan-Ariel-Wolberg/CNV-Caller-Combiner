#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SHARED HELPER MODULE: modules/common/vcf_helpers.nf
 * =================================================================================================
 * Purpose:
 *   Single source of truth for VCF sample-ID extraction, canonical single-file-per-sample/cohort
 *   deduplication (preventing multi-stage glob contamination across continuous and staged modes),
 *   unambiguous caller provenance inference, deterministic per-sample caller grouping (preserving
 *   -resume cache stability), feature-extraction input assembly, merger mode resolution, and
 *   chromosome/autosome discovery.
 *
 *   Imported by both main.nf and modules/workflows/workflows.nf so standalone subworkflows
 *   and end-to-end pipelines share identical, tested contracts.
 * =================================================================================================
 */

/**
 * Resolve the configured intra-sample SV merger engine ('truvari' or 'survivor'),
 * honouring `--merger_mode` before legacy `--merger` and defaulting to `fallback`.
 */
def resolve_merger_mode(String fallback = 'truvari') {
    def raw = params.get('merger_mode', null) ?: params.get('merger', null) ?: fallback
    return raw.toString().trim().toLowerCase()
}

/**
 * Canonical sample ID sanitizer: strips alignment/index extensions (.bam/.cram/.bai/.crai)
 * and intermediate pipeline suffixes (.pangenome/.target_padded/.svaba_target/.md) uniformly (D19).
 */
def sanitize_sample_id(def raw_id) {
    if (raw_id == null) return ''
    def s = raw_id.toString().trim()
    s = s.replaceAll(/(?i)\.(bam\.bai|cram\.crai|bam|cram|bai|crai)$/, '')
    s = s.replaceAll(/(?i)(\.(pangenome|target_padded|svaba_target|md))+$/, '')
    return s
}

/**
 * Extract the canonical bare SampleID from any pipeline VCF filename across Stages 4-18,
 * preserving legitimate interior dots and hyphens (e.g. 'DDD.001', 'HG002-1').
 */
def extract_sample_id_from_vcf(f) {
    // Extract canonical bare SampleID across all pipeline VCF naming stages:
    //   - Stage 3 raw:        <sid>.raw.<caller>.cnv.vcf.gz, <sid>_<CALLER>_output.vcf
    //   - Stage 4 filtered:   <sid>.quality-filtered.raw.<caller>.cnv.vcf.gz, <sid>.<caller>.qs-filtered.cnv.vcf.gz
    //   - Stage 5 normalised: <sid>.quality-normalised.quality-filtered.raw.<caller>.cnv.vcf.gz
    //   - Stage 6 merged:     <sid>.intra-sample-merged(.quality-normalised...).cnv.vcf.gz, <sid>_truvari_merged.vcf.gz
    //   - Stage 7 refined:    <sid>.breakpoint-refined.intra-sample-merged...cnv.vcf.gz
    //   - SV VCFs:            <sid>.raw.svaba.sv.vcf.gz, <sid>.raw.dragen.sv.vcf.gz
    // Preserves interior dots and hyphens in SampleIDs (e.g. 'DDD.001', 'HG002-1').
    def name = (f instanceof CharSequence) ? new File(f.toString()).name : f.name
    return name
        .replaceAll(/(?i)\.(vcf(\.gz)?|tbi|csi)$/, '')
        .replaceAll(/(?i)\.(insilico-validated|catboost-validated|catboost-predicted|predicted|inter-sample-merged|breakpoint-refined|intra-sample-merged(-intersection)?|intra-merge|quality-normalised|quality-normalized|quality-filtered|qs-filtered|normalised|normalized|filtered|sorted|raw|annotated|genotyped_segments)(\..*|$)/, '')
        .replaceAll(/(?i)\.(canoes|clamms|xhmm|cnvkit|gatk[-_]?gcnv|gcnv|dragen|exomedepth|svaba)(\..*|$)/, '')
        .replaceAll(/(?i)_(canoes|clamms|xhmm|cnvkit|gatk[-_]?gcnv|gcnv|dragen|exomedepth|svaba|survivor|truvari|predicted|catboost_predicted|insilico_validated).*$/, '')
        .replaceAll(/(?i)\.(cnv|sv)(\..*|$)/, '')
        .replaceAll(/(?i)(\.(pangenome|target_padded|svaba_target|md))+$/, '')
}

/**
 * Unambiguously infer the canonical caller key across all 7 CNV callers from VCF filename
 * tokens first and parent `out_<CALLER>` directory names second; throws on unknown provenance.
 */
def infer_caller_from_vcf(f) {
    // Unambiguous caller inference across all 7 CNV callers (strictly NO '.CNV.' fallback!).
    // Check filename tokens across ALL callers BEFORE falling back to parent directory names so a
    // file from another caller located under an out_* tree is never misattributed.
    def fname = (f instanceof CharSequence) ? new File(f.toString()).name : f.name
    def n = fname.toUpperCase()
    def p = f.toString().toUpperCase()
    if (n =~ /(^|[._-])EXOMEDEPTH([._-]|$)/)                return 'exomedepth'
    if (n =~ /(^|[._-])(GATK[-_]?GCNV|GCNV|GATK)([._-]|$)/) return 'gatk_gcnv'
    if (n =~ /(^|[._-])CANOES([._-]|$)/)                    return 'canoes'
    if (n =~ /(^|[._-])CLAMMS([._-]|$)/)                    return 'clamms'
    if (n =~ /(^|[._-])XHMM([._-]|$)/)                      return 'xhmm'
    if (n =~ /(^|[._-])CNVKIT([._-]|$)/)                    return 'cnvkit'
    if (n =~ /(^|[._-])DRAGEN([._-]|$)/)                    return 'dragen'
    if (p.contains('/OUT_EXOMEDEPTH/'))                     return 'exomedepth'
    if (p.contains('/OUT_GCNV/'))                           return 'gatk_gcnv'
    if (p.contains('/OUT_CANOES/'))                         return 'canoes'
    if (p.contains('/OUT_CLAMMS/'))                         return 'clamms'
    if (p.contains('/OUT_XHMM/'))                           return 'xhmm'
    if (p.contains('/OUT_CNVKIT/'))                         return 'cnvkit'
    if (p.contains('/OUT_DRAGEN/'))                         return 'dragen'
    error "Could not infer caller from VCF filename: ${fname} (path: ${f.toString()})"
}

/**
 * Non-throwing wrapper around `infer_caller_from_vcf` used strictly as a deterministic
 * sort-key tie-breaker when grouping heterogeneous caller VCFs.
 */
def _safe_infer_caller_key(f) {
    try {
        return infer_caller_from_vcf(f)
    } catch (Throwable ignored) {
        return 'zzz_unknown'
    }
}

/**
 * Serialise a collection of per-caller VCF paths into a deterministically sorted
 * comma-separated `caller=path` string so Nextflow `-resume` cache hashes remain invariant.
 */
def build_tool_vcfs_str(vcfs) {
    // Deterministic sorted mapping 'caller1=/path/a.vcf.gz,caller2=/path/b.vcf.gz'
    // so Nextflow -resume cache keys never churn due to asynchronous caller arrival order.
    return vcfs
        .toList()
        .collect { vcf -> [infer_caller_from_vcf(vcf), vcf] }
        .sort { a, b -> a[0] <=> b[0] ?: a[1].name <=> b[1].name ?: a[1].toString() <=> b[1].toString() }
        .collect { caller, vcf -> "${caller}=${vcf}" }
        .join(',')
}

/**
 * Group a `[sample_id, vcf]` channel by sample ID, sort each sample's caller VCFs
 * deterministically by `(caller_key, filename, full_path)`, and enforce `params.min_callers_per_sample`.
 */
def group_caller_vcfs(vcf_ch) {
    // Group per-sample caller VCFs deterministically by (caller_token, filename) (D24)
    // and honor exact params.min_callers_per_sample threshold.
    def min_c = (params.get('min_callers_per_sample', 1) != null ? params.get('min_callers_per_sample', 1) : 1) as int
    return vcf_ch
        .groupTuple()
        .map { sample_id, vcfs ->
            def sorted_vcfs = vcfs.toList().sort { a, b ->
                _safe_infer_caller_key(a) <=> _safe_infer_caller_key(b) ?:
                a.name <=> b.name ?:
                a.toString() <=> b.toString()
            }
            [sample_id, sorted_vcfs]
        }
        .filter { sample_id, vcfs -> vcfs.size() >= min_c }
        .ifEmpty { error "No samples with >= ${min_c} caller VCF(s) were found. Check that caller VCF directories/outputs contain files with matching sample IDs." }
}

// =====================================================================================
// CANONICAL SINGLE-FILE-PER-SAMPLE / COHORT VCF SELECTORS (D01, D02, D06)
// Eliminates multi-stage glob contamination (raw + filtered + normalised + intermediates +
// legacy aliases) when staged workflows point at output directories from earlier stages.
// =====================================================================================

/**
 * Recursively collect `.vcf` and `.vcf.gz` files up to `max_depth` while pruning legacy,
 * intermediate, intersection, and reference subdirectories to prevent glob contamination.
 */
def _collect_vcf_files_recursive(File root_dir, int max_depth = 3) {
    def found = []
    if (root_dir == null || !root_dir.exists() || !root_dir.isDirectory()) return found
    def walk
    walk = { File d, int depth ->
        if (depth > max_depth) return
        def entries = d.listFiles()?.sort { it.name } ?: []
        for (File entry : entries) {
            def nm = entry.name.toLowerCase()
            if (entry.isDirectory()) {
                // Prune non-canonical artifact directories that store duplicate or auxiliary VCFs
                if (nm in ['legacy_aliases', 'raw_intermediates', 'intermediate_vcfs', 'intersection', 'nirvana_annotations', 'priors', 'reference']) {
                    continue
                }
                walk(entry, depth + 1)
            } else if (entry.isFile()) {
                if ((nm.endsWith('.vcf') || nm.endsWith('.vcf.gz')) && !nm.endsWith('.tbi') && !nm.endsWith('.csi')) {
                    found << entry
                }
            }
        }
    }
    walk(root_dir, 0)
    return found
}

/**
 * Compute a deterministic priority tuple `[stage_rank, compression_penalty, filename]` for
 * selecting the single canonical per-caller VCF matching `stage_preference` ('raw'|'filtered'|'normalised').
 */
def _caller_vcf_stage_rank(File f, String stage_preference) {
    def n = f.name.toLowerCase()
    boolean is_norm = n.contains('.quality-normalised.') || n.contains('.normalised.')
    boolean is_filt = n.contains('.quality-filtered.') || n.contains('.qs-filtered.')
    boolean is_canon_raw = n.contains('.raw.') && n.endsWith('.cnv.vcf.gz') && !is_filt && !is_norm
    boolean is_gz = n.endsWith('.vcf.gz')
    int ext_pen = is_gz ? 0 : 1

    if (stage_preference == 'normalised') {
        if (n.contains('.quality-normalised.')) return [0, ext_pen, n]
        if (n.contains('.normalised.'))         return [1, ext_pen, n]
        if (is_filt)                            return [2, ext_pen, n]
        if (is_canon_raw)                       return [3, ext_pen, n]
        return [4, ext_pen, n]
    }
    if (stage_preference == 'filtered') {
        if (is_filt && !is_norm)                return [0, ext_pen, n]
        if (is_canon_raw)                       return [1, ext_pen, n]
        if (is_norm)                            return [2, ext_pen, n]
        return [3, ext_pen, n]
    }
    // Default: 'raw' (prefer canonical un-filtered raw BGZIP VCFs, excluding filtered/normalised copies)
    if (is_canon_raw)                           return [0, ext_pen, n]
    if (!is_filt && !is_norm)                   return [1, ext_pen, n]
    if (is_filt && !is_norm)                    return [2, ext_pen, n]
    return [3, ext_pen, n]
}

/**
 * Discover and deduplicate single-caller VCFs under `dir_path`, returning exactly one
 * highest-priority Nextflow Path per sample ordered deterministically by SampleID.
 */
def select_canonical_caller_vcfs(def dir_path, String stage_preference = 'raw') {
    if (!dir_path) return []
    def root = new File(dir_path.toString())
    // Exclude GATK per-interval files, intra/inter-sample merged outputs, and annotated derivatives
    def candidates = _collect_vcf_files_recursive(root, 3).findAll { File f ->
        def n = f.name.toLowerCase()
        if (n.contains('genotyped_intervals')) return false
        if (n.contains('_truvari_') || n.contains('_survivor_')) return false
        if (n.startsWith('cohort.') || n.startsWith('cohort_')) return false
        if (n.startsWith('acmg') || n.startsWith('annotated.') || n.startsWith('frequency-filtered.')) return false
        return true
    }
    def by_sample = [:].withDefault { [] }
    candidates.each { File f ->
        def sid = extract_sample_id_from_vcf(f)
        by_sample[sid] << f
    }
    // Select the single best stage-matched VCF per sample in sorted SampleID order
    return by_sample.keySet().sort().collect { sid ->
        def best = by_sample[sid].sort { a, b ->
            def ra = _caller_vcf_stage_rank(a, stage_preference)
            def rb = _caller_vcf_stage_rank(b, stage_preference)
            (ra[0] <=> rb[0]) ?: (ra[1] <=> rb[1]) ?: (ra[2] <=> rb[2])
        }[0]
        file(best.absolutePath)
    }
}

/**
 * Discover and deduplicate intra-sample merged or breakpoint-refined VCFs under `dir_path`,
 * preferring post-Stage-8 refined outputs over Stage 7 merged files for each sample.
 */
def select_canonical_merged_vcfs(def dir_path, String merger_mode = 'truvari') {
    if (!dir_path) return []
    def root = new File(dir_path.toString())
    def is_truvari = (merger_mode ?: 'truvari').toString().toLowerCase() == 'truvari'
    // Retain only intra-sample merged/refined VCFs matching the active merger convention
    def candidates = _collect_vcf_files_recursive(root, 3).findAll { File f ->
        def n = f.name.toLowerCase()
        if (n.contains('_truvari_collapsed') || n.contains('intersection') || n.contains('genotyped_intervals')) return false
        if (n.startsWith('merged_') || n.startsWith('cohort.') || n.startsWith('cohort_')) return false
        boolean match = n.contains('.breakpoint-refined.') ||
                        n.contains('.intra-sample-merged.') ||
                        n.contains('.intra-merge.') ||
                        (is_truvari ? n.contains('_truvari_merged') : n.contains('_survivor_union'))
        return match
    }
    // Rank refined calls ahead of raw intra-sample merges and prefer BGZF-compressed .vcf.gz
    def rank_merged = { File f ->
        def n = f.name.toLowerCase()
        int ext_pen = n.endsWith('.vcf.gz') ? 0 : 1
        if (n.contains('.breakpoint-refined.'))  return [0, ext_pen, n]
        if (n.contains('.intra-sample-merged.')) return [1, ext_pen, n]
        if (n.contains('.intra-merge.'))         return [2, ext_pen, n]
        return [3, ext_pen, n]
    }
    def by_sample = [:].withDefault { [] }
    candidates.each { File f ->
        def sid = extract_sample_id_from_vcf(f)
        by_sample[sid] << f
    }
    return by_sample.keySet().sort().collect { sid ->
        def best = by_sample[sid].sort { a, b ->
            def ra = rank_merged(a)
            def rb = rank_merged(b)
            (ra[0] <=> rb[0]) ?: (ra[1] <=> rb[1]) ?: (ra[2] <=> rb[2])
        }[0]
        file(best.absolutePath)
    }
}

/**
 * Determine whether a VCF represents a multi-sample cohort callset by checking canonical
 * cohort filename tokens first and falling back to inspecting the `#CHROM` header column count.
 */
def is_cohort_merged_vcf(def vcf_path) {
    if (vcf_path == null) return false
    def f = (vcf_path instanceof File) ? vcf_path : new File(vcf_path.toString())
    def n = f.name.toLowerCase()
    if (n.startsWith('cohort.') || n.contains('.inter-sample-merged.') || n.contains('.catboost-validated.') || n.contains('.internal-af-filtered.') || n.contains('.annotsv-annotated.') || n.contains('.classifycnv-scored.')) {
        return true
    }
    // Inspect VCF #CHROM header line to check if sample count > 1
    if (f.exists() && f.isFile() && f.canRead()) {
        def reader = null
        try {
            if (n.endsWith('.gz')) {
                reader = new BufferedReader(new InputStreamReader(new java.util.zip.GZIPInputStream(new FileInputStream(f))))
            } else {
                reader = new BufferedReader(new FileReader(f))
            }
            String line
            while ((line = reader.readLine()) != null) {
                if (line.startsWith('#CHROM')) {
                    def cols = line.split('\t', -1)
                    return cols.size() > 10  // >1 sample column => multi-sample cohort VCF
                }
                if (!line.startsWith('#')) break
            }
        } catch (Exception ignored) {
            return false
        } finally {
            try { reader?.close() } catch (Exception ignored) {}
        }
    }
    return false
}

/**
 * Select either the single highest-stage canonical cohort VCF (when cohort artifacts exist)
 * or one canonical highest-stage VCF per sample under `dir_path`, avoiding legacy alias duplication.
 */
def select_canonical_cohort_or_sample_vcfs(def dir_path, String preferred_stage = 'latest') {
    if (!dir_path) return []
    def root = new File(dir_path.toString())
    // Exclude legacy alias filenames, collapsed member VCFs, and per-interval outputs
    def all_vcfs = _collect_vcf_files_recursive(root, 3).findAll { File f ->
        def n = f.name.toLowerCase()
        if (n in ['cohort.cnv.vcf.gz', 'cohort_merged.vcf', 'cohort_merged_sanitized.vcf', 'cohort_rare.vcf', 'frequency-filtered.cohort.cnv.vcf.gz']) return false
        if (n.startsWith('annotated.frequency-filtered.') || n.startsWith('acmg')) return false
        if (n.contains('_truvari_collapsed') || n.contains('intersection') || n.contains('genotyped_intervals')) return false
        return true
    }
    if (all_vcfs.isEmpty()) return []

    // If canonical cohort VCF(s) exist, select strictly the single highest-stage canonical cohort VCF (D06)
    def cohort_vcfs = all_vcfs.findAll { File f ->
        def n = f.name.toLowerCase()
        n.startsWith('cohort.') || n.contains('.inter-sample-merged.') || n.contains('.catboost-validated.') || n.contains('.internal-af-filtered.')
    }
    if (!cohort_vcfs.isEmpty()) {
        // Order cohort stages according to caller intent ('pre_ml' for Stage 12-13 vs 'latest' for clinical stages)
        def rank_cohort = { File f ->
            def n = f.name.toLowerCase()
            int ext_pen = n.endsWith('.vcf.gz') ? 0 : 1
            if (preferred_stage == 'pre_ml') {
                if (n.contains('.inter-sample-merged.') && !n.contains('.catboost-validated.') && !n.contains('.internal-af-filtered.')) return [0, ext_pen, n]
                if (n.contains('.internal-af-filtered.')) return [1, ext_pen, n]
                if (n.contains('.catboost-validated.'))   return [2, ext_pen, n]
                return [3, ext_pen, n]
            }
            if (n.contains('.classifycnv-scored.'))  return [0, ext_pen, n]
            if (n.contains('.annotsv-annotated.'))   return [1, ext_pen, n]
            if (n.contains('.internal-af-filtered.')) return [2, ext_pen, n]
            if (n.contains('.catboost-validated.'))  return [3, ext_pen, n]
            if (n.contains('.inter-sample-merged.')) return [4, ext_pen, n]
            return [5, ext_pen, n]
        }
        def best_cohort = cohort_vcfs.sort { a, b ->
            def ra = rank_cohort(a)
            def rb = rank_cohort(b)
            (ra[0] <=> rb[0]) ?: (ra[1] <=> rb[1]) ?: (ra[2] <=> rb[2])
        }[0]
        return [file(best_cohort.absolutePath)]
    }

    // Otherwise deduplicate per-sample VCFs canonically (1 file per sample)
    def rank_sample = { File f ->
        def n = f.name.toLowerCase()
        int ext_pen = n.endsWith('.vcf.gz') ? 0 : 1
        if (n.contains('_predicted.') || n.contains('.catboost-validated.')) return [0, ext_pen, n]
        if (n.contains('.breakpoint-refined.'))  return [1, ext_pen, n]
        if (n.contains('.intra-sample-merged.')) return [2, ext_pen, n]
        if (n.contains('.quality-normalised.'))  return [3, ext_pen, n]
        if (n.contains('.quality-filtered.'))    return [4, ext_pen, n]
        return [5, ext_pen, n]
    }
    def by_sample = [:].withDefault { [] }
    all_vcfs.each { File f ->
        by_sample[extract_sample_id_from_vcf(f)] << f
    }
    return by_sample.keySet().sort().collect { sid ->
        def best = by_sample[sid].sort { a, b ->
            def ra = rank_sample(a)
            def rb = rank_sample(b)
            (ra[0] <=> rb[0]) ?: (ra[1] <=> rb[1]) ?: (ra[2] <=> rb[2])
        }[0]
        file(best.absolutePath)
    }
}

/**
 * Assemble the 10-element input tuple expected by `FEATURE_EXTRACTION` for a single sample,
 * resolving per-caller normalised VCFs, alignment BAM/CRAM, FASTA, target BED, mappability,
 * and CNVkit `.cnr`/`.targetcoverage.cnn` coverage tracks with graceful `[]` fallbacks.
 */
def build_feature_inputs(sample_id, merged_vcf, collapsed_vcf_f, def in_memory_vcfs = null, def override_cov_f = null, def override_bam_f = null) {
    // Build 10-element feature extraction tuple for standalone / feature_extraction / *_with_features workflows.
    // Prefers in-memory caller VCFs when passed (D03), otherwise searches modern canonical and legacy
    // per-caller normalised VCF directories (checking *_norm_dir and *_dir plus vcfs/normalised subdirs).
    def tool_vcfs_str = ''
    if (in_memory_vcfs != null && !(in_memory_vcfs instanceof Collection && in_memory_vcfs.isEmpty())) {
        tool_vcfs_str = build_tool_vcfs_str(in_memory_vcfs)
    } else {
        // Probe modern and legacy per-caller VCF naming layouts in decreasing stage priority
        def find_norm_vcf = { dir, String caller_token, List<String> aliases = [] ->
            def tokens = ([caller_token] + aliases).unique()
            def subdirs = ["${dir}/vcfs/normalised", "${dir}/normalised", "${dir}/vcfs", "${dir}"]
            def candidates = []
            subdirs.each { sd ->
                tokens.each { tok ->
                    def tok_low = tok.toLowerCase()
                    def tok_up  = tok.toUpperCase()
                    candidates << file("${sd}/${sample_id}.quality-normalised.quality-filtered.raw.${tok_low}.cnv.vcf.gz")
                    candidates << file("${sd}/${sample_id}.quality-normalised.raw.${tok_low}.cnv.vcf.gz")
                    candidates << file("${sd}/${sample_id}.quality-filtered.raw.${tok_low}.cnv.vcf.gz")
                    candidates << file("${sd}/${sample_id}.raw.${tok_low}.cnv.vcf.gz")
                    candidates << file("${sd}/${sample_id}.${tok_low}.normalised.qs-filtered.cnv.vcf.gz")
                    candidates << file("${sd}/${sample_id}.${tok_low}.normalised.cnv.vcf.gz")
                    candidates << file("${sd}/${sample_id}_${tok_up}.normalised.vcf.gz")
                    candidates << file("${sd}/${sample_id}.${tok_low}.normalised.vcf.gz")
                    candidates << file("${sd}/${sample_id}.${tok_low}.cnv.vcf.gz")
                }
            }
            return candidates.find { it.exists() }
        }

        // Map all 7 supported CNV callers to their normalised/raw directory parameter names
        def caller_specs = [
            ['canoes',     'canoes_norm_dir',     'canoes_dir',     'canoes',     []],
            ['clamms',     'clamms_norm_dir',     'clamms_dir',     'clamms',     []],
            ['cnvkit',     'cnvkit_norm_dir',     'cnvkit_dir',     'cnvkit',     []],
            ['dragen',     'dragen_norm_dir',     'dragen_dir',     'dragen',     []],
            ['exomedepth', 'exomedepth_norm_dir', 'exomedepth_dir', 'exomedepth', []],
            ['gatk_gcnv',  'gcnv_norm_dir',       'gcnv_dir',       'gatk-gcnv',  ['gcnv', 'gatk']],
            ['xhmm',       'xhmm_norm_dir',       'xhmm_dir',       'xhmm',       []],
        ]

        def parts = []
        caller_specs.each { key, norm_param, raw_param, tok, aliases ->
            def dir_val = params.get(norm_param, false) ?: params.get(raw_param, false)
            if (dir_val) {
                def match = find_norm_vcf(dir_val, tok, aliases)
                if (match != null) {
                    parts << "${key}=${match}"
                }
            }
        }
        tool_vcfs_str = parts.sort().join(',')
    }

    // Resolve sample BAM/CRAM alignment from in-memory override, explicit bam_file, bam_dir, or samplesheet
    def bam_f = []
    if (override_bam_f != null && !(override_bam_f instanceof Collection && override_bam_f.isEmpty())) {
        bam_f = override_bam_f
    } else if (params.get('bam_file', false)) {
        bam_f = file(params.bam_file)
    } else if (params.get('bam_dir', false)) {
        def bam_cands = [
            file("${params.bam_dir}/${sample_id}.pangenome.bam"),
            file("${params.bam_dir}/${sample_id}.bam"),
            file("${params.bam_dir}/${sample_id}.md.bam"),
            file("${params.bam_dir}/${sample_id}.pangenome.cram"),
            file("${params.bam_dir}/${sample_id}.cram"),
        ]
        bam_f = bam_cands.find { it.exists() } ?: []
    } else if (params.get('samplesheet_bams', false) && file(params.samplesheet_bams).exists()) {
        // Parse samplesheet header dynamically so custom column orders remain supported
        try {
            def ss_file = new File(params.samplesheet_bams.toString())
            def header_cols = null
            def sid_idx = 0
            def bam_idx = 1
            ss_file.eachLine { raw_line, line_no ->
                if (bam_f) return
                def t = raw_line.trim()
                if (!t || t.startsWith('#')) return
                def cols = t.split('\t')
                if (line_no == 1) {
                    header_cols = cols.collect { it.trim().toLowerCase() }
                    def s_i = header_cols.findIndexOf { it in ['sampleid', 'sample_id', 'sample', 'id'] }
                    def b_i = header_cols.findIndexOf { it in ['bam', 'bam_path', 'cram', 'alignment'] }
                    if (s_i >= 0) sid_idx = s_i
                    if (b_i >= 0) bam_idx = b_i
                    if (s_i >= 0 || b_i >= 0) return
                }
                if (cols.size() > Math.max(sid_idx, bam_idx)) {
                    def row_sid = sanitize_sample_id(cols[sid_idx])
                    if (row_sid == sample_id.toString()) {
                        def cand = file(cols[bam_idx].trim())
                        if (cand.exists()) bam_f = cand
                    }
                }
            }
        } catch (Exception ignored) {
            bam_f = []
        }
    }
    // Resolve reference FASTA, target probe BED, mappability BED, and precomputed coverage (.cnr/.cnn)
    def fasta_p = params.get('reference_fasta', params.get('fasta', params.get('ref', false)))
    def fasta_f = fasta_p ? file(fasta_p) : []
    def bed_p   = params.get('bed_file', params.get('probes_bed', params.get('probes', params.get('targets', false))))
    def bed_f   = bed_p ? file(bed_p) : []
    def map_p   = params.get('mappability_file', params.get('mappability', false))
    def map_f   = map_p ? file(map_p) : []
    def cov_f   = []
    if (override_cov_f != null && !(override_cov_f instanceof Collection && override_cov_f.isEmpty())) {
        cov_f = override_cov_f
    } else if (params.get('coverage_file', false)) {
        cov_f = file(params.coverage_file)
    } else {
        // Search CNVkit calls and caller-independent out_COVERAGE trees for .cnr / .targetcoverage.cnn
        def cov_dirs = []
        if (params.get('coverage_dir', false)) cov_dirs << params.coverage_dir.toString()
        if (params.get('cnvkit_dir', false))   cov_dirs << "${params.cnvkit_dir}/calls" << "${file(params.cnvkit_dir).parent}/calls"
        if (params.get('outdir', false))       cov_dirs << "${params.outdir}/out_CNVKIT/calls" << "${params.outdir}/out_COVERAGE"
        def cov_cands = []
        cov_dirs.unique().each { cd ->
            cov_cands << file("${cd}/${sample_id}.cnr")
            cov_cands << file("${cd}/${sample_id}/${sample_id}.cnr")
            cov_cands << file("${cd}/${sample_id}.targetcoverage.cnn")
            cov_cands << file("${cd}/${sample_id}/${sample_id}.targetcoverage.cnn")
        }
        cov_f = cov_cands.find { it.exists() } ?: []
    }
    def mode    = resolve_merger_mode('truvari')

    return [sample_id, merged_vcf, collapsed_vcf_f, tool_vcfs_str, mode,
            bam_f, fasta_f, bed_f, map_f, cov_f]
}

/**
 * Detect numerically ordered autosome contig names present in `probe_path` (preserving
 * UCSC `chr1..chr22` vs Ensembl `1..22` conventions), or honour explicit `--chromosomes`.
 */
def detect_autosomes(probe_path) {
    // Honor explicit --chromosomes override; otherwise inspect target BED to preserve
    // UCSC ('chr1'..'chr22') vs Ensembl ('1'..'22') naming and single-chr smoke subsets.
    def explicit = params.get('chromosomes', '')
    if (explicit && explicit.toString().trim()) {
        def parsed = explicit.toString().tokenize(',').collect { it.trim() }.findAll { it }
        if (!parsed.isEmpty()) return parsed
    }
    def default_chr = (1..22).collect { "chr${it}" }
    if (!probe_path || probe_path.toString() == 'NO_FILE') return default_chr
    def f = new File(probe_path.toString())
    if (!f.exists() || !f.canRead()) return default_chr

    // Scan BED contig column skipping comments/track headers and retain autosomes 1..22
    def seen = new LinkedHashSet<String>()
    try {
        f.withReader { reader ->
            String line
            while ((line = reader.readLine()) != null) {
                def t = line.trim()
                if (!t || t.startsWith('#') || t.startsWith('track') || t.startsWith('browser')) continue
                def c = t.split(/\s+/)[0].trim()
                if (c ==~ /^(chr)?([1-9]|1[0-9]|2[0-2])$/) {
                    seen.add(c)
                }
            }
        }
    } catch (Exception ignored) {
        return default_chr
    }
    if (seen.isEmpty()) return default_chr
    // Return discovered autosomes in numerical karyotypic order (1 -> 22)
    return seen.toList().sort { a, b ->
        Integer.parseInt(a.replaceFirst('^chr', '')) <=> Integer.parseInt(b.replaceFirst('^chr', ''))
    }
}
