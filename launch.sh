#!/usr/bin/env bash
# ==============================================================================
# launch.sh
#
# Production & Beginner-Friendly Unified Launcher for CNV-Caller-Combiner.
# Supports interactive guided wizard mode and strict non-interactive CLI mode.
#
# Key Properties:
#   - Resolves all relative user paths against the caller's original directory.
#   - Isolates each run under <outdir> (.nextflow/cache, .nxf_home, work/, logs)
#     so concurrent cohorts never collide in the shared repository directory.
#   - Generates validated, properly escaped JSON via Python's json module.
#   - Reuses existing samplesheets/sexinfo idempotently unless --force-rerun.
#   - Loads HPC environment modules before sex inference and pre-flight checks.
#   - Emits checkpointed, flock-guarded, SIGTERM self-requeueing SLURM scripts
#     backed by bin/lib/slurm_checkpoint.sh.
# ==============================================================================

# Enforce strict Bash error propagation so misconfigurations abort before launching jobs.
set -euo pipefail

# Preserve the caller's working directory for relative path resolution alongside the repo root.
CALLER_PWD="$(pwd)"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Disable ANSI styling when stdout is redirected or NO_COLOR is requested.
if [ -t 1 ] && [ -z "${NO_COLOR:-}" ]; then
    GREEN='\033[0;32m'
    CYAN='\033[0;36m'
    YELLOW='\033[1;33m'
    RED='\033[0;31m'
    BOLD='\033[1m'
    NC='\033[0m'
else
    GREEN=''; CYAN=''; YELLOW=''; RED=''; BOLD=''; NC=''
fi

# Print a red error message to stderr and terminate with a non-zero exit code.
die() {
    printf '%bError: %s%b\n' "${RED}" "$*" "${NC}" >&2
    exit 1
}

# Print a non-fatal amber warning message to stderr.
warn() {
    printf '%bWarning: %s%b\n' "${YELLOW}" "$*" "${NC}" >&2
}

# Ensure value-taking CLI flags actually received a following argument token.
require_arg() {
    local flag="$1"
    local remaining="$2"
    if [ "${remaining}" -lt 2 ]; then
        die "Option '${flag}' requires a value. Run './launch.sh --help' for usage."
    fi
}

# Expand '~' and convert relative paths to absolute paths anchored at CALLER_PWD.
resolve_path() {
    local raw="$1"
    [ -n "${raw}" ] || { echo ""; return 0; }
    python3 -c 'import os, sys
base, p = sys.argv[1], os.path.expanduser(sys.argv[2])
print(os.path.abspath(p if os.path.isabs(p) else os.path.join(base, p)))' "${CALLER_PWD}" "${raw}"
}

# Single-quote arbitrary strings safely for embedding inside generated SLURM scripts.
sh_quote() {
    printf "'%s'" "${1//\'/\'\\\'\'}"
}

# Abort with a clear label if a required input file does not exist on disk.
require_existing_file() {
    local label="$1"
    local path="$2"
    [ -f "${path}" ] || die "${label} not found: ${path}"
}

# Abort with a clear label if a required input directory does not exist on disk.
require_existing_dir() {
    local label="$1"
    local path="$2"
    [ -d "${path}" ] || die "${label} directory not found: ${path}"
}

# Load HPC environment modules (Java, Nextflow, samtools, bedtools, SURVIVOR) when available.
load_modules() {
    if [ -f /etc/profile.d/modules.sh ]; then
        # shellcheck disable=SC1091
        source /etc/profile.d/modules.sh
    fi
    export PAGER=cat
    if command -v module &>/dev/null; then
        module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 2>/dev/null || true
    fi
}

# Initialise all launcher defaults (unset asset paths serialise to JSON null unless overridden).
# Track explicit *_SET booleans so CLI flags cleanly override --params-file preset defaults.
BASE_PARAMS_FILE=""
INPUT_DIR=""
SAMPLESHEET_IN=""
OUTDIR=""
WORKFLOW="local"
WORKFLOW_SET=false
PROFILE="balanced"
PROFILE_SET=false
EXECUTOR_PROFILE=""
SIZE_PROFILE=""
SEXINFO_FILE=""
# Optional reference and caller asset paths (all unset by default to avoid hidden site paths).
REF_DIR="${CNV_REF_DIR:-}"
REF_FASTA_IN=""
TARGET_BED_IN=""
INTERVAL_LIST_IN=""
REFFLAT_IN=""
CLAMMS_MAP_IN=""
CLAMMS_SPEC_IN=""
XHMM_CONF_IN=""
ANNOTSV_DIR_IN=""
CLASSIFYCNV_IN=""
# Core CNV calling, merging, ML prioritisation, and clinical filtering defaults.
GENOME_BUILD="GRCh38"
GENOME_BUILD_SET=false
MERGER_MODE="truvari"
MERGER_SET=false
ML_PATHWAY="B"
ML_PATHWAY_SET=false
MIN_CALLERS="1"
MIN_CALLERS_SET=false
PRETRAINED_MODEL=""
TRAIN_ML=false
TRUTH_BED=""
VCF_DIR=""
EVAL_CALLER=""
CONSENSUS_BED=""
SAMPLE_QC_PENALTIES=""
ENABLE_PANGENOME=false
PANGENOME_DIR=""
CONTROL_SAMPLES=""
PEDIGREE_FILE=""
MAX_AF="0.01"
MAX_AF_SET=false
ICAV2_PROJECT_ID=""
ICAV2_UPLOAD_PATH=""
GENERATE_IGV=false
GENERATE_IGV_SET=false
# Execution, container runtime, FIPS workaround, and SLURM controller defaults.
EXEC_MODE=""
FIPS_STRATEGY="auto"
FIPS_SET=false
MAX_CPUS=""
MAX_MEMORY=""
MAX_QUEUE_SIZE=""
EXTRA_BIND_PATHS=""
USE_SCRATCH=false
USE_SCRATCH_SET=false
USE_DENET=false
OFFLINE_SIF_DIR=""
EXTRA_CONFIG=""
SLURM_PARTITION="batch"
SLURM_TIME="72:00:00"
SLURM_CPUS="8"
SLURM_MEM="32G"
SLURM_NICE=""
MAX_RESTARTS="5"
FORCE_RERUN=false
SKIP_PREFLIGHT=false

# Auto-detect the most capable local/HPC executor and container runtime combination.
if command -v sbatch &>/dev/null && command -v apptainer &>/dev/null; then
    DEFAULT_EXECUTOR="slurm,apptainer"
elif command -v sbatch &>/dev/null && command -v singularity &>/dev/null; then
    DEFAULT_EXECUTOR="slurm,singularity"
elif command -v apptainer &>/dev/null; then
    DEFAULT_EXECUTOR="apptainer"
elif command -v singularity &>/dev/null; then
    DEFAULT_EXECUTOR="singularity"
elif command -v docker &>/dev/null; then
    DEFAULT_EXECUTOR="docker"
elif command -v podman &>/dev/null; then
    DEFAULT_EXECUTOR="podman"
else
    DEFAULT_EXECUTOR="standard"
fi

# Print the full CLI usage guide and example invocations, then exit cleanly.
print_help() {
    cat << 'HELP_EOF'
CNV-Caller-Combiner Unified Launcher
Usage: ./launch.sh [OPTIONS]

Core Options:
  -i, --input-dir DIR          Directory containing cohort BAM or CRAM alignment files
      --samplesheet FILE       Existing tab-separated samplesheet (SampleID, BAM/CRAM, BAI/CRAI)
      --params-file FILE       Base preset JSON merged underneath explicit CLI overrides
                               (e.g. params/general/*.json or a site-specific preset)
  -o, --output-dir DIR         Destination directory for configs, logs, work dir, and results
  -w, --workflow MODE          Workflow: local (default), diagnostic, full, dragen (alias: cloud),
                               full_with_dragen (alias: hybrid), pangenome_realign,
                               mosdepth_consensus, qc, evaluate
  -p, --profile PROFILE        Quality profile: balanced (default), high_precision, max_sensitivity
  -e, --executor-profile PROF  Environment profile: slurm, docker, podman, singularity,
                               apptainer, standard, wits (comma-separated allowed)
      --size-profile SIZE      Cohort sizing profile: small, medium, large, biobank (auto if omitted)
  -b, --build BUILD            Genome build: GRCh38 (default) or hg38
  -s, --sexinfo FILE           Sample biological sex TSV (SampleID, sex). Auto-inferred if omitted
  -r, --ref-dir DIR            Opt-in base directory to scan for reference FASTA & caller assets
                               (also reads CNV_REF_DIR; unset by default)
      --ref-fasta FILE         Explicit reference FASTA path (default: null)
  -t, --target-bed FILE        Explicit exome target/probes BED path (default: null)
      --interval-list FILE     Explicit Picard interval_list path for GATK-gCNV (default: null)
      --refflat FILE           Explicit UCSC refFlat.txt path for CNVkit (default: null)
      --mappability FILE       Explicit CLAMMS mappability BED path (default: null)
      --special-reg FILE       Explicit CLAMMS special regions BED path (default: null)
      --xhmm-conf FILE         Explicit XHMM params.txt path (default: null)
      --annotsv-db DIR         Explicit AnnotSV database directory (default: null)
      --classifycnv-path FILE  Explicit ClassifyCNV.py path (default: null)

Analysis, Pangenome, ML & Clinical Options:
      --merger MODE            Intra-sample merger: truvari (default) or survivor
      --ml-pathway PATH        Dual-pathway order: B (default, ML->IAF) or A (IAF->ML)
      --min-callers N          Minimum caller support per sample (default: 1)
      --pretrained-model FILE  Frozen CatBoost .cbm model (auto-stages sibling .calibration.json)
      --train-ml               Enable CatBoost training/CV (requires --truth-bed)
      --truth-bed FILE         Truth CNV BED/TSV (for --train-ml or --workflow evaluate)
      --vcf-dir DIR            Directory of VCFs (required for --workflow evaluate)
      --caller NAME            Caller label (required for --workflow evaluate)
      --consensus-bed FILE     Soft Mosdepth consensus BED passed to feature extraction
      --sample-qc-penalties F  Per-sample soft Cohort QC penalty TSV (Omega_j)
      --enable-pangenome       Enable HPRC vg giraffe graph realignment + surjection
      --pangenome-dir DIR      Directory with pre-staged HPRC .gbz/.dist/.min graph index files
      --control-samples FILE   Unaffected control sample ID list for parental IAF baseline
      --pedigree FILE          PLINK .ped pedigree file for family-aware IAF filtering
      --max-af FLOAT           Internal allele frequency cutoff in (0, 1] (default: 0.01)
      --enable-igv             Generate standalone offline IGV HTML reports per sample
      --skip-igv               Disable offline IGV HTML reports (default)
      --icav2-project-id ID    Illumina ICAv2 project ID (for cloud/dragen or hybrid)
      --icav2-upload-path URI  ICAv2 CRAM upload path (for cloud/dragen or hybrid)

HPC, Container & Checkpointing Options:
      --fips-strategy MODE     RHEL/Rocky 9 FIPS strategy: auto (default), env, bind, off
      --max-cpus N             Upper CPU ceiling per task (positive integer)
      --max-memory SIZE        Upper memory ceiling per task (e.g. 64.GB, 128.GB)
      --max-queue-size N       Maximum concurrent executor jobs submitted by Nextflow
      --use-scratch            Enable node-local scratch ($TMPDIR) staging profile
      --denet                  Enable passive denet telemetry profile (-profile ...,denet)
      --offline-sif-dir DIR    Pre-pulled SIF/IMG cache directory for air-gapped HPC nodes
      --bind-paths DIRS        Extra comma-separated container bind-mount directories
  -c, --extra-config FILE      Additional Nextflow config passed via -c (unset null keys omitted)
      --partition NAME         SLURM partition for batch controller (default: batch)
      --time HH:MM:SS          SLURM walltime for batch controller (default: 72:00:00)
      --cpus N                 SLURM CPUs for batch controller (default: 8)
      --mem SIZE               SLURM memory for batch controller (default: 32G)
      --nice N                 SLURM scheduling niceness offset (non-negative integer)
      --max-restarts N         Max graceful SIGTERM self-requeues (default: 5)
      --force-rerun            Regenerate samplesheet/sexinfo and set FORCE_RERUN=1 on launch
      --skip-preflight         Skip bin/validate_run.py pre-flight audit

Execution Modes & Diagnostics:
      --batch                  Write checkpointed run_pipeline.sbatch and submit via sbatch
      --generate-sbatch        Write configs and checkpointed run_pipeline.sbatch without submitting
      --local                  Run Nextflow directly in the foreground (isolated inside --output-dir)
      --validate-only          Generate configs and run pre-flight validation without executing
      --summary [DIR]          Display executive summary report for a completed run directory
      --results [DIR]          Alias for --summary
      --status [DIR]           Display live per-phase progress & SLURM queue dashboard
      --debug [WORK_DIR]       Inspect most recent failed task via debug_last_failed.sh
      --diagnose [DIR]         Run automated root-cause failure classifier
  -h, --help                   Show this help message and exit

Examples:
  Interactive wizard:
    ./launch.sh

  Headless SLURM run (isolated under ./cnv_run, checkpointed & resumable):
    ./launch.sh -i ./cohort_bams -o ./cnv_run -p balanced --denet --batch

  Diagnostic run with curated samplesheet, soft QC/BED, and frozen CatBoost model:
    ./launch.sh -w diagnostic --samplesheet pass1.tsv -o ./diag_pass1 -s sex.tsv \
      -t probes.bed --consensus-bed consensus.bed --sample-qc-penalties omega.tsv \
      --pretrained-model model.cbm --batch
HELP_EOF
    exit 0
}

# Normalise --option=value tokens into two separate arguments while honouring '--' terminators.
ARGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --) shift; ARGS+=("$@"); break ;;
        --*=*) ARGS+=("${1%%=*}" "${1#*=}"); shift ;;
        *) ARGS+=("$1"); shift ;;
    esac
done
if [ "${#ARGS[@]}" -gt 0 ]; then
    set -- "${ARGS[@]}"
else
    set --
fi

# Parse all normalised CLI options and immediately dispatch read-only diagnostic commands.
while [[ $# -gt 0 ]]; do
    case "$1" in
        # Core cohort input, preset JSON, output directory, and workflow routing options.
        -i|--input-dir) require_arg "$1" "$#"; INPUT_DIR="$2"; shift 2 ;;
        --samplesheet) require_arg "$1" "$#"; SAMPLESHEET_IN="$2"; shift 2 ;;
        --params-file) require_arg "$1" "$#"; BASE_PARAMS_FILE="$2"; shift 2 ;;
        -o|--output-dir) require_arg "$1" "$#"; OUTDIR="$2"; shift 2 ;;
        -w|--workflow) require_arg "$1" "$#"; WORKFLOW="$2"; WORKFLOW_SET=true; shift 2 ;;
        -p|--profile|--filter-profile) require_arg "$1" "$#"; PROFILE="$2"; PROFILE_SET=true; shift 2 ;;
        -e|--executor-profile) require_arg "$1" "$#"; EXECUTOR_PROFILE="$2"; shift 2 ;;
        --size-profile) require_arg "$1" "$#"; SIZE_PROFILE="$2"; shift 2 ;;
        -b|--build) require_arg "$1" "$#"; GENOME_BUILD="$2"; GENOME_BUILD_SET=true; shift 2 ;;
        -s|--sexinfo) require_arg "$1" "$#"; SEXINFO_FILE="$2"; shift 2 ;;
        # Reference genome, capture BED, caller auxiliary files, and annotation databases.
        -r|--ref-dir) require_arg "$1" "$#"; REF_DIR="$2"; shift 2 ;;
        --ref-fasta) require_arg "$1" "$#"; REF_FASTA_IN="$2"; shift 2 ;;
        -t|--target-bed) require_arg "$1" "$#"; TARGET_BED_IN="$2"; shift 2 ;;
        --interval-list) require_arg "$1" "$#"; INTERVAL_LIST_IN="$2"; shift 2 ;;
        --refflat) require_arg "$1" "$#"; REFFLAT_IN="$2"; shift 2 ;;
        --mappability) require_arg "$1" "$#"; CLAMMS_MAP_IN="$2"; shift 2 ;;
        --special-reg) require_arg "$1" "$#"; CLAMMS_SPEC_IN="$2"; shift 2 ;;
        --xhmm-conf) require_arg "$1" "$#"; XHMM_CONF_IN="$2"; shift 2 ;;
        --annotsv-db) require_arg "$1" "$#"; ANNOTSV_DIR_IN="$2"; shift 2 ;;
        --classifycnv-path) require_arg "$1" "$#"; CLASSIFYCNV_IN="$2"; shift 2 ;;
        # Consensus merging, CatBoost ML inference/training, benchmarking, and pangenome flags.
        --merger|--merger-mode) require_arg "$1" "$#"; MERGER_MODE="$2"; MERGER_SET=true; shift 2 ;;
        --ml-pathway) require_arg "$1" "$#"; ML_PATHWAY="$2"; ML_PATHWAY_SET=true; shift 2 ;;
        --min-callers) require_arg "$1" "$#"; MIN_CALLERS="$2"; MIN_CALLERS_SET=true; shift 2 ;;
        --pretrained-model) require_arg "$1" "$#"; PRETRAINED_MODEL="$2"; shift 2 ;;
        --train-ml) TRAIN_ML=true; shift ;;
        --truth-bed) require_arg "$1" "$#"; TRUTH_BED="$2"; shift 2 ;;
        --vcf-dir) require_arg "$1" "$#"; VCF_DIR="$2"; shift 2 ;;
        --caller) require_arg "$1" "$#"; EVAL_CALLER="$2"; shift 2 ;;
        --consensus-bed) require_arg "$1" "$#"; CONSENSUS_BED="$2"; shift 2 ;;
        --sample-qc-penalties) require_arg "$1" "$#"; SAMPLE_QC_PENALTIES="$2"; shift 2 ;;
        --enable-pangenome) ENABLE_PANGENOME=true; shift ;;
        --pangenome-dir) require_arg "$1" "$#"; PANGENOME_DIR="$2"; shift 2 ;;
        # Family/control IAF baselines and Illumina ICAv2 DRAGEN cloud parameters.
        --control-samples) require_arg "$1" "$#"; CONTROL_SAMPLES="$2"; shift 2 ;;
        --pedigree) require_arg "$1" "$#"; PEDIGREE_FILE="$2"; shift 2 ;;
        --max-af) require_arg "$1" "$#"; MAX_AF="$2"; MAX_AF_SET=true; shift 2 ;;
        --icav2-project-id) require_arg "$1" "$#"; ICAV2_PROJECT_ID="$2"; shift 2 ;;
        --icav2-upload-path) require_arg "$1" "$#"; ICAV2_UPLOAD_PATH="$2"; shift 2 ;;
        # Container security (FIPS), resource caps, local scratch, telemetry, and SLURM directives.
        --fips-strategy) require_arg "$1" "$#"; FIPS_STRATEGY="$2"; FIPS_SET=true; shift 2 ;;
        --max-cpus) require_arg "$1" "$#"; MAX_CPUS="$2"; shift 2 ;;
        --max-memory) require_arg "$1" "$#"; MAX_MEMORY="$2"; shift 2 ;;
        --max-queue-size) require_arg "$1" "$#"; MAX_QUEUE_SIZE="$2"; shift 2 ;;
        --bind-paths) require_arg "$1" "$#"; EXTRA_BIND_PATHS="$2"; shift 2 ;;
        --use-scratch) USE_SCRATCH=true; USE_SCRATCH_SET=true; shift ;;
        --denet) USE_DENET=true; shift ;;
        --offline-sif-dir) require_arg "$1" "$#"; OFFLINE_SIF_DIR="$2"; shift 2 ;;
        -c|--extra-config) require_arg "$1" "$#"; EXTRA_CONFIG="$2"; shift 2 ;;
        --partition) require_arg "$1" "$#"; SLURM_PARTITION="$2"; shift 2 ;;
        --time) require_arg "$1" "$#"; SLURM_TIME="$2"; shift 2 ;;
        --cpus) require_arg "$1" "$#"; SLURM_CPUS="$2"; shift 2 ;;
        --mem) require_arg "$1" "$#"; SLURM_MEM="$2"; shift 2 ;;
        --nice) require_arg "$1" "$#"; SLURM_NICE="$2"; shift 2 ;;
        --max-restarts) require_arg "$1" "$#"; MAX_RESTARTS="$2"; shift 2 ;;
        --force-rerun) FORCE_RERUN=true; shift ;;
        --skip-preflight) SKIP_PREFLIGHT=true; shift ;;
        # Immediate diagnostic utilities: summarise results, monitor queue, inspect or diagnose failures.
        --summary|--results)
            # Launch summarize_results.py directly and exit with its status code.
            RESULTS_TARGET="${2:-}"
            if [ -z "${RESULTS_TARGET}" ] || [[ "${RESULTS_TARGET}" == -* ]]; then
                [ -t 0 ] || die "--summary requires a results directory path in non-interactive mode."
                read -r -p "Enter path to results directory: " RESULTS_TARGET
            fi
            [ -n "${RESULTS_TARGET}" ] || die "--summary path cannot be empty."
            RESULTS_TARGET="$(resolve_path "${RESULTS_TARGET}")"
            exec python3 "${SCRIPT_DIR}/bin/summarize_results.py" --results-dir "${RESULTS_TARGET}"
            ;;
        --status)
            # Launch monitor_run.py against an optional output directory to display live progress.
            STATUS_TARGET="${2:-}"
            if [ -n "${STATUS_TARGET}" ] && [[ "${STATUS_TARGET}" != -* ]]; then
                STATUS_TARGET="$(resolve_path "${STATUS_TARGET}")"
                exec python3 "${SCRIPT_DIR}/bin/monitor_run.py" --outdir "${STATUS_TARGET}"
            fi
            exec python3 "${SCRIPT_DIR}/bin/monitor_run.py"
            ;;
        --debug)
            # Invoke debug_last_failed.sh to isolate and stage the latest failed task workdir.
            DEBUG_WORK="${2:-work}"
            [[ "${DEBUG_WORK}" == -* ]] && DEBUG_WORK="work"
            DEBUG_WORK="$(resolve_path "${DEBUG_WORK}")"
            exec bash "${SCRIPT_DIR}/debug_last_failed.sh" -w "${DEBUG_WORK}"
            ;;
        --diagnose)
            # Invoke diagnose_failure.py to classify root causes across logs, traces, and workdir.
            DIAG_TARGET="${2:-}"
            if [ -n "${DIAG_TARGET}" ] && [[ "${DIAG_TARGET}" != -* ]]; then
                DIAG_TARGET="$(resolve_path "${DIAG_TARGET}")"
                exec python3 "${SCRIPT_DIR}/bin/diagnose_failure.py" --outdir "${DIAG_TARGET}"
            fi
            exec python3 "${SCRIPT_DIR}/bin/diagnose_failure.py"
            ;;
        # Execution dispatch modes and optional IGV HTML report toggles.
        --batch) EXEC_MODE="batch"; shift ;;
        --generate-sbatch) EXEC_MODE="generate_sbatch"; shift ;;
        --local) EXEC_MODE="local"; shift ;;
        --validate-only|--dry-run) EXEC_MODE="validate_only"; shift ;;
        --enable-igv) GENERATE_IGV=true; GENERATE_IGV_SET=true; shift ;;
        --skip-igv) GENERATE_IGV=false; GENERATE_IGV_SET=true; shift ;;
        -h|--help) print_help ;;
        *) die "Unknown option: $1. Run './launch.sh --help' for usage." ;;
    esac
done

# Enable interactive prompts only when stdin is a TTY and no headless execution flag was passed.
INTERACTIVE=false
if [ -z "${EXEC_MODE}" ] && [ -t 0 ]; then
    INTERACTIVE=true
fi

# Validate categorical options early so invalid profiles or pathways fail before file I/O.
# Check 3-tier caller quality filter profile.
case "${PROFILE}" in
    balanced|high_precision|max_sensitivity) ;;
    *) die "Invalid --profile '${PROFILE}'. Choose: balanced, high_precision, max_sensitivity." ;;
esac
# Check reference genome build label.
case "${GENOME_BUILD}" in
    GRCh38|hg38) ;;
    *) die "Invalid --build '${GENOME_BUILD}'. Choose: GRCh38 or hg38." ;;
esac
# Check RHEL/Rocky 9 FIPS container compatibility strategy.
case "${FIPS_STRATEGY}" in
    auto|env|bind|off) ;;
    *) die "Invalid --fips-strategy '${FIPS_STRATEGY}'. Choose: auto, env, bind, off." ;;
esac
# Check intra-sample multi-caller SV merging engine.
case "${MERGER_MODE}" in
    truvari|survivor) ;;
    *) die "Invalid --merger '${MERGER_MODE}'. Choose: truvari or survivor." ;;
esac
# Normalise ML pathway letters to uppercase so lowercase '-a'/'-b' inputs are accepted safely.
ML_PATHWAY="$(printf '%s' "${ML_PATHWAY}" | tr '[:lower:]' '[:upper:]')"
case "${ML_PATHWAY}" in
    A|B) ;;
    *) die "Invalid --ml-pathway '${ML_PATHWAY}'. Choose: A or B." ;;
esac
# Validate optional explicit cohort resource-sizing tier.
if [ -n "${SIZE_PROFILE}" ]; then
    case "${SIZE_PROFILE}" in
        small|medium|large|biobank) ;;
        *) die "Invalid --size-profile '${SIZE_PROFILE}'. Choose: small, medium, large, biobank." ;;
    esac
fi
# Validate positive/non-negative integer bounds, memory unit syntax, and open-closed AF range (0, 1].
# Enforce positive integers for caller support, SLURM CPUs, Nextflow CPU cap, and queue concurrency.
[[ "${MIN_CALLERS}" =~ ^[1-9][0-9]*$ ]] || die "--min-callers must be a positive integer (got '${MIN_CALLERS}')."
[[ "${SLURM_CPUS}" =~ ^[1-9][0-9]*$ ]] || die "--cpus must be a positive integer (got '${SLURM_CPUS}')."
[[ "${MAX_RESTARTS}" =~ ^[0-9]+$ ]] || die "--max-restarts must be a non-negative integer (got '${MAX_RESTARTS}')."
[ -z "${MAX_CPUS}" ] || [[ "${MAX_CPUS}" =~ ^[1-9][0-9]*$ ]] || die "--max-cpus must be a positive integer (got '${MAX_CPUS}')."
[ -z "${MAX_QUEUE_SIZE}" ] || [[ "${MAX_QUEUE_SIZE}" =~ ^[1-9][0-9]*$ ]] || die "--max-queue-size must be a positive integer (got '${MAX_QUEUE_SIZE}')."
[ -z "${SLURM_NICE}" ] || [[ "${SLURM_NICE}" =~ ^[0-9]+$ ]] || die "--nice must be a non-negative integer (got '${SLURM_NICE}')."
# Validate Nextflow memory syntax (e.g. '64.GB') and SLURM --mem syntax (e.g. '32G').
[ -z "${MAX_MEMORY}" ] || [[ "${MAX_MEMORY}" =~ ^[0-9]+(\.[0-9]+)?[[:space:].]*(B|KB|MB|GB|TB)$ ]] || die "--max-memory must look like '64.GB' or '128.GB' (got '${MAX_MEMORY}')."
[[ "${SLURM_MEM}" =~ ^[0-9]+([KMGTP])?$ ]] || die "--mem must look like '32G' or '65536M' (got '${SLURM_MEM}')."
# Confirm --max-af parses as a strict float in the half-open interval (0.0, 1.0].
python3 -c 'import sys
v = float(sys.argv[1])
assert 0.0 < v <= 1.0' "${MAX_AF}" 2>/dev/null || die "--max-af must be a float in (0, 1] (got '${MAX_AF}')."

# Resolve every explicitly supplied path relative to CALLER_PWD and verify it exists on disk.
# Start with base preset JSON and cohort input paths.
[ -n "${BASE_PARAMS_FILE}" ] && BASE_PARAMS_FILE="$(resolve_path "${BASE_PARAMS_FILE}")" && require_existing_file "Base params JSON" "${BASE_PARAMS_FILE}"
[ -n "${INPUT_DIR}" ] && INPUT_DIR="$(resolve_path "${INPUT_DIR}")" && require_existing_dir "Input" "${INPUT_DIR}"
[ -n "${SAMPLESHEET_IN}" ] && SAMPLESHEET_IN="$(resolve_path "${SAMPLESHEET_IN}")" && require_existing_file "Samplesheet" "${SAMPLESHEET_IN}"
# Disallow passing both --input-dir and --samplesheet simultaneously to prevent ambiguous cohorts.
[ -n "${INPUT_DIR}" ] && [ -n "${SAMPLESHEET_IN}" ] && die "Specify either --input-dir or --samplesheet, not both."
# Resolve output root, biological sex table, and reference genome / target capture assets.
[ -n "${OUTDIR}" ] && OUTDIR="$(resolve_path "${OUTDIR}")"
[ -n "${SEXINFO_FILE}" ] && SEXINFO_FILE="$(resolve_path "${SEXINFO_FILE}")" && require_existing_file "Sexinfo" "${SEXINFO_FILE}"
[ -n "${REF_DIR}" ] && REF_DIR="$(resolve_path "${REF_DIR}")" && require_existing_dir "Reference" "${REF_DIR}"
[ -n "${REF_FASTA_IN}" ] && REF_FASTA_IN="$(resolve_path "${REF_FASTA_IN}")" && require_existing_file "Reference FASTA" "${REF_FASTA_IN}"
[ -n "${TARGET_BED_IN}" ] && TARGET_BED_IN="$(resolve_path "${TARGET_BED_IN}")" && require_existing_file "Target BED" "${TARGET_BED_IN}"
[ -n "${INTERVAL_LIST_IN}" ] && INTERVAL_LIST_IN="$(resolve_path "${INTERVAL_LIST_IN}")" && require_existing_file "Interval list" "${INTERVAL_LIST_IN}"
# Resolve caller-specific reference tracks and clinical annotation databases.
[ -n "${REFFLAT_IN}" ] && REFFLAT_IN="$(resolve_path "${REFFLAT_IN}")" && require_existing_file "refFlat.txt" "${REFFLAT_IN}"
[ -n "${CLAMMS_MAP_IN}" ] && CLAMMS_MAP_IN="$(resolve_path "${CLAMMS_MAP_IN}")" && require_existing_file "CLAMMS mappability BED" "${CLAMMS_MAP_IN}"
[ -n "${CLAMMS_SPEC_IN}" ] && CLAMMS_SPEC_IN="$(resolve_path "${CLAMMS_SPEC_IN}")" && require_existing_file "CLAMMS special regions BED" "${CLAMMS_SPEC_IN}"
[ -n "${XHMM_CONF_IN}" ] && XHMM_CONF_IN="$(resolve_path "${XHMM_CONF_IN}")" && require_existing_file "XHMM params file" "${XHMM_CONF_IN}"
[ -n "${ANNOTSV_DIR_IN}" ] && ANNOTSV_DIR_IN="$(resolve_path "${ANNOTSV_DIR_IN}")" && require_existing_dir "AnnotSV DB" "${ANNOTSV_DIR_IN}"
[ -n "${CLASSIFYCNV_IN}" ] && CLASSIFYCNV_IN="$(resolve_path "${CLASSIFYCNV_IN}")" && require_existing_file "ClassifyCNV.py" "${CLASSIFYCNV_IN}"
# Verify that --params-file parses as a top-level JSON object before inspecting its keys.
[ -n "${BASE_PARAMS_FILE}" ] && {
    python3 -c 'import json, sys
d = json.load(open(sys.argv[1], encoding="utf-8"))
assert isinstance(d, dict)' "${BASE_PARAMS_FILE}" 2>/dev/null || die "--params-file must be a valid JSON object: ${BASE_PARAMS_FILE}"
}

# Read the first non-empty string value matching any candidate key from --params-file.
base_param_str() {
    [ -n "${BASE_PARAMS_FILE}" ] || { echo ""; return 0; }
    python3 -c 'import json, sys
d = json.load(open(sys.argv[1], encoding="utf-8"))
for k in sys.argv[2:]:
    v = d.get(k)
    if isinstance(v, str) and v.strip():
        print(v.strip())
        break' "${BASE_PARAMS_FILE}" "$@"
}

# Backfill unset workflow, filter profile, samplesheet, and sexinfo from the base preset JSON.
if [ -n "${BASE_PARAMS_FILE}" ]; then
    # Inherit preset workflow mode only when --workflow was not passed on the command line.
    if [ "${WORKFLOW_SET}" = false ]; then
        _bp_wf="$(base_param_str workflow)"
        [ -n "${_bp_wf}" ] && WORKFLOW="${_bp_wf}" && WORKFLOW_SET=true
    fi
    # Inherit preset quality filter profile only when --profile was not explicitly supplied.
    if [ "${PROFILE_SET}" = false ]; then
        _bp_prof="$(base_param_str filter_profile)"
        [ -n "${_bp_prof}" ] && PROFILE="${_bp_prof}"
    fi
    # Inherit preset samplesheet only when neither --input-dir nor --samplesheet was given.
    if [ -z "${INPUT_DIR}" ] && [ -z "${SAMPLESHEET_IN}" ]; then
        _bp_ss="$(base_param_str samplesheet_bams samplesheet_crams)"
        [ -n "${_bp_ss}" ] && SAMPLESHEET_IN="${_bp_ss}"
    fi
    # Inherit preset biological sex metadata table if --sexinfo was omitted.
    if [ -z "${SEXINFO_FILE}" ]; then
        SEXINFO_FILE="$(base_param_str sexinfo)"
    fi
fi
# Resolve remaining optional analysis, ML, pangenome, and container override paths.
# Verify CatBoost pretrained model, truthset BED, and evaluation VCF directory when set.
[ -n "${PRETRAINED_MODEL}" ] && PRETRAINED_MODEL="$(resolve_path "${PRETRAINED_MODEL}")" && require_existing_file "Pretrained CatBoost model" "${PRETRAINED_MODEL}"
[ -n "${TRUTH_BED}" ] && TRUTH_BED="$(resolve_path "${TRUTH_BED}")" && require_existing_file "Truth BED" "${TRUTH_BED}"
[ -n "${VCF_DIR}" ] && VCF_DIR="$(resolve_path "${VCF_DIR}")" && require_existing_dir "VCF" "${VCF_DIR}"
# Verify soft consensus BED, soft sample QC penalties, and HPRC pangenome graph directory.
[ -n "${CONSENSUS_BED}" ] && CONSENSUS_BED="$(resolve_path "${CONSENSUS_BED}")" && require_existing_file "Consensus BED" "${CONSENSUS_BED}"
[ -n "${SAMPLE_QC_PENALTIES}" ] && SAMPLE_QC_PENALTIES="$(resolve_path "${SAMPLE_QC_PENALTIES}")" && require_existing_file "Sample QC penalties TSV" "${SAMPLE_QC_PENALTIES}"
[ -n "${PANGENOME_DIR}" ] && PANGENOME_DIR="$(resolve_path "${PANGENOME_DIR}")" && require_existing_dir "Pangenome index" "${PANGENOME_DIR}"
# Verify IAF baseline controls/pedigree, offline SIF cache directory, and extra Nextflow config.
[ -n "${CONTROL_SAMPLES}" ] && CONTROL_SAMPLES="$(resolve_path "${CONTROL_SAMPLES}")" && require_existing_file "Control samples list" "${CONTROL_SAMPLES}"
[ -n "${PEDIGREE_FILE}" ] && PEDIGREE_FILE="$(resolve_path "${PEDIGREE_FILE}")" && require_existing_file "Pedigree file" "${PEDIGREE_FILE}"
[ -n "${OFFLINE_SIF_DIR}" ] && OFFLINE_SIF_DIR="$(resolve_path "${OFFLINE_SIF_DIR}")" && require_existing_dir "Offline SIF" "${OFFLINE_SIF_DIR}"
[ -n "${EXTRA_CONFIG}" ] && EXTRA_CONFIG="$(resolve_path "${EXTRA_CONFIG}")" && require_existing_file "Extra Nextflow config" "${EXTRA_CONFIG}"

# Fall back to the auto-detected executor profile when --executor-profile was not specified.
EXECUTOR_PROFILE="${EXECUTOR_PROFILE:-${DEFAULT_EXECUTOR}}"

# Load HPC modules BEFORE sexinfo inference and pre-flight validation so samtools/java are in PATH.
load_modules

printf '%b' "${CYAN}${BOLD}"
echo "========================================================================"
echo "    CNV-CALLER-COMBINER: UNIFIED PIPELINE LAUNCHER"
echo "========================================================================"
printf '%b' "${NC}"

# Step 1: Prompt interactively for a workflow mode when neither CLI flag nor preset selected one.
if [ "${INTERACTIVE}" = true ] && [ "${WORKFLOW_SET}" = false ]; then
    echo -e "${BOLD}Step 1: Pipeline Workflow Selection${NC}"
    echo "1) local              [Default] - 6 local CNV callers (CANOES, CLAMMS, CNVkit, ExomeDepth, GATK-gCNV, XHMM) + SvABA refinement"
    echo "2) diagnostic                   - Sovereign on-premise clinical run (6 local CNV callers + SvABA, DRAGEN disabled)"
    echo "3) pangenome_realign            - One-time HPRC vg giraffe graph alignment & GRCh38 BAM surjection"
    echo "4) mosdepth_consensus           - Build empirical Mosdepth >=20x / >=90% consensus target BED"
    echo "5) qc                           - Standalone target-aware BAM/CRAM QC"
    echo "6) cloud (dragen)               - Illumina ICAv2 DRAGEN Germline CNV/SV pipeline"
    echo "7) hybrid (full_with_dragen)    - Local callers + ICAv2 DRAGEN cloud merged"
    echo "8) evaluate                     - Benchmark existing caller VCFs against a truth BED"
    echo "9) summary                      - Summarize results from a completed run"
    read -r -p "Select workflow [1-9, default 1]: " WF_CHOICE
    case "${WF_CHOICE:-1}" in
        2) WORKFLOW="diagnostic" ;;
        3) WORKFLOW="pangenome_realign" ;;
        4) WORKFLOW="mosdepth_consensus" ;;
        5) WORKFLOW="qc" ;;
        6) WORKFLOW="dragen" ;;
        7) WORKFLOW="full_with_dragen" ;;
        8) WORKFLOW="evaluate" ;;
        9)
            read -r -p "Enter path to results directory: " RESULTS_TARGET
            exec python3 "${SCRIPT_DIR}/bin/summarize_results.py" --results-dir "$(resolve_path "${RESULTS_TARGET}")"
            ;;
        *) WORKFLOW="local" ;;
    esac
fi

# Normalise friendly CLI aliases ('cloud', 'hybrid') and validate against main.nf router modes.
case "${WORKFLOW}" in
    cloud)  WORKFLOW="dragen" ;;
    hybrid) WORKFLOW="full_with_dragen" ;;
esac
case "${WORKFLOW}" in
    local|diagnostic|full|dragen|full_with_dragen|pangenome_realign|mosdepth_consensus|qc|evaluate) ;;
    *) die "Unsupported --workflow '${WORKFLOW}'. Run './launch.sh --help' for valid modes." ;;
esac
# Automatically enable pangenome flags whenever the dedicated realignment workflow is chosen.
[ "${WORKFLOW}" = "pangenome_realign" ] && ENABLE_PANGENOME=true
echo -e "Selected workflow: ${GREEN}${BOLD}${WORKFLOW}${NC}"

# Derive workflow capability flags so non-calling modes skip sexinfo and caller-asset checks.
NEEDS_ALIGNMENTS=true
NEEDS_SEXINFO=true
NEEDS_CALLER_REFS=true
IS_DRAGEN_WORKFLOW=false
case "${WORKFLOW}" in
    evaluate)
        NEEDS_ALIGNMENTS=false; NEEDS_SEXINFO=false; NEEDS_CALLER_REFS=false ;;
    pangenome_realign|mosdepth_consensus)
        NEEDS_SEXINFO=false; NEEDS_CALLER_REFS=false ;;
    qc)
        NEEDS_SEXINFO=false; NEEDS_CALLER_REFS=false ;;
    dragen)
        IS_DRAGEN_WORKFLOW=true; NEEDS_SEXINFO=false; NEEDS_CALLER_REFS=false ;;
    full_with_dragen|full)
        IS_DRAGEN_WORKFLOW=true ;;
esac

# Step 2: Gather and validate workflow-specific inputs (VCF dir for evaluate, BAM/CRAM dir or samplesheet otherwise).
if [ "${WORKFLOW}" = "evaluate" ]; then
    # Benchmarking mode requires existing caller VCFs, a truth BED, and a caller identifier.
    if [ -z "${VCF_DIR}" ]; then
        [ "${INTERACTIVE}" = true ] || die "--workflow evaluate requires --vcf-dir DIR."
        read -r -p "Enter VCF directory: " VCF_DIR
        VCF_DIR="$(resolve_path "${VCF_DIR}")"
        require_existing_dir "VCF" "${VCF_DIR}"
    fi
    if [ -z "${TRUTH_BED}" ]; then
        [ "${INTERACTIVE}" = true ] || die "--workflow evaluate requires --truth-bed FILE."
        read -r -p "Enter truth CNV BED path: " TRUTH_BED
        TRUTH_BED="$(resolve_path "${TRUTH_BED}")"
        require_existing_file "Truth BED" "${TRUTH_BED}"
    fi
    if [ -z "${EVAL_CALLER}" ]; then
        [ "${INTERACTIVE}" = true ] || die "--workflow evaluate requires --caller NAME."
        read -r -p "Enter caller label (e.g. CANOES, TRUVARI): " EVAL_CALLER
        [ -n "${EVAL_CALLER}" ] || die "--caller cannot be empty."
    fi
elif [ "${WORKFLOW}" = "qc" ]; then
    # Standalone QC scans a flat directory directly rather than reading a 3-column samplesheet.
    [ -z "${SAMPLESHEET_IN}" ] || die "--workflow qc expects --input-dir DIR (flat directory of BAM/CRAM files), not --samplesheet."
    if [ -z "${INPUT_DIR}" ]; then
        [ "${INTERACTIVE}" = true ] || die "--workflow qc requires --input-dir DIR."
        read -r -p "Enter folder containing cohort BAM or CRAM files: " INPUT_DIR
        INPUT_DIR="$(resolve_path "${INPUT_DIR}")"
        require_existing_dir "Input" "${INPUT_DIR}"
    fi
elif [ "${NEEDS_ALIGNMENTS}" = true ]; then
    # Standard calling workflows accept either an alignment folder or a pre-curated samplesheet TSV.
    if [ -z "${INPUT_DIR}" ] && [ -z "${SAMPLESHEET_IN}" ]; then
        [ "${INTERACTIVE}" = true ] || die "Missing input alignments. Provide --input-dir DIR or --samplesheet FILE."
        echo
        echo -e "${BOLD}Step 2: Input Sequencing Alignments${NC}"
        read -r -p "Enter BAM/CRAM folder path OR existing samplesheet TSV: " RAW_IN
        RAW_IN="$(resolve_path "${RAW_IN}")"
        if [ -f "${RAW_IN}" ]; then
            SAMPLESHEET_IN="${RAW_IN}"
        elif [ -d "${RAW_IN}" ]; then
            INPUT_DIR="${RAW_IN}"
        else
            die "Input path does not exist: ${RAW_IN}"
        fi
    fi
fi

# Warn on missing ICAv2 credentials for cloud workflows and enforce --truth-bed for ML training.
if [ "${IS_DRAGEN_WORKFLOW}" = true ] && [ -z "${ICAV2_UPLOAD_PATH}" ]; then
    warn "Workflow '${WORKFLOW}' uses Illumina ICAv2 DRAGEN; pass --icav2-upload-path (and --icav2-project-id) or supply them via --extra-config."
fi
if [ "${TRAIN_ML}" = true ] && [ -z "${TRUTH_BED}" ]; then
    die "--train-ml requires --truth-bed FILE."
fi

# Step 3: Resolve and create the isolated run output directory.
if [ -z "${OUTDIR}" ]; then
    [ "${INTERACTIVE}" = true ] || die "Missing required --output-dir DIR in non-interactive mode."
    echo
    echo -e "${BOLD}Step 3: Results Destination${NC}"
    DEFAULT_OUT="${CALLER_PWD}/cnv_${WORKFLOW}_$(date +%Y%m%d_%H%M)"
    read -r -p "Output folder [Default: ${DEFAULT_OUT}]: " OUTDIR
    OUTDIR="$(resolve_path "${OUTDIR:-${DEFAULT_OUT}}")"
fi
mkdir -p "${OUTDIR}"

# Step 4: Prepare or reuse the cohort samplesheet, count samples, and detect CRAM vs BAM mode.
SAMPLESHEET=""
TOTAL_SAMPLES=0
IS_CRAM=false
if [ "${NEEDS_ALIGNMENTS}" = true ] && [ "${WORKFLOW}" != "qc" ]; then
    echo
    echo -e "${BOLD}Step 4: Preparing Samplesheet...${NC}"
    if [ -n "${SAMPLESHEET_IN}" ]; then
        SAMPLESHEET="${SAMPLESHEET_IN}"
        echo -e "Using supplied samplesheet: ${GREEN}${SAMPLESHEET}${NC}"
    else
        SAMPLESHEET="${OUTDIR}/samplesheet.tsv"
        # Reuse existing samplesheet idempotently across resumes unless --force-rerun is requested.
        if [ -s "${SAMPLESHEET}" ] && [ "${FORCE_RERUN}" = false ]; then
            echo -e "Reusing existing samplesheet: ${GREEN}${SAMPLESHEET}${NC} (pass --force-rerun to regenerate)"
        else
            python3 "${SCRIPT_DIR}/bin/make_samplesheet.py" \
                --input-dir "${INPUT_DIR}" \
                --output "${SAMPLESHEET}"
        fi
    fi

    # Count non-comment sample rows (excluding header) to size the Nextflow resource profile.
    TOTAL_SAMPLES=$(awk 'NR>1 && NF>0 && $0 !~ /^[[:space:]]*#/ {c++} END {print c+0}' "${SAMPLESHEET}")
    [ "${TOTAL_SAMPLES}" -gt 0 ] || die "No sample rows found in samplesheet: ${SAMPLESHEET}"
    echo -e "Cohort size: ${GREEN}${TOTAL_SAMPLES} sample(s)${NC}"

    # Detect whether any row references a .cram file so Nextflow routes through samplesheet_crams.
    if python3 -c 'import sys
with open(sys.argv[1], encoding="utf-8") as fh:
    lines = [l.strip() for l in fh if l.strip() and not l.lstrip().startswith("#")]
data = lines[1:] if len(lines) > 1 else lines
has_cram = any(tok.lower().endswith(".cram") for row in data for tok in row.split("\t"))
sys.exit(0 if has_cram else 1)' "${SAMPLESHEET}"; then
        IS_CRAM=true
    fi
elif [ "${WORKFLOW}" = "qc" ]; then
    # Count top-level alignment files directly for standalone QC sizing.
    TOTAL_SAMPLES=$(find "${INPUT_DIR}" -maxdepth 1 \( -name "*.bam" -o -name "*.cram" \) | wc -l)
    [ "${TOTAL_SAMPLES}" -gt 0 ] || die "No top-level .bam or .cram files found in ${INPUT_DIR}"
fi

# Step 5: Deterministic Reference & Resource Discovery (respecting --build).
echo
echo -e "${BOLD}Step 5: Reference Discovery (${GENOME_BUILD})...${NC}"

# Return the first existing candidate file or directory path from a priority list.
discover_asset() {
    local cand
    for cand in "$@"; do
        if [ -n "${cand}" ] && [ -e "${cand}" ]; then
            echo "${cand}"
            return 0
        fi
    done
    echo ""
}

# Search up to depth 2 under --ref-dir for a FASTA matching GENOME_BUILD, deprioritising spike-ins.
find_reference_fasta() {
    local root="$1"
    local build="$2"
    python3 -c 'import os, sys
root, build = sys.argv[1], sys.argv[2].lower()
cands = []
for dirpath, dirnames, filenames in os.walk(root):
    depth = os.path.relpath(dirpath, root).count(os.sep) if dirpath != root else 0
    if depth >= 2:
        dirnames[:] = []
    for fn in sorted(filenames):
        fl = fn.lower()
        if fl.endswith((".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz")):
            full = os.path.join(dirpath, fn)
            score = 0
            if build in fl:
                score -= 10
            if any(k in fl for k in ("phix", "chr_only", "lambda", "ebv", "adapter")):
                score += 50
            cands.append((score, depth, full))
cands.sort()
print(cands[0][2] if cands else "")' "${root}" "${build}"
}

# Track whether an external preset or Nextflow config may supply omitted asset paths.
HAS_EXTERNAL_DEFAULTS=false
if [ -n "${BASE_PARAMS_FILE}" ] || [ -n "${EXTRA_CONFIG}" ]; then
    HAS_EXTERNAL_DEFAULTS=true
fi

# Resolve reference FASTA from explicit CLI path, --ref-dir scan, or --params-file.
REF_FASTA="${REF_FASTA_IN}"
if [ -z "${REF_FASTA}" ] && [ -n "${REF_DIR}" ]; then
    REF_FASTA="$(find_reference_fasta "${REF_DIR}" "${GENOME_BUILD}")"
fi
BASE_REF_FASTA="$(base_param_str ref fasta ref_genome)"

# Require a reference FASTA for all non-evaluate workflows unless supplied externally.
if [ "${WORKFLOW}" != "evaluate" ] && [ -z "${REF_FASTA}" ] && [ -z "${BASE_REF_FASTA}" ] && [ -z "${EXTRA_CONFIG}" ]; then
    while [ -z "${REF_FASTA}" ] || [ ! -f "${REF_FASTA}" ]; do
        warn "No reference FASTA supplied (all asset defaults are null). Pass --ref-fasta, --ref-dir (or CNV_REF_DIR), --params-file, or -c."
        [ "${INTERACTIVE}" = true ] || die "Missing required reference FASTA. Supply --ref-fasta, --ref-dir, --params-file, or --extra-config."
        read -r -p "Enter path to reference FASTA: " REF_FASTA || die "Aborted waiting for reference FASTA."
        REF_FASTA="$(resolve_path "${REF_FASTA}")"
    done
fi

# Derive expected .fai index and Picard .dict sidecar paths alongside the reference FASTA.
REF_FAI=""
REF_DICT=""
if [ -n "${REF_FASTA}" ]; then
    REF_FAI="${REF_FASTA}.fai"
    REF_STEM="${REF_FASTA%.gz}"
    REF_STEM="${REF_STEM%.fasta}"
    REF_STEM="${REF_STEM%.fna}"
    REF_STEM="${REF_STEM%.fa}"
    REF_DICT="$(discover_asset "${REF_STEM}.dict" "${REF_FASTA}.dict")"
    [ -n "${REF_DICT}" ] || REF_DICT="${REF_STEM}.dict"
    [ -f "${REF_FAI}" ] || warn "Missing reference index (.fai): ${REF_FAI}"
    if [ "${NEEDS_CALLER_REFS}" = true ] || [ "${WORKFLOW}" = "mosdepth_consensus" ]; then
        [ -f "${REF_DICT}" ] || warn "Missing sequence dictionary (.dict): ${REF_DICT}"
    fi
fi

# Resolve exome target/probes BED (mandatory for calling, consensus-BED, and evaluation modes).
TARGETS_BED="${TARGET_BED_IN}"
if [ -z "${TARGETS_BED}" ] && [ -n "${REF_DIR}" ]; then
    TARGETS_BED="$(discover_asset "${REF_DIR}/targets.bed" "${REF_DIR}/probes.bed")"
fi
BASE_TARGETS_BED="$(base_param_str target_bed targets probes_bed probes)"
if [ -z "${TARGETS_BED}" ] && [ -z "${BASE_TARGETS_BED}" ] && [ -z "${EXTRA_CONFIG}" ] && [ "${INTERACTIVE}" = true ]; then
    read -r -p "Enter path to exome target/probes BED: " TARGETS_BED
    [ -n "${TARGETS_BED}" ] && TARGETS_BED="$(resolve_path "${TARGETS_BED}")" && require_existing_file "Target BED" "${TARGETS_BED}"
fi
if [ "${WORKFLOW}" = "evaluate" ] || [ "${WORKFLOW}" = "mosdepth_consensus" ] || [ "${NEEDS_CALLER_REFS}" = true ]; then
    if [ -z "${TARGETS_BED}" ] && [ -z "${BASE_TARGETS_BED}" ] && [ -z "${EXTRA_CONFIG}" ]; then
        die "Missing required target BED (no silent default). Supply --target-bed, --ref-dir, --params-file, or --extra-config."
    fi
fi

# Locate sibling Picard .interval_list required by GATK-gCNV when running caller workflows.
INTERVAL_LIST="${INTERVAL_LIST_IN}"
if [ -z "${INTERVAL_LIST}" ] && [ "${NEEDS_CALLER_REFS}" = true ] && [ -n "${TARGETS_BED}" ]; then
    TARGET_STEM="${TARGETS_BED%.bed}"
    INTERVAL_LIST="$(discover_asset \
        "${TARGET_STEM}.interval_list" \
        "${REF_DIR:+${REF_DIR}/targets.interval_list}")"
    if [ -z "${INTERVAL_LIST}" ] && [ -z "$(base_param_str interval_list exome_targets)" ] && [ -z "${EXTRA_CONFIG}" ]; then
        warn "No Picard .interval_list found matching ${TARGETS_BED}; leaving interval_list unset (supply --interval-list for GATK-gCNV)."
    fi
fi

# Auto-discover optional caller-specific assets (CNVkit refFlat, CLAMMS BEDs, XHMM params) under --ref-dir.
REFFLAT_FILE="${REFFLAT_IN}"
CLAMMS_MAP="${CLAMMS_MAP_IN}"
CLAMMS_SPEC="${CLAMMS_SPEC_IN}"
XHMM_CONF="${XHMM_CONF_IN}"
if [ "${NEEDS_CALLER_REFS}" = true ] && [ -n "${REF_DIR}" ]; then
    [ -n "${REFFLAT_FILE}" ] || REFFLAT_FILE="$(discover_asset "${REF_DIR}/refFlat.txt")"
    [ -n "${CLAMMS_MAP}" ] || CLAMMS_MAP="$(discover_asset "${REF_DIR}/clamms/mappability.bed")"
    [ -n "${CLAMMS_SPEC}" ] || CLAMMS_SPEC="$(discover_asset "${REF_DIR}/clamms/clamms_special_regions.bed" "${REF_DIR}/clamms/clamms_special_regions.grch38_sorted.bed")"
    [ -n "${XHMM_CONF}" ] || XHMM_CONF="$(discover_asset "${REF_DIR}/xhmm/params.txt")"
fi
if [ "${NEEDS_CALLER_REFS}" = true ] && [ -z "${REFFLAT_FILE}" ] && [ -z "$(base_param_str refflat)" ] && [ -z "${EXTRA_CONFIG}" ] && [ "${INTERACTIVE}" = true ]; then
    read -r -p "Enter path to UCSC refFlat.txt for CNVkit (blank to leave null): " REFFLAT_FILE
    [ -n "${REFFLAT_FILE}" ] && REFFLAT_FILE="$(resolve_path "${REFFLAT_FILE}")" && require_existing_file "refFlat.txt" "${REFFLAT_FILE}"
fi

# Isolate AnnotSV's runtime cache inside OUTDIR so concurrent runs never corrupt shared caches.
ANNOTSV_DIR="${ANNOTSV_DIR_IN}"
ANNOTSV_CACHE_DIR="${OUTDIR}/annotsv_cache"
CLASSIFYCNV_PATH="${CLASSIFYCNV_IN}"

# Auto-discover pre-staged CatBoost calibrator sidecar matching modules/ml/modules-predict.nf.
CALIBRATOR_JSON=""
if [ -n "${PRETRAINED_MODEL}" ]; then
    CALIBRATOR_JSON="$(discover_asset \
        "${PRETRAINED_MODEL%.cbm}.calibration.json" \
        "${PRETRAINED_MODEL}.calibration.json" \
        "$(dirname "${PRETRAINED_MODEL}")/catboost_model.calibration.json")"
fi

# Auto-discover deterministic HPRC pangenome graph index files when --pangenome-dir is provided.
PG_GBZ=""; PG_DIST=""; PG_MIN=""; PG_ZIP=""; PG_REFPATHS=""; PG_REFGAPS=""
if [ -n "${PANGENOME_DIR}" ]; then
    PG_GBZ=$(find "${PANGENOME_DIR}" -maxdepth 1 -name "*.gbz" | LC_ALL=C sort | head -n 1 || true)
    PG_DIST=$(find "${PANGENOME_DIR}" -maxdepth 1 -name "*.dist" | LC_ALL=C sort | head -n 1 || true)
    PG_MIN=$(find "${PANGENOME_DIR}" -maxdepth 1 -name "*.min" | LC_ALL=C sort | head -n 1 || true)
    PG_ZIP=$(find "${PANGENOME_DIR}" -maxdepth 1 -name "*.zipcodes" | LC_ALL=C sort | head -n 1 || true)
    PG_REFPATHS=$(find "${PANGENOME_DIR}" -maxdepth 1 -name "*ref_paths*.txt" | LC_ALL=C sort | head -n 1 || true)
    PG_REFGAPS=$(find "${PANGENOME_DIR}" -maxdepth 1 -name "*refgaps*.bed" | LC_ALL=C sort | head -n 1 || true)
fi
if [ "${ENABLE_PANGENOME}" = true ] && [ -z "${PG_GBZ}" ] && [ -z "${EXTRA_CONFIG}" ]; then
    die "Pangenome alignment enabled but no *.gbz index found. Pass --pangenome-dir DIR (or configure via --extra-config)."
fi

# Step 6: Prepare or auto-infer biological sex metadata for chrX/chrY ploidy-aware CNV calling.
FINAL_SEXINFO=""
if [ "${NEEDS_SEXINFO}" = true ]; then
    echo
    echo -e "${BOLD}Step 6: Sample Biological Sex Metadata${NC}"
    if [ -n "${SEXINFO_FILE}" ]; then
        FINAL_SEXINFO="${SEXINFO_FILE}"
        echo -e "Using supplied sexinfo file: ${GREEN}${FINAL_SEXINFO}${NC}"
    else
        FINAL_SEXINFO="${OUTDIR}/sexinfo.tsv"
        # Reuse existing sexinfo across resumes unless --force-rerun forces re-inference.
        if [ -s "${FINAL_SEXINFO}" ] && [ "${FORCE_RERUN}" = false ]; then
            echo -e "Reusing existing sexinfo file: ${GREEN}${FINAL_SEXINFO}${NC} (pass --force-rerun to regenerate)"
        else
            if ! command -v samtools &>/dev/null; then
                warn "samtools is not in PATH; make_sexinfo.py will fall back to '--default-sex F' for unprobed samples. Load samtools or supply --sexinfo FILE."
            fi
            echo "Auto-inferring biological sex from chrX/chrY coverage via bin/make_sexinfo.py..."
            python3 "${SCRIPT_DIR}/bin/make_sexinfo.py" \
                --samplesheet "${SAMPLESHEET}" \
                --ref-fasta "${REF_FASTA:-${BASE_REF_FASTA}}" \
                --output "${FINAL_SEXINFO}" \
                --default-sex "F"
            echo -e "Generated sex metadata: ${GREEN}${FINAL_SEXINFO}${NC}"
        fi
    fi
fi

# Step 7: Allow interactive selection of the 3-tier caller quality threshold profile.
if [ "${INTERACTIVE}" = true ] && [ "${NEEDS_CALLER_REFS}" = true ]; then
    echo
    echo -e "${BOLD}Step 7: Quality Filtering Profile${NC}"
    echo "1) balanced        [Recommended] - Optimum sensitivity/precision balance (F2 / MCC)"
    echo "2) high_precision                - Stricter per-caller thresholds to minimise false positives"
    echo "3) max_sensitivity               - Permissive thresholds to maximise discovery sensitivity"
    read -r -p "Select [1-3, default 1]: " PROFILE_CHOICE
    case "${PROFILE_CHOICE:-1}" in
        2) PROFILE="high_precision" ;;
        3) PROFILE="max_sensitivity" ;;
        *) PROFILE="balanced" ;;
    esac
fi

# Auto-scale the Nextflow cohort sizing profile by sample count when not explicitly overridden.
if [ -z "${SIZE_PROFILE}" ]; then
    if [ "${TOTAL_SAMPLES}" -le 50 ]; then
        SIZE_PROFILE="small"
    elif [ "${TOTAL_SAMPLES}" -le 300 ]; then
        SIZE_PROFILE="medium"
    elif [ "${TOTAL_SAMPLES}" -le 2000 ]; then
        SIZE_PROFILE="large"
    else
        SIZE_PROFILE="biobank"
    fi
fi

# Compose and deduplicate the final comma-separated Nextflow -profile string in precedence order.
NXF_PROFILE=$(python3 -c 'import sys
exec_p, size_p, qual_p, use_scratch, use_denet = sys.argv[1:]
tokens = [t.strip() for t in exec_p.split(",") if t.strip()]
size_set = {"small", "medium", "large", "biobank"}
if use_scratch == "true":
    tokens.append("scratch")
if use_denet == "true":
    tokens.append("denet")
if size_p and not any(t in size_set for t in tokens):
    tokens.append(size_p)
if qual_p:
    tokens.append(qual_p)
seen, out = set(), []
for t in tokens:
    if t not in seen:
        seen.add(t)
        out.append(t)
print(",".join(out))' "${EXECUTOR_PROFILE}" "${SIZE_PROFILE}" "${PROFILE}" "${USE_SCRATCH}" "${USE_DENET}")

echo -e "Resolved Nextflow profile: ${GREEN}${BOLD}${NXF_PROFILE}${NC}"

# Step 8: Assemble and atomically write the validated Nextflow params JSON via Python.
RUN_OUTDIR="${OUTDIR}/${PROFILE}"
PARAMS_FILE="${OUTDIR}/params-${WORKFLOW}-${PROFILE}.json"
echo
echo -e "${BOLD}Step 8: Writing Configuration File...${NC}"

# Enable the ML stage whenever either a frozen model or supervised training is requested.
SKIP_ML=true
if [ -n "${PRETRAINED_MODEL}" ] || [ "${TRAIN_ML}" = true ]; then
    SKIP_ML=false
fi
RUN_DRAGEN=false
[ "${IS_DRAGEN_WORKFLOW}" = true ] && RUN_DRAGEN=true

# Pass resolved Bash state through L_* environment variables to prevent shell-quoting bugs.

L_WORKFLOW="${WORKFLOW}" \
L_RUN_OUTDIR="${RUN_OUTDIR}" \
L_OUTDIR="${OUTDIR}" \
L_BASE_PARAMS_FILE="${BASE_PARAMS_FILE}" \
L_HAS_EXTRA_CONFIG=$([ -n "${EXTRA_CONFIG}" ] && echo "true" || echo "false") \
L_EXTRA_BIND_PATHS="${EXTRA_BIND_PATHS}" \
L_WORKFLOW="${WORKFLOW}" \
L_WORKFLOW_SET="${WORKFLOW_SET}" \
L_PROFILE_SET="${PROFILE_SET}" \
L_GENOME_BUILD_SET="${GENOME_BUILD_SET}" \
L_MERGER_SET="${MERGER_SET}" \
L_ML_PATHWAY_SET="${ML_PATHWAY_SET}" \
L_MIN_CALLERS_SET="${MIN_CALLERS_SET}" \
L_MAX_AF_SET="${MAX_AF_SET}" \
L_FIPS_SET="${FIPS_SET}" \
L_USE_SCRATCH_SET="${USE_SCRATCH_SET}" \
L_GENERATE_IGV_SET="${GENERATE_IGV_SET}" \
L_SCRIPT_DIR="${SCRIPT_DIR}" \
L_INPUT_DIR="${INPUT_DIR}" \
L_SAMPLESHEET="${SAMPLESHEET}" \
L_IS_CRAM="${IS_CRAM}" \
L_FIPS_STRATEGY="${FIPS_STRATEGY}" \
L_USE_SCRATCH="${USE_SCRATCH}" \
L_MAX_CPUS="${MAX_CPUS}" \
L_MAX_MEMORY="${MAX_MEMORY}" \
L_MAX_QUEUE_SIZE="${MAX_QUEUE_SIZE}" \
L_OFFLINE_SIF_DIR="${OFFLINE_SIF_DIR}" \
L_GENOME_BUILD="${GENOME_BUILD}" \
L_REF_FASTA="${REF_FASTA}" \
L_REF_FAI="${REF_FAI}" \
L_REF_DICT="${REF_DICT}" \
L_TARGETS_BED="${TARGETS_BED}" \
L_INTERVAL_LIST="${INTERVAL_LIST}" \
L_REFFLAT_FILE="${REFFLAT_FILE}" \
L_CLAMMS_MAP="${CLAMMS_MAP}" \
L_CLAMMS_SPEC="${CLAMMS_SPEC}" \
L_FINAL_SEXINFO="${FINAL_SEXINFO}" \
L_XHMM_CONF="${XHMM_CONF}" \
L_ANNOTSV_DIR="${ANNOTSV_DIR}" \
L_ANNOTSV_CACHE_DIR="${ANNOTSV_CACHE_DIR}" \
L_CLASSIFYCNV_PATH="${CLASSIFYCNV_PATH}" \
L_CONSENSUS_BED="${CONSENSUS_BED}" \
L_SAMPLE_QC_PENALTIES="${SAMPLE_QC_PENALTIES}" \
L_CONTROL_SAMPLES="${CONTROL_SAMPLES}" \
L_PEDIGREE_FILE="${PEDIGREE_FILE}" \
L_MAX_AF="${MAX_AF}" \
L_PROFILE="${PROFILE}" \
L_MERGER_MODE="${MERGER_MODE}" \
L_ML_PATHWAY="${ML_PATHWAY}" \
L_MIN_CALLERS="${MIN_CALLERS}" \
L_SKIP_ML="${SKIP_ML}" \
L_PRETRAINED_MODEL="${PRETRAINED_MODEL}" \
L_CALIBRATOR_JSON="${CALIBRATOR_JSON}" \
L_TRUTH_BED="${TRUTH_BED}" \
L_VCF_DIR="${VCF_DIR}" \
L_EVAL_CALLER="${EVAL_CALLER}" \
L_ENABLE_PANGENOME="${ENABLE_PANGENOME}" \
L_PG_GBZ="${PG_GBZ}" \
L_PG_DIST="${PG_DIST}" \
L_PG_MIN="${PG_MIN}" \
L_PG_ZIP="${PG_ZIP}" \
L_PG_REFPATHS="${PG_REFPATHS}" \
L_PG_REFGAPS="${PG_REFGAPS}" \
L_RUN_DRAGEN="${RUN_DRAGEN}" \
L_ICAV2_PROJECT_ID="${ICAV2_PROJECT_ID}" \
L_ICAV2_UPLOAD_PATH="${ICAV2_UPLOAD_PATH}" \
L_GENERATE_IGV="${GENERATE_IGV}" \
L_PARAMS_FILE="${PARAMS_FILE}" \
python3 - << 'PYEOF'
import json
import os
import tempfile

env = os.environ
def s_or_none(k):
    """Return a stripped environment string value or None when unset/blank."""
    v = env.get(k, "").strip()
    return v if v else None

def as_bool(k):
    """Parse a shell boolean environment flag ('true'/'false') into Python bool."""
    return env.get(k, "false").lower() == "true"

# Load optional base site/preset JSON so institutional presets stay outside launch.sh.
base_file = env.get("L_BASE_PARAMS_FILE", "").strip()
has_base = bool(base_file)
has_extra_cfg = as_bool("L_HAS_EXTRA_CONFIG")
cfg = {}
if has_base:
    with open(base_file, "r", encoding="utf-8") as bfh:
        cfg = json.load(bfh)

# Derive Apptainer/Singularity bind mounts strictly from resolved inputs, outputs, repo,
# any preset bind_paths, and explicit --bind-paths (zero hardcoded institutional roots).
bind_cands = []
if isinstance(cfg.get("bind_paths"), str):
    bind_cands.extend(p.strip() for p in cfg["bind_paths"].split(",") if p.strip())
# Include parent directories of every resolved input/reference asset so containers can read them.
bind_cands.extend([
    env.get("L_INPUT_DIR", ""),
    env.get("L_OUTDIR", ""),
    env.get("L_SCRIPT_DIR", ""),
    env.get("L_VCF_DIR", ""),
    env.get("L_OFFLINE_SIF_DIR", ""),
    env.get("L_ANNOTSV_DIR", ""),
    os.path.dirname(env.get("L_SAMPLESHEET", "")),
    os.path.dirname(env.get("L_REF_FASTA", "")),
    os.path.dirname(env.get("L_TARGETS_BED", "")),
    os.path.dirname(env.get("L_INTERVAL_LIST", "")),
    os.path.dirname(env.get("L_REFFLAT_FILE", "")),
    os.path.dirname(env.get("L_CLAMMS_MAP", "")),
    os.path.dirname(env.get("L_CLAMMS_SPEC", "")),
    os.path.dirname(env.get("L_XHMM_CONF", "")),
    os.path.dirname(env.get("L_CLASSIFYCNV_PATH", "")),
    os.path.dirname(env.get("L_FINAL_SEXINFO", "")),
    os.path.dirname(env.get("L_PRETRAINED_MODEL", "")),
    os.path.dirname(env.get("L_CONSENSUS_BED", "")),
    os.path.dirname(env.get("L_SAMPLE_QC_PENALTIES", "")),
    os.path.dirname(env.get("L_CONTROL_SAMPLES", "")),
    os.path.dirname(env.get("L_PEDIGREE_FILE", "")),
    os.path.dirname(env.get("L_TRUTH_BED", "")),
    os.path.dirname(env.get("L_PG_GBZ", "")),
])
extra_binds = [p.strip() for p in env.get("L_EXTRA_BIND_PATHS", "").split(",") if p.strip()]
bind_cands.extend(extra_binds)
# Deduplicate bind paths in order while retaining explicit user overrides and existing dirs.
binds = []
seen = set()
for d in bind_cands:
    if d and d not in seen and (d in extra_binds or os.path.isdir(d) or (has_base and d in str(cfg.get("bind_paths", "")).split(","))):
        seen.add(d)
        binds.append(d)

def set_opt(key, val, explicit=False):
    """Write explicit non-None values; emit JSON null only in standalone mode (no --params-file / -c)."""
    if val is not None:
        cfg[key] = val
    elif explicit:
        cfg[key] = None
    elif not has_base and not has_extra_cfg:
        cfg[key] = None

def set_default(key, val, was_explicit):
    """Apply a default parameter unless an external base preset already defines it."""
    if was_explicit or not has_base or key not in cfg:
        cfg[key] = val

# Populate core workflow, execution, container bind-path, and genome build parameters.
wf = env["L_WORKFLOW"]
cfg["workflow"] = wf
cfg["outdir"] = env["L_RUN_OUTDIR"]
set_default("publish_dir_mode", "copy", False)
set_default("fips_strategy", env["L_FIPS_STRATEGY"], as_bool("L_FIPS_SET"))
set_default("use_scratch", as_bool("L_USE_SCRATCH"), as_bool("L_USE_SCRATCH_SET"))
cfg["bind_paths"] = ",".join(binds)
set_default("genome_build", env["L_GENOME_BUILD"], as_bool("L_GENOME_BUILD_SET"))
set_default("build", env["L_GENOME_BUILD"], as_bool("L_GENOME_BUILD_SET"))
set_default("runOptions", "", False)

# Populate all synonymous reference and annotation keys expected across Nextflow modules.
for k, ek in [
    ("ref", "L_REF_FASTA"),
    ("fasta", "L_REF_FASTA"),
    ("fai", "L_REF_FAI"),
    ("dict", "L_REF_DICT"),
    ("targets", "L_TARGETS_BED"),
    ("target_bed", "L_TARGETS_BED"),
    ("probes", "L_TARGETS_BED"),
    ("probes_bed", "L_TARGETS_BED"),
    ("standard_bed", "L_TARGETS_BED"),
    ("exome_targets", "L_INTERVAL_LIST"),
    ("interval_list", "L_INTERVAL_LIST"),
    ("refflat", "L_REFFLAT_FILE"),
    ("mappability", "L_CLAMMS_MAP"),
    ("special_reg", "L_CLAMMS_SPEC"),
    ("sexinfo", "L_FINAL_SEXINFO"),
    ("xhmm_conf", "L_XHMM_CONF"),
    ("consensus_bed", "L_CONSENSUS_BED"),
    ("sample_qc_penalties", "L_SAMPLE_QC_PENALTIES"),
    ("control_samples", "L_CONTROL_SAMPLES"),
    ("pedigree", "L_PEDIGREE_FILE"),
    ("annotsv_db", "L_ANNOTSV_DIR"),
    ("classifycnv_path", "L_CLASSIFYCNV_PATH"),
]:
    set_opt(k, s_or_none(ek))

# Populate caller, merger, IAF, annotation, refinement, and ML pipeline toggles.
set_default("annotsv_cache_dir", env["L_ANNOTSV_CACHE_DIR"], False)
set_default("annotsv_version", "3.5.10", False)
if not has_base and not has_extra_cfg:
    cfg["total_samples"] = None
set_default("max_af", float(env["L_MAX_AF"]), as_bool("L_MAX_AF_SET"))
set_default("filter_profile", env["L_PROFILE"], as_bool("L_PROFILE_SET"))
set_default("merger", env["L_MERGER_MODE"], as_bool("L_MERGER_SET"))
set_default("merger_mode", env["L_MERGER_MODE"], as_bool("L_MERGER_SET"))
set_default("min_callers_per_sample", int(env["L_MIN_CALLERS"]), as_bool("L_MIN_CALLERS_SET"))
set_default("enable_probe_length_harmonisation", True, False)
set_default("ml_pathway", env["L_ML_PATHWAY"], as_bool("L_ML_PATHWAY_SET"))
set_default("run_dragen", as_bool("L_RUN_DRAGEN"), as_bool("L_WORKFLOW_SET"))
set_default("enable_dragen", as_bool("L_RUN_DRAGEN"), as_bool("L_WORKFLOW_SET"))
set_default("run_svaba", wf in ("local", "diagnostic", "full", "full_with_dragen"), False)
set_default("run_refinement", wf in ("local", "diagnostic", "full", "full_with_dragen"), False)
set_default("generate_igv_reports", as_bool("L_GENERATE_IGV"), as_bool("L_GENERATE_IGV_SET"))
set_default("skip_cohort_merge", False, False)
set_default("skip_af_filtering", False, False)
set_default("skip_annotation", False, False)
set_default("skip_acmg_stratification", False, False)
set_default("skip_ml_training", as_bool("L_SKIP_ML"), not as_bool("L_SKIP_ML"))
set_default("enable_pangenome_realign", as_bool("L_ENABLE_PANGENOME"), as_bool("L_ENABLE_PANGENOME"))

# Set the active samplesheet key (CRAM vs BAM) and clear the conflicting key from any preset.
if env.get("L_SAMPLESHEET"):
    key = "samplesheet_crams" if as_bool("L_IS_CRAM") else "samplesheet_bams"
    other = "samplesheet_bams" if key == "samplesheet_crams" else "samplesheet_crams"
    cfg[key] = env["L_SAMPLESHEET"]
    cfg.pop(other, None)
# Attach workflow-specific parameters for standalone QC, evaluation, resource caps, ML, pangenome, and ICAv2.
if wf == "qc":
    cfg["input_dir"] = env["L_INPUT_DIR"]
    cfg["output_dir"] = env["L_RUN_OUTDIR"]
    set_opt("ref_genome", s_or_none("L_REF_FASTA"))
    set_default("mapq_threshold", 20, False)
    set_default("threads", 4, False)
if wf == "evaluate":
    cfg["vcf_dir"] = env["L_VCF_DIR"]
    cfg["caller"] = env["L_EVAL_CALLER"]
if s_or_none("L_TRUTH_BED"):
    cfg["truth_bed"] = env["L_TRUTH_BED"]
if s_or_none("L_MAX_CPUS"):
    cfg["max_cpus"] = int(env["L_MAX_CPUS"])
if s_or_none("L_MAX_MEMORY"):
    cfg["max_memory"] = env["L_MAX_MEMORY"]
if s_or_none("L_MAX_QUEUE_SIZE"):
    cfg["max_queue_size"] = int(env["L_MAX_QUEUE_SIZE"])
if s_or_none("L_OFFLINE_SIF_DIR"):
    cfg["offline_sif_dir"] = env["L_OFFLINE_SIF_DIR"]
if s_or_none("L_PRETRAINED_MODEL"):
    cfg["catboost_pretrained_model"] = env["L_PRETRAINED_MODEL"]
    cfg["catboost_threshold"] = 0.50
    if s_or_none("L_CALIBRATOR_JSON"):
        cfg["catboost_calibrator_json"] = env["L_CALIBRATOR_JSON"]
if s_or_none("L_PG_GBZ"):
    cfg["pangenome_gbz"] = env["L_PG_GBZ"]
    cfg["pangenome_dist"] = s_or_none("L_PG_DIST")
    cfg["pangenome_min"] = s_or_none("L_PG_MIN")
    cfg["pangenome_zipcodes"] = s_or_none("L_PG_ZIP")
    cfg["pangenome_ref_paths"] = s_or_none("L_PG_REFPATHS")
    cfg["pangenome_add_graph_aln"] = True
    cfg["pangenome_output_format"] = "bam"
if s_or_none("L_PG_REFGAPS"):
    cfg["pangenome_refgaps_bed"] = env["L_PG_REFGAPS"]
    cfg["catboost_exclude_pangenome_features"] = False
if s_or_none("L_ICAV2_PROJECT_ID"):
    cfg["projectId"] = env["L_ICAV2_PROJECT_ID"]
if s_or_none("L_ICAV2_UPLOAD_PATH"):
    cfg["cramFilePairsUploadPath"] = env["L_ICAV2_UPLOAD_PATH"]

# Atomically write the JSON parameters file via a sibling temporary file and os.replace.
target = env["L_PARAMS_FILE"]
fd, tmp = tempfile.mkstemp(prefix=".params.", suffix=".tmp", dir=os.path.dirname(target))
try:
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=4)
        fh.write("\n")
    os.replace(tmp, target)
except Exception:
    if os.path.exists(tmp):
        os.unlink(tmp)
    raise
PYEOF
echo -e "Saved parameters: ${GREEN}${PARAMS_FILE}${NC}"

# Step 9: Run pre-flight validation on the generated params JSON unless --skip-preflight was given.
if [ "${SKIP_PREFLIGHT}" = false ]; then
    echo
    echo -e "${BOLD}Step 9: Running Pre-flight Diagnostic Audit...${NC}"
    if ! python3 "${SCRIPT_DIR}/bin/validate_run.py" --params "${PARAMS_FILE}"; then
        die "Critical pre-flight validation failure. Resolve the errors above (or inspect ${PARAMS_FILE})."
    fi
fi

# Step 10: Select the execution mode interactively if not already supplied on the command line.
if [ -z "${EXEC_MODE}" ]; then
    [ "${INTERACTIVE}" = true ] || die "Specify an execution mode: --batch, --generate-sbatch, --local, or --validate-only."
    echo
    echo -e "${BOLD}Step 10: Execution Mode${NC}"
    echo "1) Submit to SLURM cluster (checkpointed & resumable) [Default]"
    echo "2) Write checkpointed run_pipeline.sbatch without submitting"
    echo "3) Run directly in foreground terminal (isolated under ${OUTDIR})"
    echo "4) Validate only (save configs and exit)"
    read -r -p "Select [1-4, default 1]: " LAUNCH_CHOICE
    case "${LAUNCH_CHOICE:-1}" in
        2) EXEC_MODE="generate_sbatch" ;;
        3) EXEC_MODE="local" ;;
        4) EXEC_MODE="validate_only" ;;
        *) EXEC_MODE="batch" ;;
    esac
fi

# Emit an executable, flock-guarded, SIGTERM self-requeueing SLURM batch script atomically.
write_sbatch_script() {
    local out_script="$1"
    # Emit an optional #SBATCH --nice directive only when --nice was explicitly requested.
    local nice_line=""
    [ -n "${SLURM_NICE}" ] && nice_line="#SBATCH --nice=${SLURM_NICE}"
    # Single-quote all path and profile values safely before interpolating into the batch template.
    local q_script_dir q_outdir q_run_outdir q_params q_profile q_workflow q_extra_cfg q_force
    q_script_dir="$(sh_quote "${SCRIPT_DIR}")"
    q_outdir="$(sh_quote "${OUTDIR}")"
    q_run_outdir="$(sh_quote "${RUN_OUTDIR}")"
    q_params="$(sh_quote "${PARAMS_FILE}")"
    q_profile="$(sh_quote "${NXF_PROFILE}")"
    q_workflow="$(sh_quote "${WORKFLOW}")"
    q_extra_cfg="$(sh_quote "${EXTRA_CONFIG}")"
    q_force=$([ "${FORCE_RERUN}" = true ] && echo "1" || echo "0")

    local tmp_sb
    tmp_sb="$(mktemp "${OUTDIR}/.run_pipeline.sbatch.tmp.XXXXXX")"
    cat << SBATCH_EOF > "${tmp_sb}"
#!/usr/bin/env bash
#SBATCH --job-name=cnv-${WORKFLOW}
#SBATCH --output=${OUTDIR}/slurm-%x-%j.out
#SBATCH --error=${OUTDIR}/slurm-%x-%j.err
#SBATCH --partition=${SLURM_PARTITION}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${SLURM_CPUS}
#SBATCH --mem=${SLURM_MEM}
#SBATCH --time=${SLURM_TIME}
${nice_line}
#SBATCH --requeue
#SBATCH --signal=B:TERM@300

set -euo pipefail

SCRIPT_DIR=${q_script_dir}
OUTDIR=${q_outdir}
RUN_OUTDIR=${q_run_outdir}
PARAMS_FILE=${q_params}
WORKFLOW=${q_workflow}
NXF_PROFILE=${q_profile}
EXTRA_CONFIG=${q_extra_cfg}
export FORCE_RERUN="\${FORCE_RERUN:-${q_force}}"

mkdir -p "\${OUTDIR}" "\${OUTDIR}/.nxf_home" "\${OUTDIR}/checkpoints" "\${OUTDIR}/work" "\${RUN_OUTDIR}"

if [ -f "\${SCRIPT_DIR}/bin/lib/slurm_checkpoint.sh" ]; then
    # shellcheck disable=SC1091
    source "\${SCRIPT_DIR}/bin/lib/slurm_checkpoint.sh"
    ckpt_init "\${OUTDIR}/checkpoints" "cnv_\${WORKFLOW}_${PROFILE}" "${MAX_RESTARTS}" 240
    ckpt_guard_done "\${OUTDIR}/.\${WORKFLOW}_${PROFILE}.done" "\${RUN_OUTDIR}"
fi

if [ -f /etc/profile.d/modules.sh ]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
export PAGER=cat
if command -v module &>/dev/null; then
    module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 2>/dev/null || true
fi
command -v nextflow &>/dev/null || { echo "ERROR: nextflow not found in PATH." >&2; exit 127; }

export NXF_HOME="\${OUTDIR}/.nxf_home"
export NXF_OPTS="\${NXF_OPTS:--Xms4g -Xmx20g -Djdk.lang.Process.launchMechanism=VFORK}"
if [ -n "\${NXF_APPTAINER_CACHEDIR:-\${NXF_SINGULARITY_CACHEDIR:-}}" ]; then
    export NXF_APPTAINER_CACHEDIR="\${NXF_APPTAINER_CACHEDIR:-\${NXF_SINGULARITY_CACHEDIR}}"
    export NXF_SINGULARITY_CACHEDIR="\${NXF_SINGULARITY_CACHEDIR:-\${NXF_APPTAINER_CACHEDIR}}"
fi
export NXF_ANSI_LOG=false

cd "\${OUTDIR}"
type ckpt_check_nxf_lock >/dev/null 2>&1 && ckpt_check_nxf_lock "\${OUTDIR}"

RUN_CMD=(
    nextflow -log "\${OUTDIR}/nextflow_\${WORKFLOW}_${PROFILE}.log"
    run "\${SCRIPT_DIR}/main.nf"
    -profile "\${NXF_PROFILE}"
    -params-file "\${PARAMS_FILE}"
    --workflow "\${WORKFLOW}"
    --outdir "\${RUN_OUTDIR}"
    -w "\${OUTDIR}/work"
    -resume
)
[ -n "\${EXTRA_CONFIG}" ] && RUN_CMD+=(-c "\${EXTRA_CONFIG}")

if type ckpt_exec >/dev/null 2>&1; then
    ckpt_exec "\${RUN_CMD[@]}"
    ckpt_mark "\${OUTDIR}/.\${WORKFLOW}_${PROFILE}.done" "workflow=\${WORKFLOW}"
else
    "\${RUN_CMD[@]}"
fi

echo "Pipeline completed successfully at \$(date)"
if [ -f "\${SCRIPT_DIR}/bin/summarize_results.py" ]; then
    python3 "\${SCRIPT_DIR}/bin/summarize_results.py" --results-dir "\${RUN_OUTDIR}" || true
fi
SBATCH_EOF
    # Strip the blank placeholder line inside the #SBATCH header block when --nice is unset.
    if [ -z "${SLURM_NICE}" ]; then
        sed -i '1,14{/^$/d;}' "${tmp_sb}"
    fi
    chmod 0755 "${tmp_sb}"
    mv -f "${tmp_sb}" "${out_script}"
}

# Execute the chosen dispatch branch: validate-only, generate-sbatch, foreground local, or SLURM batch.
case "${EXEC_MODE}" in
    validate_only)
        # Print generated artefact paths and an exact isolated Nextflow command without launching.
        echo
        echo -e "${GREEN}Configuration and validation complete.${NC}"
        echo -e "  Parameters:  ${PARAMS_FILE}"
        [ -n "${SAMPLESHEET}" ] && echo -e "  Samplesheet: ${SAMPLESHEET}"
        [ -n "${FINAL_SEXINFO}" ] && echo -e "  Sex Info:    ${FINAL_SEXINFO}"
        echo -e "  Profile:     ${NXF_PROFILE}"
        echo "To execute manually (isolated inside ${OUTDIR}):"
        echo "  cd $(printf '%q' "${OUTDIR}") && nextflow run $(printf '%q' "${SCRIPT_DIR}/main.nf") -profile $(printf '%q' "${NXF_PROFILE}") -params-file $(printf '%q' "${PARAMS_FILE}") -w $(printf '%q' "${OUTDIR}/work") -resume"
        exit 0
        ;;

    generate_sbatch)
        # Write run_pipeline.sbatch for inspection or delayed submission without calling sbatch.
        SBATCH_SCRIPT="${OUTDIR}/run_pipeline.sbatch"
        write_sbatch_script "${SBATCH_SCRIPT}"
        echo
        echo -e "${GREEN}Generated checkpointed SLURM script:${NC} ${SBATCH_SCRIPT}"
        echo "Submit with: sbatch $(printf '%q' "${SBATCH_SCRIPT}")"
        exit 0
        ;;

    local)
        # Run Nextflow in the foreground with isolated NXF_HOME and VFORK JVM launch to prevent OOM forks.
        command -v nextflow &>/dev/null || die "Nextflow is not installed or not in PATH."
        mkdir -p "${OUTDIR}/.nxf_home" "${OUTDIR}/work" "${RUN_OUTDIR}"
        export NXF_HOME="${OUTDIR}/.nxf_home"
        export NXF_OPTS="${NXF_OPTS:--Xms4g -Xmx20g -Djdk.lang.Process.launchMechanism=VFORK}"
        echo
        echo -e "${CYAN}Launching Nextflow in foreground (isolated inside ${OUTDIR})...${NC}"
        cd "${OUTDIR}"
        LOCAL_CMD=(
            nextflow -log "${OUTDIR}/nextflow_${WORKFLOW}_${PROFILE}.log"
            run "${SCRIPT_DIR}/main.nf"
            -profile "${NXF_PROFILE}"
            -params-file "${PARAMS_FILE}"
            --workflow "${WORKFLOW}"
            --outdir "${RUN_OUTDIR}"
            -w "${OUTDIR}/work"
            -resume
        )
        [ -n "${EXTRA_CONFIG}" ] && LOCAL_CMD+=(-c "${EXTRA_CONFIG}")
        "${LOCAL_CMD[@]}"
        ;;

    batch)
        # Materialise run_pipeline.sbatch, submit via sbatch --parsable, and record the job ID receipt.
        command -v sbatch &>/dev/null || die "sbatch not found in PATH. Use --local or --generate-sbatch instead."
        SBATCH_SCRIPT="${OUTDIR}/run_pipeline.sbatch"
        write_sbatch_script "${SBATCH_SCRIPT}"
        echo
        echo -e "${CYAN}Submitting checkpointed job to SLURM...${NC}"
        JOB_ID="$(sbatch --parsable "${SBATCH_SCRIPT}")"
        printf 'job_id=%s\nsubmitted_at=%s\nscript=%s\nparams=%s\nprofile=%s\n' \
            "${JOB_ID}" "$(date -Iseconds)" "${SBATCH_SCRIPT}" "${PARAMS_FILE}" "${NXF_PROFILE}" \
            > "${OUTDIR}/SUBMITTED_JOB_ID.txt"
        echo -e "${GREEN}${BOLD}Submitted SLURM job ${JOB_ID}${NC}"
        echo "  Status:    ${SCRIPT_DIR}/launch.sh --status ${RUN_OUTDIR}"
        echo "  Queue:     squeue -j ${JOB_ID}"
        echo "  Logs:      tail -f ${OUTDIR}/slurm-cnv-${WORKFLOW}-${JOB_ID}.out"
        echo "  Debug:     ${SCRIPT_DIR}/launch.sh --debug ${OUTDIR}/work"
        echo "  Summarize: ${SCRIPT_DIR}/launch.sh --summary ${RUN_OUTDIR}"
        ;;
esac
