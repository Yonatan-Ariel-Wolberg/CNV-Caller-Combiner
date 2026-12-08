#!/usr/bin/env bash
# ==============================================================================
# launch.sh
#
# Production & Beginner-Friendly Unified Launcher for CNV-Caller-Combiner.
# Supports all workflows (local, cloud, hybrid, evaluate) and execution profiles
# (wits, standard, docker, singularity, apptainer).
#
# Modes:
#   1. Interactive Guided Wizard (default when run without arguments)
#   2. Headless CLI Flag Mode (ideal for automated batch scripts and CI)
#
# Key Features:
#   - Universal Workflow Support: local, cloud (ICAv2 DRAGEN), hybrid, evaluate
#   - Profile-Agnostic: works across cluster (wits, slurm) and local/container engines
#   - Reference Harmonization: handles hg38 and GRCh38 builds seamlessly
#   - Auto-Generated Samplesheets & Biological Sex Info (via chrX/chrY coverage)
#   - Pre-flight Diagnostic Auditing before job submission
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

# Color formatting
GREEN='\033[0;32m'
CYAN='\033[0;36m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
BOLD='\033[1m'
NC='\033[0m'

# Defaults
INPUT_DIR=""
OUTDIR=""
WORKFLOW="local"
PROFILE="balanced"
EXECUTOR_PROFILE=""
SEXINFO_FILE=""
REF_DIR=""
GENOME_BUILD="GRCh38"
GENERATE_IGV=false
EXEC_MODE=""
FIPS_STRATEGY="auto"
MAX_CPUS=""
MAX_MEMORY=""
USE_SCRATCH=false
OFFLINE_SIF_DIR=""

# Auto-detect executor environment default
if [ -d "/dataG/ddd" ] && command -v sbatch &>/dev/null; then
    DEFAULT_EXECUTOR="wits"
elif command -v sbatch &>/dev/null && command -v apptainer &>/dev/null; then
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

print_help() {
    cat << HELP_EOF
CNV-Caller-Combiner Unified Launcher
Usage: ./launch.sh [OPTIONS]

Options:
  -i, --input-dir DIR          Directory containing cohort BAM or CRAM alignment files
  -o, --output-dir DIR         Destination directory for results and intermediate configs
  -w, --workflow MODE          Workflow mode: local (default), cloud, hybrid, evaluate
  -p, --profile PROFILE        Quality profile: balanced (default), high_precision, max_sensitivity
  -e, --executor-profile PROF  Environment profile: wits, slurm, docker, podman, singularity, apptainer, standard
  -b, --build BUILD            Genome build: GRCh38 (default) or hg38
  -s, --sexinfo FILE           Custom sample sex metadata TSV (sample_id, sex). If omitted, auto-inferred.
  -r, --ref-dir DIR            Base directory for references (default checks institutional roots and ./references)
  --fips-strategy MODE         RHEL/Rocky 9 FIPS container strategy: auto (default), env, bind, off
  --max-cpus N                 Upper CPU ceiling per task (clamped via check_max)
  --max-memory SIZE            Upper memory ceiling per task (e.g. 64.GB, 128.GB)
  --use-scratch                Stage I/O-heavy alignment/assembly/gCNV tasks on node-local scratch (\$TMPDIR)
  --offline-sif-dir DIR        Local pre-pulled SIF/IMG cache directory for air-gapped HPC execution
  --batch                      Submit pipeline directly to SLURM cluster scheduler
  --local                      Run Nextflow pipeline directly in foreground terminal
  --summary [DIR]              Display executive summary report for a completed run directory
  --results [DIR]              Alias for --summary
  --status [DIR]               Display live per-phase progress & SLURM queue dashboard (bin/monitor_run.py)
  --debug [WORK_DIR]           Inspect most recent failed task via debug_last_failed.sh
  --diagnose [DIR]             Run automated root-cause failure classifier (bin/diagnose_failure.py)
  --enable-igv                 Generate standalone offline IGV HTML reports per sample
  --validate-only              Perform pre-flight diagnostics and generate configs without running
  -h, --help                   Show this help message and exit

Examples:
  Interactive wizard:
    ./launch.sh

  Headless SLURM submission (balanced local workflow):
    ./launch.sh -i /path/to/cohort_bams -o ./cnv_run -p balanced --batch

  RHEL/Rocky 9 FIPS cluster submission with node-local scratch:
    ./launch.sh -i /path/to/bams -o ./cnv_run --fips-strategy bind --use-scratch --batch

  Inspect results from a completed run:
    ./launch.sh --summary ./cnv_run/balanced
HELP_EOF
    exit 0
}

# Parse CLI arguments
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input-dir) INPUT_DIR="$2"; shift 2 ;;
        -o|--output-dir) OUTDIR="$2"; shift 2 ;;
        -w|--workflow) WORKFLOW="$2"; shift 2 ;;
        -p|--profile|--filter-profile) PROFILE="$2"; shift 2 ;;
        -e|--executor-profile) EXECUTOR_PROFILE="$2"; shift 2 ;;
        -b|--build) GENOME_BUILD="$2"; shift 2 ;;
        -s|--sexinfo) SEXINFO_FILE="$2"; shift 2 ;;
        -r|--ref-dir) REF_DIR="$2"; shift 2 ;;
        --fips-strategy) FIPS_STRATEGY="$2"; shift 2 ;;
        --max-cpus) MAX_CPUS="$2"; shift 2 ;;
        --max-memory) MAX_MEMORY="$2"; shift 2 ;;
        --use-scratch) USE_SCRATCH=true; shift ;;
        --offline-sif-dir) OFFLINE_SIF_DIR="$2"; shift 2 ;;
        --summary|--results)
            RESULTS_TARGET="${2:-}"
            if [ -z "${RESULTS_TARGET}" ] || [[ "${RESULTS_TARGET}" == -* ]]; then
                read -r -p "Enter path to results directory: " RESULTS_TARGET
            fi
            python3 "${SCRIPT_DIR}/bin/summarize_results.py" --results-dir "${RESULTS_TARGET}"
            exit 0
            ;;
        --status)
            STATUS_TARGET="${2:-}"
            if [ -n "${STATUS_TARGET}" ] && [[ "${STATUS_TARGET}" != -* ]]; then
                python3 "${SCRIPT_DIR}/bin/monitor_run.py" --outdir "${STATUS_TARGET}"
            else
                python3 "${SCRIPT_DIR}/bin/monitor_run.py"
            fi
            exit 0
            ;;
        --debug)
            DEBUG_WORK="${2:-work}"
            if [[ "${DEBUG_WORK}" == -* ]]; then
                DEBUG_WORK="work"
            fi
            bash "${SCRIPT_DIR}/debug_last_failed.sh" -w "${DEBUG_WORK}"
            exit 0
            ;;
        --diagnose)
            DIAG_TARGET="${2:-}"
            if [ -n "${DIAG_TARGET}" ] && [[ "${DIAG_TARGET}" != -* ]]; then
                python3 "${SCRIPT_DIR}/bin/diagnose_failure.py" --outdir "${DIAG_TARGET}"
            else
                python3 "${SCRIPT_DIR}/bin/diagnose_failure.py"
            fi
            exit 0
            ;;
        --batch) EXEC_MODE="batch"; shift ;;
        --local) EXEC_MODE="local"; shift ;;
        --validate-only) EXEC_MODE="validate_only"; shift ;;
        --enable-igv) GENERATE_IGV=true; shift ;;
        --skip-igv) GENERATE_IGV=false; shift ;;
        -h|--help) print_help ;;
        *) echo -e "${RED}Unknown option: $1${NC}" >&2; exit 1 ;;
    esac
done

EXECUTOR_PROFILE="${EXECUTOR_PROFILE:-${DEFAULT_EXECUTOR}}"

echo -e "${CYAN}${BOLD}"
echo "========================================================================"
echo "    🧬  CNV-CALLER-COMBINER: UNIFIED PIPELINE LAUNCHER"
echo "========================================================================"
echo -e "${NC}"

# 1. Determine workflow mode
if [ -z "${EXEC_MODE}" ] && [ -z "${INPUT_DIR}" ]; then
    echo -e "${BOLD}Step 1: Pipeline Workflow Selection${NC}"
    echo "1) local   [Default] - Run 6 local callers (GATK gCNV, XHMM, CANOES, CLAMMS, CNVkit, ExomeDepth, SvABA)"
    echo "2) cloud             - Run cloud-based Illumina ICAv2 DRAGEN Germline CNV/SV pipeline"
    echo "3) hybrid            - Run both local callers + ICAv2 DRAGEN cloud and merge all callsets"
    echo "4) evaluate          - Benchmark existing callsets against a truth BED"
    echo "5) summary           - View and summarize results from a completed run"
    read -r -p "Select workflow [1-5, default 1]: " WF_CHOICE
    case "${WF_CHOICE:-1}" in
        2) WORKFLOW="dragen" ;;
        3) WORKFLOW="full_with_dragen" ;;
        4) WORKFLOW="evaluate" ;;
        5)
            read -r -p "Enter path to results directory: " RESULTS_TARGET
            python3 "${SCRIPT_DIR}/bin/summarize_results.py" --results-dir "${RESULTS_TARGET}"
            exit 0
            ;;
        *) WORKFLOW="local" ;;
    esac
fi

# Map legacy/friendly launcher aliases to valid main.nf workflow names
case "${WORKFLOW}" in
    cloud)  WORKFLOW="dragen" ;;
    hybrid) WORKFLOW="full_with_dragen" ;;
esac
echo -e "Selected workflow: ${GREEN}${BOLD}${WORKFLOW}${NC}"

# 2. Input directory
if [ -z "${INPUT_DIR}" ]; then
    echo
    echo -e "${BOLD}Step 2: Input Sequencing Alignments${NC}"
    echo "Enter folder containing cohort BAM or CRAM files:"
    read -r -p "Folder path: " INPUT_DIR
fi

if [ ! -d "${INPUT_DIR}" ]; then
    echo -e "${RED}❌ Error: Directory '${INPUT_DIR}' does not exist.${NC}" >&2
    exit 1
fi
INPUT_DIR="$(cd "${INPUT_DIR}" && pwd)"

# 3. Output directory
if [ -z "${OUTDIR}" ]; then
    echo
    echo -e "${BOLD}Step 3: Results Destination${NC}"
    if [ -d "/spaces/${USER}" ]; then
        DEFAULT_OUT="/spaces/${USER}/cnv_${WORKFLOW}_$(date +%Y%m%d_%H%M)"
    else
        DEFAULT_OUT="${PWD}/cnv_${WORKFLOW}_$(date +%Y%m%d_%H%M)"
    fi
    read -r -p "Output folder [Default: ${DEFAULT_OUT}]: " OUTDIR
    OUTDIR="${OUTDIR:-${DEFAULT_OUT}}"
fi
mkdir -p "${OUTDIR}"
OUTDIR="$(cd "${OUTDIR}" && pwd)"

# 4. Create samplesheet
echo
echo -e "${BOLD}Step 4: Creating and Validating Samplesheet...${NC}"
SAMPLESHEET="${OUTDIR}/samplesheet.tsv"
python3 "${SCRIPT_DIR}/bin/make_samplesheet.py" \
    --input-dir "${INPUT_DIR}" \
    --output "${SAMPLESHEET}"

TOTAL_SAMPLES=$(tail -n +2 "${SAMPLESHEET}" | wc -l)
if [ "${TOTAL_SAMPLES}" -eq 0 ]; then
    echo -e "${RED}❌ Error: No valid BAM/CRAM alignment pairs found in ${INPUT_DIR}.${NC}" >&2
    exit 1
fi
echo -e "Found ${GREEN}${TOTAL_SAMPLES} alignment samples${NC} in ${INPUT_DIR}"

IS_CRAM=false
if head -n 1 "${SAMPLESHEET}" | grep -qi "CRAM"; then
    IS_CRAM=true
fi

# 5. Reference Bundle Discovery (Supporting both hg38 and GRCh38; discovered before sexinfo so CRAMs have --ref-fasta)
echo
echo -e "${BOLD}Step 5: Reference Discovery (${GENOME_BUILD})...${NC}"
WITS_REF="/dataG/ddd/data/resources/hg38/GRCh38_full_analysis_set_plus_decoy_hla.fa"
LOCAL_REF="${SCRIPT_DIR}/references/fasta/Homo_sapiens_assembly38.fasta"

if [ -n "${REF_DIR}" ] && [ -d "${REF_DIR}" ]; then
    REF_FASTA=$(find "${REF_DIR}" -maxdepth 2 \( -name "*.fa" -o -name "*.fasta" \) | head -n 1 || true)
elif [ -f "${WITS_REF}" ]; then
    REF_FASTA="${WITS_REF}"
elif [ -f "${LOCAL_REF}" ]; then
    REF_FASTA="${LOCAL_REF}"
else
    REF_FASTA=""
fi

if [ -z "${REF_FASTA}" ] || [ ! -f "${REF_FASTA}" ]; then
    echo -e "${YELLOW}⚠️  Standard reference FASTA not detected automatically.${NC}"
    echo "Run '${BOLD}./bin/setup_reference_bundle.sh${NC}' to stage standard reference assets."
    if [ -z "${EXEC_MODE}" ]; then
        read -r -p "Enter path to reference FASTA: " REF_FASTA
    else
        echo -e "${RED}❌ Missing required reference FASTA. Provide via --ref-dir or stage references first.${NC}" >&2
        exit 1
    fi
fi

REF_FAI="${REF_FASTA}.fai"
REF_DICT="${REF_FASTA%.*}.dict"

discover_asset() {
    for cand in "$@"; do
        if [ -n "${cand}" ] && [ -e "${cand}" ]; then
            echo "${cand}"
            return 0
        fi
    done
    echo ""
}

TARGETS_BED=$(discover_asset \
    "${REF_DIR:+${REF_DIR}/targets.bed}" \
    "${REF_DIR:+${REF_DIR}/probes.bed}" \
    "/dataG/ddd/data/resources/canoes/probes_sanger.bed" \
    "${SCRIPT_DIR}/references/targets.bed")
if [ -z "${TARGETS_BED}" ] && [ -z "${EXEC_MODE}" ]; then
    read -r -p "Enter path to exome target/probes BED: " TARGETS_BED
fi

INTERVAL_LIST=$(discover_asset \
    "${REF_DIR:+${REF_DIR}/targets.interval_list}" \
    "/dataG/ddd/data/resources/clamms/probes_sanger.interval_list" \
    "${SCRIPT_DIR}/references/targets.interval_list" \
    "${TARGETS_BED}")

REFFLAT_FILE=$(discover_asset \
    "${REF_DIR:+${REF_DIR}/refFlat.txt}" \
    "/dataG/ddd/data/resources/cnvkit/refFlat.txt" \
    "${SCRIPT_DIR}/references/refFlat.txt")
if [ -z "${REFFLAT_FILE}" ] && [ -z "${EXEC_MODE}" ]; then
    read -r -p "Enter path to UCSC refFlat.txt for CNVkit (or leave blank if skipping CNVkit): " REFFLAT_FILE
fi

CLAMMS_MAP=$(discover_asset \
    "${REF_DIR:+${REF_DIR}/clamms/mappability.bed}" \
    "/dataG/ddd/data/resources/clamms/mappability.bed" \
    "${SCRIPT_DIR}/references/clamms/mappability.bed")
CLAMMS_SPEC=$(discover_asset \
    "${REF_DIR:+${REF_DIR}/clamms/clamms_special_regions.bed}" \
    "/dataG/ddd/data/resources/clamms/clamms_special_regions.grch38_sorted.bed" \
    "${SCRIPT_DIR}/references/clamms/clamms_special_regions.bed")
XHMM_CONF=$(discover_asset \
    "${REF_DIR:+${REF_DIR}/xhmm/params.txt}" \
    "/dataG/ddd/data/resources/xhmm/params.txt" \
    "${SCRIPT_DIR}/references/xhmm/params.txt" \
    "${SCRIPT_DIR}/params/xhmm.conf")

ANNOTSV_DIR=""
if [ -d "${SCRIPT_DIR}/annotsv_db/AnnotSV_annotations/share/AnnotSV" ]; then
    ANNOTSV_DIR="${SCRIPT_DIR}/annotsv_db/AnnotSV_annotations/share/AnnotSV"
fi
ANNOTSV_CACHE_DIR="${OUTDIR}/annotsv_cache"

# 6. Sexinfo handling (passes --ref-fasta so CRAM cohorts infer biological sex accurately)
echo
echo -e "${BOLD}Step 6: Sample Biological Sex Metadata${NC}"
if [ -n "${SEXINFO_FILE}" ] && [ -f "${SEXINFO_FILE}" ]; then
    FINAL_SEXINFO="${SEXINFO_FILE}"
    echo -e "Using provided sexinfo file: ${GREEN}${FINAL_SEXINFO}${NC}"
else
    FINAL_SEXINFO="${OUTDIR}/sexinfo.tsv"
    echo "Auto-inferring sample biological sex from chrX/chrY coverage via bin/make_sexinfo.py..."
    python3 "${SCRIPT_DIR}/bin/make_sexinfo.py" \
        --samplesheet "${SAMPLESHEET}" \
        --ref-fasta "${REF_FASTA}" \
        --output "${FINAL_SEXINFO}" \
        --default-sex "F"
    echo -e "Generated sex metadata: ${GREEN}${FINAL_SEXINFO}${NC}"
fi

# 7. Quality Profile Selection
if [ -z "${EXEC_MODE}" ]; then
    echo
    echo -e "${BOLD}Step 7: Quality Filtering Profile${NC}"
    echo "1) Balanced [Recommended]   - Optimum sensitivity and precision (F1-score maximized)"
    echo "2) High Precision           - Minimal false positives (strict caller intersection)"
    echo "3) Max Sensitivity          - Maximum discovery of subtle/low-frequency CNVs"
    read -r -p "Select [1-3, default 1]: " PROFILE_CHOICE
    PROFILE_CHOICE="${PROFILE_CHOICE:-1}"
    case "${PROFILE_CHOICE}" in
        2) PROFILE="high_precision" ;;
        3) PROFILE="max_sensitivity" ;;
        *) PROFILE="balanced" ;;
    esac
fi
echo -e "Active profile: ${GREEN}${BOLD}${PROFILE}${NC}"

# 8. Generate params JSON (portable auto-detected bind paths; zero hardcoded institutional defaults)
PARAMS_FILE="${OUTDIR}/params-${WORKFLOW}-${PROFILE}.json"
echo
echo -e "${BOLD}Step 8: Generating Configuration File...${NC}"

DETECTED_BINDS=()
for candidate_dir in "${INPUT_DIR}" "${OUTDIR}" "$(dirname "${REF_FASTA}")" "/spaces" "/dataG" "/dataB"; do
    if [ -n "${candidate_dir}" ] && [ -d "${candidate_dir}" ]; then
        already=false
        for existing in "${DETECTED_BINDS[@]:-}"; do
            [ "${existing}" = "${candidate_dir}" ] && already=true && break
        done
        [ "${already}" = false ] && DETECTED_BINDS+=("${candidate_dir}")
    fi
done
PORTABLE_BIND_PATHS=$(IFS=,; echo "${DETECTED_BINDS[*]}")

json_str_or_null() {
    if [ -n "$1" ]; then
        printf '"%s"' "$1"
    else
        printf 'null'
    fi
}

cat << JSON_EOF > "${PARAMS_FILE}"
{
    "workflow": "${WORKFLOW}",
    "outdir": "${OUTDIR}/${PROFILE}",
    "fips_strategy": "${FIPS_STRATEGY}",
    "use_scratch": ${USE_SCRATCH},
    $( [ -n "${MAX_CPUS}" ] && echo "\"max_cpus\": ${MAX_CPUS}," )
    $( [ -n "${MAX_MEMORY}" ] && echo "\"max_memory\": \"${MAX_MEMORY}\"," )
    $( [ -n "${OFFLINE_SIF_DIR}" ] && echo "\"offline_sif_dir\": \"${OFFLINE_SIF_DIR}\"," )
    "bind_paths": "${PORTABLE_BIND_PATHS}",
    "genome_build": "${GENOME_BUILD}",
    "build": "${GENOME_BUILD}",
    "runOptions": "",
    $( [ "${IS_CRAM}" = true ] && echo "\"samplesheet_crams\": \"${SAMPLESHEET}\"," || echo "\"samplesheet_bams\": \"${SAMPLESHEET}\"," )
    "ref": "${REF_FASTA}",
    "fai": "${REF_FAI}",
    "fasta": "${REF_FASTA}",
    "dict": "${REF_DICT}",
    "targets": $(json_str_or_null "${TARGETS_BED}"),
    "probes": $(json_str_or_null "${TARGETS_BED}"),
    "probes_bed": $(json_str_or_null "${TARGETS_BED}"),
    "interval_list": $(json_str_or_null "${INTERVAL_LIST}"),
    "refflat": $(json_str_or_null "${REFFLAT_FILE}"),
    "mappability": $(json_str_or_null "${CLAMMS_MAP}"),
    "special_reg": $(json_str_or_null "${CLAMMS_SPEC}"),
    "sexinfo": "${FINAL_SEXINFO}",
    "xhmm_conf": $(json_str_or_null "${XHMM_CONF}"),
    "annotsv_db": $(json_str_or_null "${ANNOTSV_DIR}"),
    "annotsv_cache_dir": "${ANNOTSV_CACHE_DIR}",
    "annotsv_version": "3.5.10",
    "total_samples": null,
    "max_af": 0.01,
    "filter_profile": "${PROFILE}",
    "merger": "truvari",
    "merger_mode": "truvari",
    "run_svaba": true,
    "run_refinement": true,
    "generate_igv_reports": ${GENERATE_IGV},
    "skip_cohort_merge": false,
    "skip_af_filtering": false,
    "skip_annotation": false,
    "skip_ml_training": true
}
JSON_EOF
echo -e "Saved parameters: ${GREEN}${PARAMS_FILE}${NC}"

# 9. Pre-flight diagnostics (abort on critical errors; exit 0 for clean/warnings)
echo
echo -e "${BOLD}Step 9: Running Pre-flight Diagnostic Audit...${NC}"
if ! python3 "${SCRIPT_DIR}/bin/validate_run.py" --params "${PARAMS_FILE}"; then
    echo -e "${RED}❌ Critical pre-flight validation failure. Resolve the errors above before launching.${NC}" >&2
    exit 1
fi

# 10. Execution dispatch
if [ -z "${EXEC_MODE}" ]; then
    echo
    echo -e "${BOLD}Step 10: Execution Mode${NC}"
    echo "1) Submit to SLURM Cluster (Recommended for cohorts) [Default]"
    echo "2) Run directly in terminal (Foreground, for small test batches)"
    echo "3) Validate only (Save configs and exit)"
    read -r -p "Select [1-3, default 1]: " LAUNCH_CHOICE
    case "${LAUNCH_CHOICE:-1}" in
        2) EXEC_MODE="local" ;;
        3) EXEC_MODE="validate_only" ;;
        *) EXEC_MODE="batch" ;;
    esac
fi

load_environment() {
    if command -v module &>/dev/null; then
        module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 2>/dev/null || true
    fi
    if ! command -v nextflow &>/dev/null; then
        echo -e "${RED}❌ Nextflow is not installed or not in PATH.${NC}" >&2
        echo "Install Nextflow (curl -s https://get.nextflow.io | bash) or load its environment module." >&2
        exit 1
    fi
}

case "${EXEC_MODE}" in
    validate_only)
        echo
        echo -e "${GREEN}Configuration and validation complete!${NC}"
        echo -e "  Parameters:  ${PARAMS_FILE}"
        echo -e "  Samplesheet: ${SAMPLESHEET}"
        echo -e "  Sex Info:    ${FINAL_SEXINFO}"
        echo "To execute manually:"
        echo "  nextflow run main.nf -profile ${EXECUTOR_PROFILE},${PROFILE} -params-file ${PARAMS_FILE} -resume"
        exit 0
        ;;

    local)
        echo
        echo -e "${CYAN}🚀 Launching Nextflow pipeline in foreground...${NC}"
        load_environment
        nextflow run "${SCRIPT_DIR}/main.nf" \
            -profile "${EXECUTOR_PROFILE},${PROFILE}" \
            -params-file "${PARAMS_FILE}" \
            --workflow "${WORKFLOW}" \
            --outdir "${OUTDIR}/${PROFILE}" \
            -w "${OUTDIR}/work" \
            -resume
        ;;

    batch|*)
        SBATCH_SCRIPT="${OUTDIR}/run_pipeline.sbatch"
        DEFAULT_CACHE_DIR="${HOME}/.apptainer/cache"
        [ -d "/spaces/${USER}" ] && DEFAULT_CACHE_DIR="/spaces/${USER}/nxf_cache"
        cat << SBATCH_EOF > "${SBATCH_SCRIPT}"
#!/usr/bin/env bash
#SBATCH --job-name=cnv-${WORKFLOW}
#SBATCH --output=${OUTDIR}/slurm-%x-%j.out
#SBATCH --error=${OUTDIR}/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G

set -euo pipefail
if command -v module &>/dev/null; then
    module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 2>/dev/null || true
fi

export NXF_APPTAINER_CACHEDIR="\${NXF_APPTAINER_CACHEDIR:-\${NXF_SINGULARITY_CACHEDIR:-${DEFAULT_CACHE_DIR}}}"
export NXF_SINGULARITY_CACHEDIR="\${NXF_SINGULARITY_CACHEDIR:-\${NXF_APPTAINER_CACHEDIR}}"
export NXF_ANSI_LOG=false

cd "${SCRIPT_DIR}"

nextflow run main.nf \\
    -profile ${EXECUTOR_PROFILE},medium,${PROFILE} \\
    -params-file "${PARAMS_FILE}" \\
    --workflow "${WORKFLOW}" \\
    --outdir "${OUTDIR}/${PROFILE}" \\
    -w "${OUTDIR}/work" \\
    -resume

echo "Pipeline completed successfully at \$(date)"
if [ -f "${SCRIPT_DIR}/bin/summarize_results.py" ]; then
    python3 "${SCRIPT_DIR}/bin/summarize_results.py" --results-dir "${OUTDIR}/${PROFILE}" || true
fi
SBATCH_EOF
        chmod +x "${SBATCH_SCRIPT}"

        echo
        echo -e "${CYAN}Submitting job to SLURM cluster scheduler...${NC}"
        JOB_SUB=$(sbatch "${SBATCH_SCRIPT}")
        JOB_ID=$(echo "${JOB_SUB}" | awk '{print $NF}')
        echo -e "${GREEN}${BOLD}🎉 Job successfully submitted! (Job ID: ${JOB_ID})${NC}"
        echo
        echo "Helpful monitoring commands:"
        echo -e "  Live progress dashboard: ${BOLD}./launch.sh --status ${OUTDIR}/${PROFILE}${NC}"
        echo -e "  Check job queue:         ${BOLD}squeue -j ${JOB_ID}${NC}"
        echo -e "  Follow live logs:        ${BOLD}tail -f ${OUTDIR}/slurm-cnv-${WORKFLOW}-${JOB_ID}.out${NC}"
        echo -e "  Debug failed task:       ${BOLD}./launch.sh --debug ${OUTDIR}/work${NC}"
        echo -e "  Summarize results:       ${BOLD}./launch.sh --summary ${OUTDIR}/${PROFILE}${NC}"
        echo
        ;;
esac
