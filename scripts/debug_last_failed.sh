#!/usr/bin/env bash
# ==============================================================================
# Purpose:
#   Rapidly locate the most recent failed Nextflow task (via .nextflow.log in
#   <1s, with automatic fallback to scanning work/), display exit code and the
#   tail of .command.err, and copy task files into ./debug_task/ for replay.
# Usage:
#   ./debug_last_failed.sh [-w WORK_DIR] [-l NEXTFLOW_LOG] [-o DEBUG_DIR]
# Author/Context: CNV-Caller-Combiner Diagnostics & Monitoring Utilities
# ==============================================================================

set -euo pipefail

WORK_DIR="work"
NF_LOG=".nextflow.log"
DEBUG_DEST="debug_task"

while [[ $# -gt 0 ]]; do
    case "$1" in
        -w|--work-dir) WORK_DIR="$2"; shift 2 ;;
        -l|--log)      NF_LOG="$2"; shift 2 ;;
        -o|--out)      DEBUG_DEST="$2"; shift 2 ;;
        -h|--help)
            echo "Usage: $0 [-w WORK_DIR] [-l NEXTFLOW_LOG] [-o DEBUG_DIR]"
            exit 0
            ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

task_dir=""
exit_code=""

# Fast path (<1s): parse the most recent failed task Work dir strictly inside 'Error executing process >' blocks
if [ -f "${NF_LOG}" ]; then
    task_dir=$(awk '
        /Error executing process >/ { in_err = 1; next }
        in_err && /Work dir:/ {
            line = $0
            sub(/.*Work dir:[[:space:]]*/, "", line)
            sub(/[[:space:]].*$/, "", line)
            last_dir = line
            in_err = 0
        }
        END { if (last_dir != "") print last_dir }
    ' "${NF_LOG}" 2>/dev/null || true)
    if [ -n "${task_dir}" ]; then
        if [ ! -d "${task_dir}" ] || { [ ! -f "${task_dir}/.command.sh" ] && [ ! -f "${task_dir}/.exitcode" ]; }; then
            task_dir=""
        elif [ -f "${task_dir}/.exitcode" ]; then
            ec_chk=$(cat "${task_dir}/.exitcode" 2>/dev/null || echo "1")
            if [ "${ec_chk}" = "0" ]; then
                task_dir=""
            fi
        fi
    fi
fi

# Fallback path: scan WORK_DIR for newest non-zero .exitcode file
if [ -z "${task_dir}" ]; then
    if [ ! -d "${WORK_DIR}" ]; then
        echo "Error: Neither failed task in '${NF_LOG}' nor Nextflow work directory '${WORK_DIR}' was found." >&2
        exit 1
    fi
    echo "Scanning '${WORK_DIR}' for the most recent failed task..."
    failed_exitcode_file=$(find "${WORK_DIR}" -maxdepth 3 -name ".exitcode" -type f 2>/dev/null | while read -r f; do
        code=$(cat "$f" 2>/dev/null || echo "0")
        if [ "${code}" -ne 0 ] 2>/dev/null; then
            printf "%s %s\n" "$(stat -c %Y "$f" 2>/dev/null || echo 0)" "$f"
        fi
    done | sort -nr | head -n 1 | cut -d' ' -f2- || true)

    if [ -z "${failed_exitcode_file}" ]; then
        echo "No failed tasks found in '${WORK_DIR}/' (all exit codes are 0)."
        exit 0
    fi
    task_dir=$(dirname "${failed_exitcode_file}")
fi

exit_code=$(cat "${task_dir}/.exitcode" 2>/dev/null || echo "unknown")
echo "=================================================="
echo "Failed Task Directory : ${task_dir}"
echo "Exit Code             : ${exit_code}"
echo "=================================================="

if [ -f "${task_dir}/.command.err" ]; then
    echo "--- Last 25 lines of .command.err ---"
    tail -n 25 "${task_dir}/.command.err"
    echo "-------------------------------------"
fi

mkdir -p "${DEBUG_DEST}"
for file in .command.sh .command.run .command.err .command.out .command.log .exitcode; do
    if [ -f "${task_dir}/${file}" ]; then
        cp "${task_dir}/${file}" "${DEBUG_DEST}/${file}"
        if [[ "${file}" == *".sh" || "${file}" == *".run" ]]; then
            chmod +x "${DEBUG_DEST}/${file}" 2>/dev/null || true
        fi
    fi
done

echo "Task files copied to './${DEBUG_DEST}/'."
echo "Replay interactively : CNV_DEBUG=1 bash -c 'cd ${DEBUG_DEST} && bash ./.command.sh'"
echo "Replay full wrapper  : cd ${DEBUG_DEST} && bash ./.command.run"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DIAG_SCRIPT=""
if [ -f "${SCRIPT_DIR}/../bin/diagnose_failure.py" ]; then
    DIAG_SCRIPT="${SCRIPT_DIR}/../bin/diagnose_failure.py"
elif [ -f "${SCRIPT_DIR}/bin/diagnose_failure.py" ]; then
    DIAG_SCRIPT="${SCRIPT_DIR}/bin/diagnose_failure.py"
fi
if [ -n "${DIAG_SCRIPT}" ] && command -v python3 >/dev/null 2>&1; then
    echo
    python3 "${DIAG_SCRIPT}" --task-dir "${task_dir}" || true
fi
