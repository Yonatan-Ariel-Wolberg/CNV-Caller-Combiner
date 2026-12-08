#!/usr/bin/env bash
# ==============================================================================
# Purpose:
#   Shared Bash strict-mode, ERR-trap diagnostics, structured logging,
#   pre-flight file/command assertions, retry helper, and CNV_DEBUG=1 tracing
#   library for CNV-Caller-Combiner shell scripts.
# Usage:
#   SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
#   # shellcheck source=lib/common_debug.sh
#   source "${SCRIPT_DIR}/lib/common_debug.sh"
#   cnv_strict_mode
# Environment Variables:
#   CNV_DEBUG      : Set to 1/true to enable `set -x` with file:line PS4 trace.
#   CNV_ERROR_JSON : Optional file path to emit structured JSON error details.
# Author/Context: CNV-Caller-Combiner Shared Diagnostics Library
# ==============================================================================

# Guard against double-sourcing
if [[ "${_CNV_COMMON_DEBUG_LOADED:-0}" == "1" ]]; then
    return 0 2>/dev/null || exit 0
fi
_CNV_COMMON_DEBUG_LOADED=1

_cnv_ts() {
    date -u '+%Y-%m-%d %H:%M:%S'
}

log_info()  { printf '%s [INFO]  [%s] %s\n' "$(_cnv_ts)" "${0##*/}" "$*" >&2; }
log_warn()  { printf '%s [WARN]  [%s] %s\n' "$(_cnv_ts)" "${0##*/}" "$*" >&2; }
log_error() { printf '%s [ERROR] [%s] %s\n' "$(_cnv_ts)" "${0##*/}" "$*" >&2; }
log_debug() {
    case "${CNV_DEBUG:-0}" in
        1|true|TRUE|yes|YES|on|ON|debug|DEBUG)
            printf '%s [DEBUG] [%s] %s\n' "$(_cnv_ts)" "${0##*/}" "$*" >&2
            ;;
    esac
}

# Detailed ERR trap capturing exit status, file, line number, call stack, and command
cnv_on_error() {
    local exit_code="$1"
    local line_no="$2"
    local failed_cmd="$3"
    local src_file="${BASH_SOURCE[1]:-${0}}"

    # Disable xtrace while printing the structured diagnostic banner
    set +x 2>/dev/null || true

    {
        printf '========================================================================\n'
        printf '%s [ERROR] BASH SCRIPT FAILURE\n' "$(_cnv_ts)"
        printf '  Script     : %s (line %s)\n' "${src_file}" "${line_no}"
        printf '  Exit Code  : %s\n' "${exit_code}"
        printf '  Command    : %s\n' "${failed_cmd}"
        printf '  Work Dir   : %s\n' "${PWD}"
        if [[ "${#FUNCNAME[@]}" -gt 1 ]]; then
            printf '  Call Stack : '
            local i
            for ((i = 1; i < ${#FUNCNAME[@]}; i++)); do
                printf '%s(%s:%s)' "${FUNCNAME[$i]}" "${BASH_SOURCE[$i]##*/}" "${BASH_LINENO[$((i - 1))]}"
                [[ $i -lt $((${#FUNCNAME[@]} - 1)) ]] && printf ' <- '
            done
            printf '\n'
        fi
        printf '  Hint       : Re-run with CNV_DEBUG=1 or -profile debug for line-by-line trace.\n'
        printf '========================================================================\n'
    } >&2

    if [[ -n "${CNV_ERROR_JSON:-}" ]]; then
        mkdir -p "$(dirname "${CNV_ERROR_JSON}")" 2>/dev/null || true
        printf '{"timestamp":"%s","script":"%s","line":%s,"exit_code":%s,"cwd":"%s"}\n' \
            "$(_cnv_ts)" "${src_file}" "${line_no}" "${exit_code}" "${PWD}" > "${CNV_ERROR_JSON}" 2>/dev/null || true
    fi
    return "${exit_code}"
}

# Enable strict mode (-Eeuo pipefail), install ERR trap, and activate xtrace under CNV_DEBUG=1
cnv_strict_mode() {
    set -Eeuo pipefail
    trap 'cnv_on_error "$?" "${LINENO}" "${BASH_COMMAND}"' ERR
    case "${CNV_DEBUG:-0}" in
        1|true|TRUE|yes|YES|on|ON|debug|DEBUG)
            export PS4='+ [DEBUG ${BASH_SOURCE[0]##*/}:${LINENO}] '
            log_debug "CNV_DEBUG=1 active | bash=${BASH_VERSION} | host=$(hostname 2>/dev/null || echo unknown)"
            set -x
            ;;
    esac
}

# Pre-flight validation helpers with deterministic exit codes (66=NOINPUT, 65=DATAERR, 127=CMD_NOT_FOUND)
require_file() {
    local path="$1"
    local label="${2:-Input file}"
    if [[ ! -f "${path}" ]]; then
        log_error "Missing ${label}: ${path}"
        exit 66
    fi
    if [[ ! -r "${path}" ]]; then
        log_error "Unreadable ${label}: ${path}"
        exit 74
    fi
}

require_nonempty_file() {
    local path="$1"
    local label="${2:-Input file}"
    require_file "${path}" "${label}"
    if [[ ! -s "${path}" ]]; then
        log_error "Empty (0-byte) ${label}: ${path}"
        exit 65
    fi
}

require_dir() {
    local path="$1"
    local label="${2:-Directory}"
    if [[ ! -d "${path}" ]]; then
        log_error "Missing ${label}: ${path}"
        exit 66
    fi
}

require_cmd() {
    local cmd="$1"
    if ! command -v "${cmd}" >/dev/null 2>&1; then
        log_error "Required command not found in PATH: ${cmd}"
        exit 127
    fi
}

# Exponential-backoff retry helper for transient I/O or network commands
# Usage: run_with_retry <max_attempts> <base_delay_sec> -- <cmd...>
run_with_retry() {
    local max_attempts="$1"
    local base_delay="$2"
    shift 2
    [[ "${1:-}" == "--" ]] && shift
    local attempt=1
    local rc=0
    while (( attempt <= max_attempts )); do
        if "$@"; then
            return 0
        else
            rc=$?
        fi
        if (( attempt < max_attempts )); then
            local wait_s=$(( base_delay * attempt ))
            log_warn "Command failed (exit=${rc}) on attempt ${attempt}/${max_attempts}; retrying in ${wait_s}s: $*"
            sleep "${wait_s}"
        fi
        (( attempt++ ))
    done
    log_error "Command failed permanently after ${max_attempts} attempts (exit=${rc}): $*"
    return "${rc}"
}
