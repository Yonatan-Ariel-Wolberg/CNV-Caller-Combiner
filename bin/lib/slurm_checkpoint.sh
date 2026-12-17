#!/usr/bin/env bash
# ==============================================================================
# bin/lib/slurm_checkpoint.sh
# Reusable checkpointing, idempotency, single-writer flock locking, stale
# Nextflow cache-lock auditing, and graceful SIGTERM bounded self-requeue
# library for CNV-Caller-Combiner SLURM batch scripts.
#
# Recommended SBATCH directives in callers:
#   #SBATCH --requeue
#   #SBATCH --signal=B:TERM@300
#
# Environment overrides:
#   FORCE_RERUN=1    Ignore existing .done checkpoint sentinels and re-execute.
#   MAX_RESTARTS=5   Maximum automatic walltime/preemption self-requeues.
#   CKPT_GRACE_SEC=240  Seconds to wait for child flush after forwarding SIGTERM.
# ==============================================================================

# Prevent double-sourcing when batch wrappers source nested library modules
if [[ -n "${_CNV_SLURM_CKPT_LOADED:-}" ]]; then
    return 0
fi
_CNV_SLURM_CKPT_LOADED=1

# Module-level checkpoint paths, restart ceilings, and active child process state
CKPT_DIR=""
CKPT_STAGE=""
CKPT_DONE_FILE=""
CKPT_LOCK_FILE=""
CKPT_RESTART_FILE=""
CKPT_HISTORY_FILE=""
CKPT_MAX_RESTARTS="${MAX_RESTARTS:-5}"
CKPT_GRACE_SEC="${CKPT_GRACE_SEC:-240}"
CKPT_AUTO_MARK_ON_SUCCESS=0
CKPT_CHILD_PID=""
CKPT_SIGNALLED=0
CKPT_SKIPPED_COMPLETE=0

# Return an ISO-8601 local timestamp for checkpoint logs and provenance history entries.
_ckpt_ts() {
    date -Iseconds 2>/dev/null || date "+%Y-%m-%dT%H:%M:%S%z"
}

# Emit a structured checkpoint status line prefixed with timestamp and stage identifier.
_ckpt_log() {
    printf '[ckpt %s] [%s] %s\n' "$(_ckpt_ts)" "${CKPT_STAGE:-init}" "$*"
}

# Write content to a temporary sibling file and move it atomically into place so concurrent
# readers or abrupt node preemptions never observe half-written sentinel files.
_ckpt_atomic_write() {
    local target="$1"
    local content="$2"
    local parent tmp
    parent="$(dirname "${target}")"
    mkdir -p "${parent}"
    tmp="$(mktemp "${parent}/.$(basename "${target}").tmp.XXXXXX")"
    printf '%s\n' "${content}" > "${tmp}"
    mv -f "${tmp}" "${target}"
}

# Append a tab-delimited lifecycle audit row (START, MARK, SIGNAL, REQUEUED, SUCCESS, FAILED)
# to the stage history TSV file, creating its header on first write.
_ckpt_append_history() {
    local event="$1"
    local detail="${2:-}"
    if [[ -z "${CKPT_HISTORY_FILE}" ]]; then
        return 0
    fi
    if [[ ! -f "${CKPT_HISTORY_FILE}" ]]; then
        printf 'timestamp\tjob_id\thost\tevent\tdetail\n' > "${CKPT_HISTORY_FILE}"
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' \
        "$(_ckpt_ts)" "${SLURM_JOB_ID:-local}" "$(hostname -s 2>/dev/null || hostname)" \
        "${event}" "${detail}" >> "${CKPT_HISTORY_FILE}"
}

# Read the persisted numeric restart counter for the current stage, defaulting to 0 if absent.
_ckpt_read_restarts() {
    if [[ -f "${CKPT_RESTART_FILE}" ]]; then
        local val
        val="$(tr -dc '0-9' < "${CKPT_RESTART_FILE}" || true)"
        echo "${val:-0}"
    else
        echo "0"
    fi
}

# Initialise checkpoint directory, acquire an exclusive single-writer flock lock, and install
# TERM/USR1/EXIT traps for bounded walltime requeueing.
# Usage: ckpt_init <ckpt_dir> <stage_key> [max_restarts] [grace_sec]
ckpt_init() {
    CKPT_DIR="$1"
    CKPT_STAGE="$2"
    CKPT_MAX_RESTARTS="${3:-${MAX_RESTARTS:-5}}"
    CKPT_GRACE_SEC="${4:-${CKPT_GRACE_SEC:-240}}"
    CKPT_DONE_FILE="${CKPT_DIR}/${CKPT_STAGE}.done"
    CKPT_LOCK_FILE="${CKPT_DIR}/${CKPT_STAGE}.lock"
    CKPT_RESTART_FILE="${CKPT_DIR}/${CKPT_STAGE}.restarts"
    CKPT_HISTORY_FILE="${CKPT_DIR}/${CKPT_STAGE}.history.tsv"
    CKPT_CHILD_PID=""
    CKPT_SIGNALLED=0
    CKPT_SKIPPED_COMPLETE=0

    mkdir -p "${CKPT_DIR}"

    # Acquire a non-blocking exclusive lock on FD 9 so duplicate SLURM submissions exit 75 (TEMPFAIL)
    if command -v flock >/dev/null 2>&1; then
        exec 9>"${CKPT_LOCK_FILE}"
        if ! flock -n 9; then
            _ckpt_log "ERROR: Another active instance already holds lock ${CKPT_LOCK_FILE}. Exiting (75) to avoid duplicate writes." >&2
            exit 75
        fi
        printf 'job_id=%s pid=%s host=%s started=%s\n' \
            "${SLURM_JOB_ID:-local}" "$$" "$(hostname -s 2>/dev/null || hostname)" "$(_ckpt_ts)" >&9
    fi

    # Install graceful preemption, early-warning walltime, and exit-accounting handlers
    trap '_ckpt_handle_signal TERM' TERM
    trap '_ckpt_handle_signal USR1' USR1
    trap '_ckpt_handle_exit $?' EXIT

    _ckpt_append_history "START" "restarts=$(_ckpt_read_restarts)/${CKPT_MAX_RESTARTS} force_rerun=${FORCE_RERUN:-0}"
}

# Atomically write a checkpoint sentinel with job metadata and record it in the history log.
# Usage: ckpt_mark <sentinel_path> [note]
ckpt_mark() {
    local sentinel="$1"
    local note="${2:-ok}"
    _ckpt_atomic_write "${sentinel}" \
        "completed_at=$(_ckpt_ts) job_id=${SLURM_JOB_ID:-local} host=$(hostname -s 2>/dev/null || hostname) note=${note}"
    _ckpt_append_history "MARK" "$(basename "${sentinel}") (${note})"
}

# Return 0 iff FORCE_RERUN != 1, sentinel file exists, and every required output path is non-empty.
# Usage: ckpt_is_valid <sentinel_path> [required_nonempty_path ...]
ckpt_is_valid() {
    local sentinel="$1"
    shift || true
    if [[ "${FORCE_RERUN:-0}" == "1" ]]; then
        return 1
    fi
    [[ -f "${sentinel}" ]] || return 1
    # Verify every declared output artefact still exists and is non-empty before trusting the sentinel
    local req
    for req in "$@"; do
        [[ -n "${req}" ]] || continue
        if [[ ! -s "${req}" && ! -d "${req}" ]]; then
            _ckpt_log "Sentinel $(basename "${sentinel}") present but required output missing/empty (${req}); invalidating step."
            return 1
        fi
    done
    return 0
}

# Short-circuit with exit 0 when the stage sentinel and all required artefacts are already valid.
# Usage: ckpt_guard_done [sentinel_path] [required_nonempty_path ...]
ckpt_guard_done() {
    local sentinel="${1:-${CKPT_DONE_FILE}}"
    shift || true
    if [[ "${FORCE_RERUN:-0}" == "1" ]]; then
        _ckpt_log "FORCE_RERUN=1 set; ignoring existing sentinel $(basename "${sentinel}")."
        return 0
    fi
    if ckpt_is_valid "${sentinel}" "$@"; then
        CKPT_SKIPPED_COMPLETE=1
        _ckpt_log "SKIP: Stage already complete ($(cat "${sentinel}")). Set FORCE_RERUN=1 to re-execute."
        _ckpt_append_history "SKIP_COMPLETE" "$(basename "${sentinel}")"
        exit 0
    fi
}

# Return the canonical per-step sentinel file path inside ${CKPT_DIR}.
ckpt_step_sentinel() {
    printf '%s/%s.step.done' "${CKPT_DIR}" "$1"
}

# Test whether a named sub-step sentinel and its optional required output paths are valid.
ckpt_step_is_done() {
    local step_key="$1"
    shift || true
    ckpt_is_valid "$(ckpt_step_sentinel "${step_key}")" "$@"
}

# Atomically mark a named sub-step complete inside the stage checkpoint directory.
ckpt_step_mark() {
    local step_key="$1"
    local note="${2:-ok}"
    ckpt_mark "$(ckpt_step_sentinel "${step_key}")" "${note}"
}

# Probe Nextflow LevelDB LOCK files safely using non-blocking flock (never deletes an active lock).
# Exits 75 if another JVM still holds a cache lock so -resume runs cannot corrupt the cache DB.
# Usage: ckpt_check_nxf_lock <launch_dir>
ckpt_check_nxf_lock() {
    local launch_dir="$1"
    local cache_root="${launch_dir}/.nextflow/cache"
    [[ -d "${cache_root}" ]] || return 0
    command -v flock >/dev/null 2>&1 || return 0
    local lock_file
    while IFS= read -r -d '' lock_file; do
        if flock -n "${lock_file}" true 2>/dev/null; then
            _ckpt_log "Verified Nextflow cache LOCK is unheld (safe for -resume): ${lock_file}"
        else
            _ckpt_log "ERROR: Nextflow cache LOCK is actively held by another running JVM: ${lock_file}" >&2
            exit 75
        fi
    done < <(find "${cache_root}" -maxdepth 3 -path '*/db/LOCK' -print0 2>/dev/null)
}

# Run a child command in the background and wait on it interruptibly so Bash can dispatch
# SIGTERM/USR1 traps immediately rather than blocking until child exit.
# Usage: ckpt_exec <command> [args...]
ckpt_exec() {
    local rc=0
    "$@" &
    CKPT_CHILD_PID=$!
    while true; do
        set +e
        wait "${CKPT_CHILD_PID}"
        rc=$?
        set -e
        if [[ "${CKPT_SIGNALLED}" -eq 1 ]]; then
            # Signal trap is coordinating flush + requeue; remain in wait until exit.
            return 143
        fi
        # Retry wait only if interrupted by a benign signal while child is still alive.
        if kill -0 "${CKPT_CHILD_PID}" 2>/dev/null; then
            continue
        fi
        break
    done
    CKPT_CHILD_PID=""
    return "${rc}"
}

# Handle incoming SLURM walltime warning (SIGTERM/USR1): forward SIGTERM to the active child,
# wait up to CKPT_GRACE_SEC before escalating to SIGKILL, increment the restart counter, and
# invoke bounded scontrol requeue when within CKPT_MAX_RESTARTS.
_ckpt_handle_signal() {
    local sig="$1"
    # Ensure re-entrant signals do not trigger duplicate requeue increments
    if [[ "${CKPT_SIGNALLED}" -eq 1 ]]; then
        return 0
    fi
    CKPT_SIGNALLED=1
    _ckpt_log "Caught SIG${sig} (approaching walltime or preemption). Initiating graceful checkpoint flush..."

    # Give the active child (e.g. Nextflow head JVM) a grace window to flush state cleanly
    if [[ -n "${CKPT_CHILD_PID}" ]] && kill -0 "${CKPT_CHILD_PID}" 2>/dev/null; then
        _ckpt_log "Forwarding SIGTERM to child PID ${CKPT_CHILD_PID} (grace window=${CKPT_GRACE_SEC}s)..."
        kill -TERM "${CKPT_CHILD_PID}" 2>/dev/null || true
        local waited=0
        while kill -0 "${CKPT_CHILD_PID}" 2>/dev/null && [[ "${waited}" -lt "${CKPT_GRACE_SEC}" ]]; do
            sleep 2
            waited=$((waited + 2))
        done
        if kill -0 "${CKPT_CHILD_PID}" 2>/dev/null; then
            _ckpt_log "Child PID ${CKPT_CHILD_PID} still alive after ${CKPT_GRACE_SEC}s; sending SIGKILL."
            kill -KILL "${CKPT_CHILD_PID}" 2>/dev/null || true
        else
            _ckpt_log "Child PID ${CKPT_CHILD_PID} exited cleanly after ${waited}s."
        fi
    fi

    # Persist incremented restart attempt count before requesting SLURM requeue
    local prev next
    prev="$(_ckpt_read_restarts)"
    next=$((prev + 1))
    _ckpt_atomic_write "${CKPT_RESTART_FILE}" "${next}"
    _ckpt_append_history "SIGNAL_${sig}" "restart_attempt=${next}/${CKPT_MAX_RESTARTS}"

    # Requeue only under SLURM and strictly within CKPT_MAX_RESTARTS to prevent infinite loops
    if [[ -n "${SLURM_JOB_ID:-}" ]] && command -v scontrol >/dev/null 2>&1; then
        if [[ "${next}" -le "${CKPT_MAX_RESTARTS}" ]]; then
            _ckpt_log "Requesting SLURM requeue for JobID ${SLURM_JOB_ID} (attempt ${next}/${CKPT_MAX_RESTARTS})..."
            if scontrol requeue "${SLURM_JOB_ID}"; then
                _ckpt_append_history "REQUEUED" "job_id=${SLURM_JOB_ID} attempt=${next}/${CKPT_MAX_RESTARTS}"
                exit 0
            else
                _ckpt_log "WARNING: scontrol requeue refused for JobID ${SLURM_JOB_ID}; exiting 143 so downstream afterok jobs wait." >&2
                _ckpt_append_history "REQUEUE_DENIED" "job_id=${SLURM_JOB_ID}"
            fi
        else
            _ckpt_log "ERROR: Reached MAX_RESTARTS=${CKPT_MAX_RESTARTS}; refusing infinite requeue loop." >&2
            _ckpt_append_history "MAX_RESTARTS_EXCEEDED" "${next}/${CKPT_MAX_RESTARTS}"
        fi
    fi
    exit 143
}

# Finalise checkpoint history on normal script exit: reset the restart counter on success
# (optionally writing the stage .done sentinel) or record a FAILED lifecycle event otherwise.
_ckpt_handle_exit() {
    local rc="$1"
    # Skip exit accounting when termination was already handled by _ckpt_handle_signal
    if [[ "${CKPT_SIGNALLED}" -eq 1 ]]; then
        return 0
    fi
    if [[ "${rc}" -eq 0 ]]; then
        if [[ "${CKPT_SKIPPED_COMPLETE}" -eq 0 ]]; then
            _ckpt_atomic_write "${CKPT_RESTART_FILE}" "0"
            if [[ "${CKPT_AUTO_MARK_ON_SUCCESS}" -eq 1 ]]; then
                ckpt_mark "${CKPT_DONE_FILE}" "auto_exit_0"
            else
                _ckpt_append_history "SUCCESS" "exit=0"
            fi
        fi
    else
        _ckpt_append_history "FAILED" "exit=${rc}"
    fi
}
