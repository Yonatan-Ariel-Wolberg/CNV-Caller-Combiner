#!/usr/bin/env bash
# ==============================================================================
# bin/lock_containers.sh
#
# Resolves immutable OCI SHA-256 digests and optionally stages local Apptainer
# SIF images for air-gapped clinical HPC deployment (--offline_sif_dir).
#
# Usage:
#   ./bin/lock_containers.sh --inspect-digests
#   ./bin/lock_containers.sh --pull-offline /spaces/$USER/nxf_cache
# ==============================================================================
# --- Shared CNV-Caller-Combiner Bash error trap & CNV_DEBUG=1 trace ---
_CNV_BIN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -f "${_CNV_BIN_DIR}/lib/common_debug.sh" ]]; then
    # shellcheck source=lib/common_debug.sh
    source "${_CNV_BIN_DIR}/lib/common_debug.sh"
    cnv_strict_mode
else
    set -Eeuo pipefail
fi
# ----------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
MANIFEST="${REPO_ROOT}/containers/container_manifest.lock.json"

MODE="${1:---help}"
DEST_DIR="${2:-}"

case "${MODE}" in
    --inspect-digests)
        if ! command -v skopeo &>/dev/null && ! command -v docker &>/dev/null; then
            echo "ERROR: skopeo or docker is required to resolve registry digests." >&2
            exit 1
        fi
        python3 - "${MANIFEST}" << 'PYEOF'
import json, shutil, subprocess, sys
manifest_path = sys.argv[1]
data = json.load(open(manifest_path))
use_skopeo = shutil.which("skopeo") is not None
for name, entry in data["containers"].items():
    uri = entry["uri"]
    ref = uri.replace("docker://", "", 1)
    try:
        if use_skopeo:
            out = subprocess.check_output(["skopeo", "inspect", "--format", "{{.Digest}}", uri], text=True, stderr=subprocess.DEVNULL).strip()
        else:
            out = subprocess.check_output(["docker", "buildx", "imagetools", "inspect", "--format", "{{json .Manifest.Digest}}", ref], text=True, stderr=subprocess.DEVNULL).strip().strip('"')
        if out.startswith("sha256:"):
            entry["digest"] = out
            print(f"[LOCKED] {name:16s} -> {out}")
        else:
            print(f"[WARN]   {name:16s} -> unexpected digest output: {out}")
    except Exception as exc:
        print(f"[WARN]   {name:16s} -> could not inspect ({exc})")
with open(manifest_path, "w") as fh:
    json.dump(data, fh, indent=2)
    fh.write("\n")
print(f"Updated {manifest_path}")
PYEOF
        ;;

    --pull-offline)
        if [ -z "${DEST_DIR}" ]; then
            echo "ERROR: Specify destination directory: ./bin/lock_containers.sh --pull-offline /path/to/sif_cache" >&2
            exit 1
        fi
        RUNTIME=""
        if command -v apptainer &>/dev/null; then
            RUNTIME="apptainer"
        elif command -v singularity &>/dev/null; then
            RUNTIME="singularity"
        else
            echo "ERROR: apptainer or singularity is required for --pull-offline." >&2
            exit 1
        fi
        mkdir -p "${DEST_DIR}"
        python3 - "${MANIFEST}" "${DEST_DIR}" "${RUNTIME}" "${SCRIPT_DIR}/nxf_lock_manager.py" << 'PYEOF'
import importlib.util, json, os, subprocess, sys
manifest_path, dest_dir, runtime, nlm_path = sys.argv[1:5]
spec = importlib.util.spec_from_file_location("nxf_lock_manager", nlm_path)
nlm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nlm)

data = json.load(open(manifest_path))
for name, entry in data["containers"].items():
    uri = entry["uri"]
    digest = entry.get("digest")
    if digest and "@sha256:" not in uri:
        base = uri.rsplit(":", 1)[0] if ":" in uri.split("/")[-1] else uri
        pull_ref = f"{base}@{digest}"
    else:
        pull_ref = uri
    target = os.path.join(dest_dir, entry["sif_filename"])
    if os.path.exists(target):
        ok, reason = nlm.is_valid_sif_image(target)
        if ok:
            print(f"[CACHED] {name:16s} -> {target}")
            continue
        print(f"[REPAIR] {name:16s} -> existing file invalid ({reason}); re-pulling atomically")
    tmp_target = f"{target}.pulling.{os.getpid()}.tmp"
    print(f"[PULL]   {name:16s} <- {pull_ref}")
    try:
        subprocess.run([runtime, "pull", "--force", tmp_target, pull_ref], check=True)
        ok, reason = nlm.is_valid_sif_image(tmp_target)
        if not ok:
            raise RuntimeError(f"Pulled image failed SIF validation ({reason})")
        os.replace(tmp_target, target)
    finally:
        if os.path.exists(tmp_target):
            try:
                os.remove(tmp_target)
            except OSError:
                pass
PYEOF
        echo "Offline SIF cache ready in ${DEST_DIR}. Run Nextflow with: --offline_sif_dir ${DEST_DIR}"
        ;;

    --verify-cache)
        TARGET_DIRS="${DEST_DIR:-${NXF_APPTAINER_CACHEDIR:-${HOME}/.apptainer/cache}}"
        python3 "${SCRIPT_DIR}/nxf_lock_manager.py" preflight --manifest "${MANIFEST}" --cache-dirs "${TARGET_DIRS}" --strict
        ;;

    --sync-cache)
        SRC_DIR="${2:-}"
        DST_DIR="${3:-${NXF_APPTAINER_CACHEDIR:-${HOME}/.apptainer/cache}}"
        if [ -z "${SRC_DIR}" ]; then
            echo "ERROR: Usage: ./bin/lock_containers.sh --sync-cache <SRC_DIR> [DST_DIR]" >&2
            exit 1
        fi
        python3 "${SCRIPT_DIR}/nxf_lock_manager.py" cache-sync --src "${SRC_DIR}" --dst "${DST_DIR}"
        ;;

    *)
        cat << 'EOF'
Usage:
  ./bin/lock_containers.sh --inspect-digests              Resolve & write immutable SHA-256 digests into containers/container_manifest.lock.json
  ./bin/lock_containers.sh --pull-offline <DIR>           Atomically pre-pull & verify all pipeline SIF images into <DIR> for air-gapped HPC
  ./bin/lock_containers.sh --verify-cache [DIR1,DIR2]     Fail-fast preflight check verifying all manifest SIFs are valid locally
  ./bin/lock_containers.sh --sync-cache <SRC> [DST]       Atomically copy missing verified SIF images from mirror cache <SRC> to <DST>
EOF
        ;;
esac
