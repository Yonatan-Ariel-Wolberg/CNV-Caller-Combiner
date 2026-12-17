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

# Resolve repository root, lock-manifest path, CLI subcommand, and optional target directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
MANIFEST="${REPO_ROOT}/containers/container_manifest.lock.json"

MODE="${1:---help}"
DEST_DIR="${2:-}"

# Dispatch requested container-locking, offline-staging, or cache-verification action.
case "${MODE}" in
    --inspect-digests)
        # Query remote OCI/Docker registries and pin each manifest container to its sha256 digest.
        python3 - "${MANIFEST}" << 'PYEOF'
import json, shutil, subprocess, sys, urllib.request, urllib.error

manifest_path = sys.argv[1]
data = json.load(open(manifest_path))
# Prefer skopeo or docker buildx when installed; fall back to direct HTTPS Registry v2 API calls.
use_skopeo = shutil.which("skopeo") is not None
use_docker = shutil.which("docker") is not None

# Advertise OCI and Docker v2 manifest/index media types so multi-arch digests resolve cleanly.
ACCEPT = ",".join([
    "application/vnd.oci.image.index.v1+json",
    "application/vnd.docker.distribution.manifest.list.v2+json",
    "application/vnd.docker.distribution.manifest.v2+json",
    "application/vnd.oci.image.manifest.v1+json",
])

def resolve_oci_v2_digest(uri: str):
    """Query an OCI/Docker Registry v2 endpoint via HEAD and return the Docker-Content-Digest."""
    # Strip scheme and any existing digest suffix before parsing registry, repository, and tag.
    ref = uri.replace("docker://", "", 1)
    if "@" in ref:
        ref = ref.split("@", 1)[0]
    parts = ref.split("/")
    # Treat leading tokens with a dot or port as an explicit registry hostname; otherwise Docker Hub.
    if "." in parts[0] or ":" in parts[0]:
        registry = parts[0]
        repo_tag = "/".join(parts[1:])
    else:
        registry = "registry-1.docker.io"
        repo_tag = "/".join(parts) if len(parts) > 1 else f"library/{parts[0]}"
    if ":" in repo_tag.split("/")[-1]:
        repo, tag = repo_tag.rsplit(":", 1)
    else:
        repo, tag = repo_tag, "latest"

    # Request an anonymous pull bearer token for Docker Hub before issuing the manifest HEAD request.
    headers = {"Accept": ACCEPT}
    if registry == "registry-1.docker.io":
        tok_url = f"https://auth.docker.io/token?service=registry.docker.io&scope=repository:{repo}:pull"
        with urllib.request.urlopen(tok_url, timeout=20) as resp:
            tok = json.loads(resp.read().decode("utf-8")).get("token")
        if tok:
            headers["Authorization"] = f"Bearer {tok}"

    url = f"https://{registry}/v2/{repo}/manifests/{tag}"
    req = urllib.request.Request(url, headers=headers, method="HEAD")
    with urllib.request.urlopen(req, timeout=20) as resp:
        return (resp.headers.get("Docker-Content-Digest") or "").strip()

# Inspect every declared container image and update its immutable sha256 digest in place.
for name, entry in data["containers"].items():
    uri = entry["uri"]
    ref = uri.replace("docker://", "", 1)
    try:
        if use_skopeo:
            out = subprocess.check_output(["skopeo", "inspect", "--format", "{{.Digest}}", uri], text=True, stderr=subprocess.DEVNULL).strip()
        elif use_docker:
            out = subprocess.check_output(["docker", "buildx", "imagetools", "inspect", "--format", "{{json .Manifest.Digest}}", ref], text=True, stderr=subprocess.DEVNULL).strip().strip('"')
        else:
            out = resolve_oci_v2_digest(uri)
        if out.startswith("sha256:"):
            entry["digest"] = out
            print(f"[LOCKED] {name:16s} -> {out}")
        else:
            print(f"[WARN]   {name:16s} -> unexpected digest output: {out}")
    except Exception as exc:
        print(f"[WARN]   {name:16s} -> could not inspect ({exc})")
# Persist updated digest locks back to the JSON manifest.
with open(manifest_path, "w") as fh:
    json.dump(data, fh, indent=2)
    fh.write("\n")
print(f"Updated {manifest_path}")
PYEOF
        ;;

    --lock-local-sifs)
        # Scan one or more local Apptainer/Singularity cache directories and record SIF SHA-256 hashes.
        TARGET_DIRS="${DEST_DIR:-${NXF_APPTAINER_CACHEDIR:-${HOME}/.apptainer/cache}}"
        python3 - "${MANIFEST}" "${TARGET_DIRS}" << 'PYEOF'
import hashlib, json, os, sys
manifest_path, dirs_raw = sys.argv[1], sys.argv[2]
# Accept either colon-separated or comma-separated directory lists.
dirs = [d.strip() for d in dirs_raw.replace(":", ",").split(",") if d.strip()]
data = json.load(open(manifest_path))
locked = 0
for name, entry in data["containers"].items():
    fname = entry["sif_filename"]
    alt = fname[:-4] + ".sif" if fname.endswith(".img") else fname
    found = None
    # Locate the first candidate SIF/IMG larger than 1 MiB (filters out corrupt stub files).
    for d in dirs:
        for cand_name in (fname, alt, f"{name}.sif", f"{name}.img"):
            p = os.path.join(d, cand_name)
            if os.path.isfile(p) and os.path.getsize(p) >= 1048576:
                found = p
                break
        if found:
            break
    if found:
        # Stream 1 MiB chunks so multi-gigabyte container images hash with constant memory.
        h = hashlib.sha256()
        with open(found, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        entry["local_sif_sha256"] = f"sha256:{h.hexdigest()}"
        locked += 1
        print(f"[SIF_LOCKED] {name:16s} -> {entry['local_sif_sha256'][:23]}... ({os.path.basename(found)})")
    else:
        print(f"[SIF_ABSENT] {name:16s} -> not found in {dirs}")
# Write recorded local SIF hashes back into the container lock manifest.
with open(manifest_path, "w") as fh:
    json.dump(data, fh, indent=2)
    fh.write("\n")
print(f"Locked local_sif_sha256 for {locked}/{len(data['containers'])} containers in {manifest_path}")
PYEOF
        ;;

    --pull-offline)
        # Require an explicit destination directory and an installed Apptainer/Singularity runtime.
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
        # Pull each locked container into a PID-scoped temp file, validate SIF magic/header, then rename.
        python3 - "${MANIFEST}" "${DEST_DIR}" "${RUNTIME}" "${SCRIPT_DIR}/nxf_lock_manager.py" << 'PYEOF'
import importlib.util, json, os, subprocess, sys
manifest_path, dest_dir, runtime, nlm_path = sys.argv[1:5]
# Load nxf_lock_manager directly by path so this helper works from any working directory.
spec = importlib.util.spec_from_file_location("nxf_lock_manager", nlm_path)
nlm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nlm)

data = json.load(open(manifest_path))
for name, entry in data["containers"].items():
    uri = entry["uri"]
    digest = entry.get("digest")
    # Pin pull references to the locked sha256 digest whenever one is recorded in the manifest.
    if digest and "@sha256:" not in uri:
        base = uri.rsplit(":", 1)[0] if ":" in uri.split("/")[-1] else uri
        pull_ref = f"{base}@{digest}"
    else:
        pull_ref = uri
    target = os.path.join(dest_dir, entry["sif_filename"])
    # Skip already cached SIF images that pass structural SIF verification; repair corrupted ones.
    if os.path.exists(target):
        ok, reason = nlm.is_valid_sif_image(target)
        if ok:
            print(f"[CACHED] {name:16s} -> {target}")
            continue
        print(f"[REPAIR] {name:16s} -> existing file invalid ({reason}); re-pulling atomically")
    # Pull into a temporary path and atomically replace target only after SIF validation passes.
    tmp_target = f"{target}.pulling.{os.getpid()}.tmp"
    print(f"[PULL]   {name:16s} <- {pull_ref}")
    try:
        subprocess.run([runtime, "pull", "--force", tmp_target, pull_ref], check=True)
        ok, reason = nlm.is_valid_sif_image(tmp_target)
        if not ok:
            raise RuntimeError(f"Pulled image failed SIF validation ({reason})")
        os.replace(tmp_target, target)
    finally:
        # Remove orphaned temp downloads if pull or validation fails midway.
        if os.path.exists(tmp_target):
            try:
                os.remove(tmp_target)
            except OSError:
                pass
PYEOF
        echo "Offline SIF cache ready in ${DEST_DIR}. Run Nextflow with: --offline_sif_dir ${DEST_DIR}"
        ;;

    --verify-cache)
        # Run fail-fast strict cache preflight verifying every manifest image exists and is valid.
        TARGET_DIRS="${DEST_DIR:-${NXF_APPTAINER_CACHEDIR:-${HOME}/.apptainer/cache}}"
        python3 "${SCRIPT_DIR}/nxf_lock_manager.py" preflight --manifest "${MANIFEST}" --cache-dirs "${TARGET_DIRS}" --strict
        ;;

    --sync-cache)
        # Mirror missing verified SIF images atomically from a shared source cache to a destination.
        SRC_DIR="${2:-}"
        DST_DIR="${3:-${NXF_APPTAINER_CACHEDIR:-${HOME}/.apptainer/cache}}"
        if [ -z "${SRC_DIR}" ]; then
            echo "ERROR: Usage: ./bin/lock_containers.sh --sync-cache <SRC_DIR> [DST_DIR]" >&2
            exit 1
        fi
        python3 "${SCRIPT_DIR}/nxf_lock_manager.py" cache-sync --src "${SRC_DIR}" --dst "${DST_DIR}"
        ;;

    *)
        # Print command usage summary for --help or unrecognised subcommands.
        cat << 'EOF'
Usage:
  ./bin/lock_containers.sh --inspect-digests              Resolve & write immutable OCI SHA-256 digests into containers/container_manifest.lock.json
  ./bin/lock_containers.sh --lock-local-sifs <DIR1,DIR2>  Compute & record local Apptainer SIF SHA-256 checksums into containers/container_manifest.lock.json
  ./bin/lock_containers.sh --pull-offline <DIR>           Atomically pre-pull & verify all pipeline SIF images into <DIR> for air-gapped HPC
  ./bin/lock_containers.sh --verify-cache [DIR1,DIR2]     Fail-fast preflight check verifying all manifest SIFs are valid locally
  ./bin/lock_containers.sh --sync-cache <SRC> [DST]       Atomically copy missing verified SIF images from mirror cache <SRC> to <DST>
EOF
        ;;
esac
