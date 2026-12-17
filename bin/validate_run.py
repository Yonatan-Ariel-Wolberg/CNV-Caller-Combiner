#!/usr/bin/env python3
"""
validate_run.py

Pre-flight diagnostic validator for CNV-Caller-Combiner.
Ensures that all input files, reference assets, caller resources,
and cluster software requirements are in place before launching a run.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide lightweight fallbacks when run outside the full repository environment
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Write suppressed exception details to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Invoke the target entrypoint directly without the shared diagnostics wrapper."""
        return fn() or 0
# ---------------------------------------------------------------------------

class Colors:
    """ANSI terminal escape codes used for colour-coded pre-flight status reports."""
    GREEN = "\033[92m"
    RED = "\033[91m"
    YELLOW = "\033[93m"
    CYAN = "\033[96m"
    BOLD = "\033[1m"
    RESET = "\033[0m"


def check_file(path_str: str, desc: str, required: bool = True) -> tuple[bool, str]:
    """Validate that a configured file path exists, is a regular file, and is readable."""
    # Allow optional assets to remain unset without failing pre-flight validation
    if not path_str:
        if required:
            return False, f"Missing configuration for {desc}"
        return True, "Optional (not configured)"
    # Resolve symlinks and verify file type and read permissions
    p = Path(path_str).resolve()
    if not p.exists():
        return False, f"File does not exist: {p}"
    if not p.is_file():
        return False, f"Path is not a regular file: {p}"
    if not os.access(p, os.R_OK):
        return False, f"File is not readable (permission denied): {p}"
    size_mb = p.stat().st_size / (1024 * 1024)
    return True, f"Found ({size_mb:.1f} MB)"


def check_dir(path_str: str, desc: str) -> tuple[bool, str]:
    """Validate that a configured directory path exists and is a directory."""
    if not path_str:
        return False, f"Missing configuration for {desc}"
    # Resolve symlinks before verifying directory presence
    p = Path(path_str).resolve()
    if not p.exists():
        return False, f"Directory does not exist: {p}"
    if not p.is_dir():
        return False, f"Path is not a directory: {p}"
    return True, f"Found ({p})"


def check_command(cmd: str) -> tuple[bool, str]:
    """Check whether a required host executable is on PATH and retrieve its version string."""
    loc = shutil.which(cmd)
    if not loc:
        return False, f"'{cmd}' not found in PATH"
    # Probe tool-specific version banners with a short timeout to prevent stalled probes
    try:
        if cmd == "java":
            res = subprocess.run(["java", "-version"], capture_output=True, text=True, timeout=5)
            version = res.stderr.splitlines()[0] if res.stderr else "installed"
            return True, f"{version}"
        elif cmd == "nextflow":
            res = subprocess.run(["nextflow", "-v"], capture_output=True, text=True, timeout=5)
            version = res.stdout.strip()
            return True, f"{version}"
        elif cmd in ["apptainer", "singularity"]:
            res = subprocess.run([cmd, "--version"], capture_output=True, text=True, timeout=5)
            version = res.stdout.strip()
            return True, f"{version}"
    except Exception as _exc:
        _cnv_log_suppressed("validate_run.py:86", _exc)
    return True, f"Available ({loc})"


def main():
    """Run all pre-flight checks against a Nextflow JSON parameter file and print a summary."""
    # Parse CLI arguments and load the supplied JSON configuration file
    parser = argparse.ArgumentParser(
        description="Pre-flight diagnostic validator for CNV-Caller-Combiner configuration."
    )
    parser.add_argument(
        "--params", "-p",
        required=True,
        help="Path to the JSON parameters file (e.g. params-local-2-test-balanced.json)."
    )
    args = parser.parse_args()

    # Parse JSON configuration and fail early if the parameters file is missing or malformed.
    params_path = Path(args.params).resolve()
    if not params_path.is_file():
        sys.stderr.write(f"❌ Error: Parameters file does not exist: {params_path}\n")
        sys.exit(1)

    try:
        with open(params_path) as f:
            params = json.load(f)
    except Exception as e:
        sys.stderr.write(f"❌ Error: Failed to parse JSON configuration: {e}\n")
        sys.exit(1)

    # Print header banner identifying the audited configuration file.
    print("=" * 72)
    print(f" 🛡️  CNV-CALLER-COMBINER PRE-FLIGHT DIAGNOSTIC VALIDATOR")
    print(f" Config: {params_path}")
    print("=" * 72)

    # Accumulate (label, passed, detail_message, is_critical) tuples for final reporting.
    checks = []

    # 1. System Software (supports Apptainer, Singularity, Docker, or Podman).
    # Verify JVM and Nextflow are installed on PATH before inspecting container engines.
    for cmd in ["java", "nextflow"]:
        ok, msg = check_command(cmd)
        checks.append((f"Software: {cmd}", ok, msg, True))

    # Accept the first available container runtime in priority order.
    runtime_ok, runtime_msg, runtime_name = False, "No container engine (apptainer/singularity/docker/podman) found", "container_engine"
    for rt in ["apptainer", "singularity", "docker", "podman"]:
        ok, msg = check_command(rt)
        if ok:
            runtime_ok, runtime_msg, runtime_name = ok, msg, rt
            break
    checks.append((f"Container Runtime ({runtime_name})", runtime_ok, runtime_msg, True))

    # 1b. Host FIPS status & portable FIPS strategy audit.
    # Probe Linux kernel FIPS flag so RHEL/Rocky 9 hosts warn if assets/fips_disabled is absent.
    fips_proc = Path("/proc/sys/crypto/fips_enabled")
    host_fips = "unavailable (non-FIPS/non-Linux kernel)"
    if fips_proc.exists():
        try:
            host_fips = "ENABLED (1)" if fips_proc.read_text().strip() == "1" else "disabled (0)"
        except Exception:
            host_fips = "unreadable"
    # Flag deprecated user-specific fips_zero bind mounts and check portable strategy settings
    fips_strat = params.get("fips_strategy", "auto")
    bind_paths_raw = str(params.get("bind_paths", "") or "")
    has_legacy_fips = "fips_zero" in bind_paths_raw or "/proc/sys/crypto/fips_enabled" in bind_paths_raw
    fips_stub = Path(__file__).resolve().parent.parent / "assets" / "fips_disabled"
    if has_legacy_fips:
        checks.append(("FIPS Strategy", False, f"Legacy personal fips_zero bind detected in bind_paths; remove it and use fips_strategy='{fips_strat}' (auto-sanitized by nextflow.config)", False))
    elif fips_strat in ("auto", "env", "bind", "off"):
        stub_status = "assets/fips_disabled present" if fips_stub.is_file() else "assets/fips_disabled MISSING"
        checks.append(("FIPS Strategy", fips_stub.is_file() or fips_strat in ("env", "off"), f"strategy='{fips_strat}', host kernel={host_fips}, {stub_status}", False))
    else:
        checks.append(("FIPS Strategy", False, f"Invalid fips_strategy='{fips_strat}' (expected auto|env|bind|off)", True))

    # 1c. Validate user bind_paths exist on host (ignoring virtual FIPS bind mounts)
    if bind_paths_raw:
        missing_binds = []
        for raw_entry in bind_paths_raw.split(","):
            entry = raw_entry.strip()
            if not entry or "/proc/sys/crypto/fips_enabled" in entry:
                continue
            host_src = entry.split(":")[0]
            if not Path(host_src).exists():
                missing_binds.append(host_src)
        if missing_binds:
            checks.append(("Bind Mount Paths", False, f"Non-existent bind_paths on host: {', '.join(missing_binds)}", False))
        else:
            checks.append(("Bind Mount Paths", True, "All configured bind_paths verified on host", False))

    # Determine which asset families are mandatory for the selected workflow entrypoint
    workflow = str(params.get("workflow", "full") or "full").strip().lower()
    skip_annotation = bool(params.get("skip_annotation", False))
    vcf_only_workflows = {
        "normalise", "merge", "survivor", "truvari", "filter", "refine",
        "cohort_merge", "annotate", "rare_filter", "train", "predict",
        "evaluate", "benchmark",
    }
    fastq_workflows = {
        "fastq_to_bam", "fastq_to_cram", "fastq_to_sam",
        "align", "align_bam", "align_cram", "align_sam",
    }
    needs_alignment_ss = workflow not in vcf_only_workflows and workflow not in fastq_workflows
    needs_ref = workflow not in {"normalise", "merge", "survivor", "truvari", "filter", "cohort_merge", "annotate", "rare_filter", "train", "predict", "evaluate", "benchmark"}
    needs_targets = workflow not in {"cram_to_bam", "bam_to_cram", "sam_to_bam", "sam_to_cram", "bam_to_sam", "cram_to_sam", "bam_to_fastq", "cram_to_fastq", "sam_to_fastq", "normalise", "merge", "survivor", "truvari", "cohort_merge", "annotate", "rare_filter"}
    needs_annotation = (not skip_annotation) and workflow in {"full", "full_with_dragen", "annotate"}

    # 2. Samplesheet discovery (preferring BAM samplesheet over CRAM if both exist)
    ss_bams = params.get("samplesheet_bams", "") or ""
    ss_crams = params.get("samplesheet_crams", "") or ""

    if ss_bams and Path(ss_bams).is_file():
        ss_path = ss_bams
        ss_type = "BAM"
    elif ss_crams and Path(ss_crams).is_file():
        ss_path = ss_crams
        ss_type = "CRAM"
    else:
        ss_path = ss_bams or ss_crams
        ss_type = "Unknown"

    # Parse declared samples and confirm every alignment file and companion index exists
    if not needs_alignment_ss and not ss_path:
        checks.append(("Cohort Samplesheet", True, f"Not required for workflow='{workflow}'", False))
    else:
        ok, msg = check_file(ss_path, "Samplesheet", required=needs_alignment_ss)
        if ok and ss_path:
            try:
                # Strip empty lines and comment lines before detecting optional TSV headers
                with open(ss_path, "r", encoding="utf-8") as f:
                    raw_lines = [line.rstrip("\r\n") for line in f if line.strip() and not line.lstrip().startswith("#")]
                if not raw_lines:
                    ok = False
                    msg = f"Samplesheet is empty: {Path(ss_path).name}"
                else:
                    first_cols = raw_lines[0].split("\t")
                    header_lower = [c.strip().lower() for c in first_cols]
                    has_header = any(
                        any(tok in h for tok in ("sample", "bam", "cram", "bai", "crai", "path", "file"))
                        or h == "id"
                        for h in header_lower
                    )
                    # Resolve alignment and index column indices dynamically when a header is present
                    if has_header:
                        data_rows = [l.split("\t") for l in raw_lines[1:]]
                        align_idx = None
                        index_idx = None
                        for idx, h in enumerate(header_lower):
                            if any(tok in h for tok in ("bai", "crai", "index")):
                                if index_idx is None:
                                    index_idx = idx
                            elif any(tok in h for tok in ("bam", "cram")):
                                if align_idx is None:
                                    align_idx = idx
                        if align_idx is None:
                            for idx, h in enumerate(header_lower):
                                if any(tok in h for tok in ("path", "file", "alignment")):
                                    align_idx = idx
                                    break
                        if align_idx is None:
                            align_idx = 1 if len(first_cols) > 1 else 0
                    else:
                        # Fall back to standard positional columns (SampleID, Alignment, optional Index).
                        data_rows = [l.split("\t") for l in raw_lines]
                        align_idx = 1 if len(first_cols) > 1 else 0
                        index_idx = 2 if len(first_cols) > 2 else None

                    sample_count = len(data_rows)
                    msg = f"{sample_count} samples declared in {Path(ss_path).name} ({ss_type} input)"
                    missing_align = 0
                    missing_idx = 0
                    # Check each declared alignment file and its explicit or inferred .bai/.crai index.
                    for r in data_rows:
                        if len(r) <= align_idx:
                            missing_align += 1
                            continue
                        ap = Path(r[align_idx].strip())
                        if not ap.is_file():
                            missing_align += 1
                            continue
                        # Verify either the explicit index column or standard sibling .bai/.crai paths.
                        if index_idx is not None and len(r) > index_idx and r[index_idx].strip():
                            if not Path(r[index_idx].strip()).is_file():
                                missing_idx += 1
                        else:
                            ext = ".crai" if ap.name.lower().endswith(".cram") else ".bai"
                            cand1 = Path(str(ap) + ext)
                            cand2 = ap.with_suffix(ext)
                            if not (cand1.is_file() or cand2.is_file()):
                                missing_idx += 1
                    # Aggregate missing alignment and missing index counts into a single concise warning.
                    issues = []
                    if missing_align > 0:
                        issues.append(f"{missing_align} alignment file(s) missing")
                    if missing_idx > 0:
                        issues.append(f"{missing_idx} .bai/.crai index file(s) missing")
                    if issues:
                        ok = False
                        msg += f" (⚠️ {', '.join(issues)})"
            except Exception as e:
                ok = False
                msg = f"Failed to read samplesheet: {e}"
        checks.append(("Cohort Samplesheet", ok, msg, needs_alignment_ss))

    # 3. Reference Genome & Dictionaries (FASTA, .fai index, and optional Picard .dict).
    # Accept any of the pipeline's synonymous reference keys (ref, reference_fasta, fasta).
    ref_fa = params.get("ref", params.get("reference_fasta", params.get("fasta", ""))) or ""
    ok, msg = check_file(ref_fa, "Reference FASTA", required=needs_ref)
    checks.append(("Reference FASTA", ok, msg, needs_ref))

    # Derive sibling .fai and .dict paths when not explicitly overridden in params JSON.
    fai = params.get("fai", f"{ref_fa}.fai" if ref_fa else "") or ""
    ok, msg = check_file(fai, "Reference FASTA Index (.fai)", required=needs_ref)
    checks.append(("Reference Index (.fai)", ok, msg, needs_ref))

    dict_file = params.get("dict", f"{ref_fa.rsplit('.', 1)[0]}.dict" if ref_fa else "") or ""
    ok, msg = check_file(dict_file, "Reference Sequence Dict (.dict)", required=False)
    checks.append(("Sequence Dict (.dict)", ok, msg, False))

    # 4. Exome Targets & Intervals (supports automatic Mosdepth target discovery mode).
    targets = (
        params.get("targets")
        or params.get("probes")
        or params.get("probes_bed")
        or params.get("exome_targets")
        or params.get("target_bed")
        or ""
    )
    # Allow omitted target BED only when Mosdepth empirical consensus BED discovery is active.
    mosdepth_mode = str(params.get("probes_bed") or "").lower() == "mosdepth" or bool(params.get("mosdepth_consensus", False))
    if mosdepth_mode and not targets:
        checks.append(("Exome Targets BED", True, "Auto-derived via Mosdepth consensus target discovery", False))
    else:
        ok, msg = check_file(targets, "Exome Targets / Probes BED", required=needs_targets)
        checks.append(("Exome Targets BED", ok, msg, needs_targets))

    # Check optional Picard .interval_list used by GATK-gCNV interval preprocessing.
    intervals = params.get("interval_list") or params.get("exome_targets") or ""
    ok, msg = check_file(intervals, "Exome Interval List", required=False)
    checks.append(("Interval List", ok, msg, False))

    # 5. Caller-specific optional resources (CLAMMS tracks and XHMM configuration).
    mappability = params.get("mappability", "") or ""
    ok, msg = check_file(mappability, "CLAMMS Mappability Track", required=False)
    checks.append(("CLAMMS Mappability", ok, msg, False))

    special_reg = params.get("special_reg", "") or ""
    ok, msg = check_file(special_reg, "CLAMMS Special Regions", required=False)
    checks.append(("CLAMMS Special Regions", ok, msg, False))

    xhmm_conf = params.get("xhmm_conf", "") or ""
    ok, msg = check_file(xhmm_conf, "XHMM Configuration", required=False)
    checks.append(("XHMM Config", ok, msg, False))

    # 6. AnnotSV Database (supports skip_annotation=true and annotsv_cache_dir auto-download).
    annotsv_db = params.get("annotsv_db") or ""
    annotsv_cache_dir = params.get("annotsv_cache_dir") or ""
    if not needs_annotation:
        reason = "skip_annotation=true" if skip_annotation else f"workflow='{workflow}'"
        checks.append(("AnnotSV Database", True, f"Skipped ({reason})", False))
    elif annotsv_db:
        ok, msg = check_dir(annotsv_db, "AnnotSV Knowledgebase Directory")
        checks.append(("AnnotSV Database", ok, msg, True))
    else:
        # Defer cleanly to Nextflow's DOWNLOAD_ANNOTSV_DB process when no pre-staged DB is set.
        cache_hint = annotsv_cache_dir or "${projectDir}/assets/annotsv_cache (auto-download)"
        checks.append(("AnnotSV Database", True, f"Not pre-configured; will auto-download via DOWNLOAD_ANNOTSV_DB ({cache_hint})", False))

    # 7. Output directory writability probe and free disk-space floor (>10 GiB required).
    outdir = params.get("outdir", "")
    if outdir:
        out_p = Path(outdir).resolve()
        try:
            # Touch and unlink a sentinel file to prove real filesystem write permissions.
            out_p.mkdir(parents=True, exist_ok=True)
            test_file = out_p / ".write_test"
            test_file.touch()
            test_file.unlink()
            stat = shutil.disk_usage(out_p)
            free_gb = stat.free / (1024 * 1024 * 1024)
            ok = free_gb > 10
            msg = f"Writable, {free_gb:.1f} GB free disk space"
        except Exception as e:
            ok = False
            msg = f"Cannot write to output dir: {e}"
    else:
        ok = False
        msg = "Missing 'outdir' parameter"
    checks.append(("Output Storage", ok, msg, True))

    # Render colour-coded checklist and fail hard (exit 1) if any critical check failed.
    all_passed = True
    critical_failed = False

    # Distinguish passing checks (green), non-critical advisories (amber), and fatal errors (red).
    for name, passed, info, critical in checks:
        if passed:
            icon = f"{Colors.GREEN}[✓]{Colors.RESET}"
        elif critical:
            icon = f"{Colors.RED}[✗]{Colors.RESET}"
            all_passed = False
            critical_failed = True
        else:
            icon = f"{Colors.YELLOW}[-]{Colors.RESET}"
            all_passed = False

        print(f" {icon} {name:<26} : {info}")

    # Emit final readiness verdict based on critical vs optional check outcomes.
    print("-" * 72)
    if critical_failed:
        print(f"❌ {Colors.RED}{Colors.BOLD}PRE-FLIGHT AUDIT FAILED!{Colors.RESET}")
        print("Please resolve the red [✗] critical requirements before starting the run.\n")
        sys.exit(1)
    elif not all_passed:
        print(f"⚠️  {Colors.YELLOW}{Colors.BOLD}PRE-FLIGHT PASSED WITH NOTICES.{Colors.RESET}")
        print("Optional assets are missing, but the core pipeline is ready to execute.\n")
    else:
        print(f"🎉 {Colors.GREEN}{Colors.BOLD}ALL PRE-FLIGHT CHECKS PASSED! READY TO EXECUTE.{Colors.RESET}\n")

# Run under shared diagnostic wrapper when executed as a standalone pre-flight tool.
if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "validate_run.py"))