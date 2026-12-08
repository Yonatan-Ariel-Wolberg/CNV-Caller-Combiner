#!/usr/bin/env python3
"""
Parallel AWS S3 Multi-Run 1KGP Exome FASTQ Downloader & Lossless Concatenator.

Solves the 1000 Genomes Phase 3 split-lane issue where Broad Institute (BI)
exome libraries are packaged either as:
  - 1 consolidated run (~6-12 Gb per mate), OR
  - 15-72 separate SRR lane runs (~0.05-0.40 Gb each, summing to ~4.3-6.0 Gb).

Downloads ALL non-withdrawn paired filtered FASTQ runs for each sample from the
public AWS S3 1000 Genomes Open Data mirror (s3://1000genomes/phase3/...),
verifies every individual run with MD5 (when available) + gzip integrity audit,
and performs lossless RFC-1952 multi-member gzip concatenation in identical
sorted RunAccession order for R1 and R2 (preserving strict mate pairing).

Already-complete single-run FASTQs (matching S3 Content-Length) and previously
verified multi-run FASTQs (matching .<SAMPLE>.runs_verified.json) are skipped
in <1s without touching mtime, preserving Nextflow `-resume` alignment caches.
"""

import argparse
import collections
import concurrent.futures
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

S3_BUCKET = "1000genomes"
S3_PREFIX = "phase3"


def safe_is_file(path: Optional[Path], retries: int = 4, delay: float = 1.5) -> bool:
    """BeeGFS-resilient existence check that retries transient OSError (e.g. Errno 70)."""
    if path is None:
        return False
    last_err: Optional[OSError] = None
    for attempt in range(1, retries + 1):
        try:
            st = os.stat(path)
            import stat as _stat
            return _stat.S_ISREG(st.st_mode)
        except FileNotFoundError:
            return False
        except OSError as exc:
            last_err = exc
            print(f"  [WARN] Transient filesystem OSError checking {path} (attempt {attempt}/{retries}): {exc}", file=sys.stderr)
            if attempt < retries:
                time.sleep(delay * attempt)
    raise RuntimeError(f"Persistent filesystem OSError accessing {path}: {last_err}")


def run_cmd(cmd: List[str], capture: bool = True, check: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(
        cmd,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
        text=True,
        check=check,
    )


def s3_head_size(relpath: str) -> Optional[int]:
    """Query exact S3 object byte size via fast unsigned HTTPS HEAD (fallback: aws s3api)."""
    key = f"{S3_PREFIX}/{relpath.lstrip('/')}"
    url = f"https://{S3_BUCKET}.s3.amazonaws.com/{key}"
    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=15) as resp:
            cl = resp.headers.get("Content-Length")
            if cl and cl.isdigit():
                return int(cl)
    except Exception:
        pass
    try:
        res = run_cmd(
            [
                "aws", "s3api", "head-object",
                "--no-sign-request",
                "--bucket", S3_BUCKET,
                "--key", key,
                "--query", "ContentLength",
                "--output", "text",
            ],
            capture=True,
            check=True,
        )
        val = res.stdout.strip()
        return int(val) if val.isdigit() else None
    except Exception:
        return None


def compute_md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(4 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_gzip_integrity(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size == 0:
        return False
    res = subprocess.run(
        ["gzip", "-t", str(path)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return res.returncode == 0


def download_and_verify_one(
    relpath: str,
    dest_path: Path,
    expected_md5: str = "",
    max_retries: int = 4,
) -> Tuple[str, Path, int]:
    """Download one S3 FASTQ member to dest_path and verify MD5 + gzip integrity."""
    s3_uri = f"s3://{S3_BUCKET}/{S3_PREFIX}/{relpath.lstrip('/')}"

    # Fast reuse of already-staged verified member
    if dest_path.is_file() and dest_path.stat().st_size > 0:
        ok = True
        if expected_md5:
            ok = compute_md5(dest_path) == expected_md5
        elif not verify_gzip_integrity(dest_path):
            ok = False
        if ok:
            return relpath, dest_path, dest_path.stat().st_size
        dest_path.unlink(missing_ok=True)

    tmp_path = dest_path.with_suffix(dest_path.suffix + ".part")
    last_err = ""
    for attempt in range(1, max_retries + 1):
        try:
            tmp_path.unlink(missing_ok=True)
            run_cmd(
                [
                    "aws", "s3", "cp",
                    "--no-sign-request",
                    "--only-show-errors",
                    s3_uri,
                    str(tmp_path),
                ],
                capture=True,
                check=True,
            )
            if expected_md5:
                actual_md5 = compute_md5(tmp_path)
                if actual_md5 != expected_md5:
                    raise RuntimeError(
                        f"MD5 mismatch for {s3_uri}: expected {expected_md5}, got {actual_md5}"
                    )
            if not verify_gzip_integrity(tmp_path):
                raise RuntimeError(f"gzip -t failed for {s3_uri}")
            os.replace(tmp_path, dest_path)
            return relpath, dest_path, dest_path.stat().st_size
        except Exception as exc:
            last_err = str(exc)
            tmp_path.unlink(missing_ok=True)
            if attempt < max_retries:
                time.sleep(min(2 ** attempt, 15))
    raise RuntimeError(f"Failed downloading {s3_uri} after {max_retries} attempts: {last_err}")


def concatenate_gzip_members(member_paths: List[Path], out_path: Path) -> int:
    """Lossless RFC-1952 gzip concatenation in deterministic order."""
    expected_total = sum(p.stat().st_size for p in member_paths)
    written = 0
    with open(out_path, "wb") as out_f:
        for mp in member_paths:
            with open(mp, "rb") as in_f:
                while True:
                    buf = in_f.read(4 * 1024 * 1024)
                    if not buf:
                        break
                    out_f.write(buf)
                    written += len(buf)
    if written != expected_total:
        raise RuntimeError(
            f"Concatenation byte mismatch for {out_path}: wrote {written}, expected {expected_total}"
        )
    return written


def load_runs_manifest(path: Path) -> Dict[str, List[dict]]:
    by_sample: Dict[str, List[dict]] = collections.defaultdict(list)
    with open(path, "r") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {col: i for i, col in enumerate(header)}
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            sample = parts[idx["SampleID"]]
            by_sample[sample].append(
                {
                    "sample": sample,
                    "pop": parts[idx.get("Population", 1)],
                    "center": parts[idx.get("Center", 2)],
                    "instrument": parts[idx.get("Instrument", 3)],
                    "run": parts[idx["RunAccession"]],
                    "read_count": int(parts[idx["ReadCount"]]) if "ReadCount" in idx and parts[idx["ReadCount"]].isdigit() else 0,
                    "base_count": int(parts[idx["BaseCount"]]) if "BaseCount" in idx and parts[idx["BaseCount"]].isdigit() else 0,
                    "r1_rel": parts[idx["FastqR1_RelPath"]],
                    "r2_rel": parts[idx["FastqR2_RelPath"]],
                    "r1_md5": parts[idx["FastqR1_MD5"]] if "FastqR1_MD5" in idx else "",
                    "r2_md5": parts[idx["FastqR2_MD5"]] if "FastqR2_MD5" in idx else "",
                }
            )
    # Sort deterministically by RunAccession
    for s in by_sample:
        by_sample[s].sort(key=lambda d: d["run"])
    return dict(by_sample)


def build_runs_from_sequence_index(
    sample_manifest: Path,
    sequence_index: Path,
    center_filter: str = "BI",
    instrument_substr: str = "Illumina",
) -> Dict[str, List[dict]]:
    """Resolve ALL non-withdrawn exome runs from 20130502.phase3.sequence.index for samples in sample_manifest."""
    target_samples = set()
    with open(sample_manifest, "r") as f:
        next(f)
        for line in f:
            if line.strip():
                target_samples.add(line.split("\t")[0].strip())

    md5_map: Dict[str, str] = {}
    r1_rows: List[Tuple[str, str, str, str, str, int, int, str, str]] = []
    with open(sequence_index, "r") as f:
        hdr = f.readline().strip().split("\t")
        si = hdr.index("SAMPLE_NAME")
        pi = hdr.index("POPULATION")
        ci = hdr.index("CENTER_NAME")
        mi = hdr.index("INSTRUMENT_MODEL")
        gi = hdr.index("ANALYSIS_GROUP")
        wi = hdr.index("WITHDRAWN")
        fi = hdr.index("FASTQ_FILE")
        p2i = hdr.index("PAIRED_FASTQ")
        ri = hdr.index("RUN_ID")
        rci = hdr.index("READ_COUNT")
        bci = hdr.index("BASE_COUNT")
        m5i = hdr.index("MD5")
        max_i = max(si, pi, ci, mi, gi, wi, fi, p2i, ri, rci, bci, m5i)

        for line in f:
            r = line.strip().split("\t")
            if len(r) <= max_i:
                continue
            if r[si] not in target_samples:
                continue
            md5_map[r[fi]] = r[m5i]
            if (
                r[gi] == "exome"
                and r[wi] == "0"
                and r[ci] == center_filter
                and instrument_substr in r[mi]
                and "_1.filt.fastq.gz" in r[fi]
                and r[p2i]
            ):
                rc = int(r[rci]) if r[rci].isdigit() else 0
                bc = int(r[bci]) if r[bci].isdigit() else 0
                r1_rows.append((r[si], r[pi], r[ci], r[mi], r[ri], rc, bc, r[fi], r[p2i]))

    by_sample: Dict[str, List[dict]] = collections.defaultdict(list)
    seen = set()
    for sample, pop, center, model, run, rc, bc, r1, r2 in r1_rows:
        if (sample, run) in seen:
            continue
        seen.add((sample, run))
        by_sample[sample].append(
            {
                "sample": sample,
                "pop": pop,
                "center": center,
                "instrument": model,
                "run": run,
                "read_count": rc,
                "base_count": bc,
                "r1_rel": r1,
                "r2_rel": r2,
                "r1_md5": md5_map.get(r1, ""),
                "r2_md5": md5_map.get(r2, ""),
            }
        )
    for s in by_sample:
        by_sample[s].sort(key=lambda d: d["run"])
    return dict(by_sample)


def write_runs_manifest(by_sample: Dict[str, List[dict]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        out.write(
            "SampleID\tPopulation\tCenter\tInstrument\tRunAccession\tReadCount\t"
            "BaseCount\tFastqR1_RelPath\tFastqR2_RelPath\tFastqR1_MD5\tFastqR2_MD5\n"
        )
        for sample in sorted(by_sample.keys()):
            for d in by_sample[sample]:
                out.write(
                    f"{d['sample']}\t{d['pop']}\t{d['center']}\t{d['instrument']}\t"
                    f"{d['run']}\t{d['read_count']}\t{d['base_count']}\t"
                    f"{d['r1_rel']}\t{d['r2_rel']}\t{d['r1_md5']}\t{d['r2_md5']}\n"
                )


def quarantine_stale_bams(bam_dir: Optional[Path], sample: str, dry_run: bool = False) -> None:
    if not bam_dir or not bam_dir.is_dir():
        return
    # Store quarantined BAMs in a sibling directory (outside aligned_bams/) so recursive
    # `find aligned_bams -name "*.bam"` calls never accidentally pick up stale files.
    stale_dir = bam_dir.parent / "stale_partial_bams"
    matches = sorted(bam_dir.glob(f"{sample}.bam*"))
    if not matches:
        return
    if dry_run:
        print(f"  [DRY-RUN] Would quarantine {len(matches)} stale BAM file(s) for {sample} -> {stale_dir}")
        return
    stale_dir.mkdir(parents=True, exist_ok=True)
    for p in matches:
        target = stale_dir / p.name
        shutil.move(str(p), str(target))
    print(f"  [BAM-INVALIDATE] Moved {len(matches)} stale partial BAM file(s) for {sample} -> {stale_dir}")


def stamp_matches(stamp_path: Path, run_ids: List[str], r1: Path, r2: Path) -> bool:
    if not stamp_path.is_file() or not r1.is_file() or not r2.is_file():
        return False
    try:
        data = json.loads(stamp_path.read_text())
        return (
            data.get("runs") == run_ids
            and data.get("r1_bytes") == r1.stat().st_size
            and data.get("r2_bytes") == r2.stat().st_size
        )
    except Exception:
        return False


def write_stamp(stamp_path: Path, sample: str, run_ids: List[str], r1: Path, r2: Path, total_bases: int) -> None:
    payload = {
        "sample": sample,
        "num_runs": len(run_ids),
        "runs": run_ids,
        "total_r1_bases_index": total_bases,
        "r1_bytes": r1.stat().st_size,
        "r2_bytes": r2.stat().st_size,
        "verified_at_epoch": int(time.time()),
    }
    tmp = stamp_path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n")
    os.replace(tmp, stamp_path)


def sync_sample(
    sample: str,
    runs: List[dict],
    dest_dir: Path,
    workers: int,
    invalidate_bams_dir: Optional[Path],
    verify_merged_gzip: bool,
    dry_run: bool,
) -> str:
    run_ids = [d["run"] for d in runs]
    total_gb = sum(d["base_count"] for d in runs) / 1e9
    r1_final = dest_dir / f"{sample}_1.fastq.gz"
    r2_final = dest_dir / f"{sample}_2.fastq.gz"
    stamp_path = dest_dir / f".{sample}.runs_verified.json"

    # 1. Verified stamp check (instant)
    if stamp_matches(stamp_path, run_ids, r1_final, r2_final):
        print(
            f"[PASS] {sample}: {len(runs)} run(s) already verified "
            f"(R1={r1_final.stat().st_size/1e9:.2f} GB, R2={r2_final.stat().st_size/1e9:.2f} GB, index={total_gb:.2f} Gb R1)"
        )
        return "cached"

    # 2. Single-run fast-path: preserve already-complete files without touching mtime
    if len(runs) == 1 and r1_final.is_file() and r2_final.is_file():
        d = runs[0]
        r1_s3_sz = s3_head_size(d["r1_rel"])
        r2_s3_sz = s3_head_size(d["r2_rel"])
        r1_loc_sz = r1_final.stat().st_size
        r2_loc_sz = r2_final.stat().st_size
        if r1_s3_sz and r2_s3_sz and r1_loc_sz == r1_s3_sz and r2_loc_sz == r2_s3_sz:
            if not dry_run:
                write_stamp(stamp_path, sample, run_ids, r1_final, r2_final, d["base_count"])
            print(
                f"[PASS] {sample}: single run {d['run']} matches exact S3 Content-Length "
                f"(R1={r1_loc_sz/1e9:.2f} GB, R2={r2_loc_sz/1e9:.2f} GB) — preserved untouched"
            )
            return "preserved"

    existing_mb = (r1_final.stat().st_size / 1e6) if r1_final.is_file() else 0.0
    action_label = "UPGRADE" if r1_final.is_file() else "DOWNLOAD"
    print(
        f"[{action_label}] {sample}: {len(runs)} run(s) -> index={total_gb:.2f} Gb R1 "
        f"(current local R1={existing_mb:.1f} MB)"
    )

    if dry_run:
        quarantine_stale_bams(invalidate_bams_dir, sample, dry_run=True)
        return f"dry_run_{action_label.lower()}"

    staging_dir = dest_dir / ".multirun_staging" / sample
    staging_dir.mkdir(parents=True, exist_ok=True)

    # 3. Single-run download or multi-run parallel download + lossless gzip concatenation
    tasks = []
    r1_members: List[Path] = []
    r2_members: List[Path] = []
    for d in runs:
        p1 = staging_dir / f"{d['run']}_1.filt.fastq.gz"
        p2 = staging_dir / f"{d['run']}_2.filt.fastq.gz"
        r1_members.append(p1)
        r2_members.append(p2)
        tasks.append((d["r1_rel"], p1, d["r1_md5"]))
        tasks.append((d["r2_rel"], p2, d["r2_md5"]))

    t0 = time.time()
    completed = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(download_and_verify_one, rel, p, m5) for rel, p, m5 in tasks]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()
            completed += 1
            if len(tasks) >= 20 and (completed % 20 == 0 or completed == len(tasks)):
                print(f"  [{sample}] verified {completed}/{len(tasks)} FASTQ members ({time.time()-t0:.0f}s)")

    r1_tmp = dest_dir / f".{sample}_1.fastq.gz.merged.tmp"
    r2_tmp = dest_dir / f".{sample}_2.fastq.gz.merged.tmp"
    try:
        if len(runs) == 1:
            shutil.move(str(r1_members[0]), str(r1_tmp))
            shutil.move(str(r2_members[0]), str(r2_tmp))
        else:
            b1 = concatenate_gzip_members(r1_members, r1_tmp)
            b2 = concatenate_gzip_members(r2_members, r2_tmp)
            print(
                f"  [{sample}] concatenated {len(runs)} runs losslessly: "
                f"R1={b1/1e9:.2f} GB, R2={b2/1e9:.2f} GB"
            )
            if verify_merged_gzip:
                if not verify_gzip_integrity(r1_tmp) or not verify_gzip_integrity(r2_tmp):
                    raise RuntimeError(f"Merged gzip -t verification failed for {sample}")

        os.replace(r1_tmp, r1_final)
        os.replace(r2_tmp, r2_final)
        write_stamp(
            stamp_path,
            sample,
            run_ids,
            r1_final,
            r2_final,
            sum(d["base_count"] for d in runs),
        )
        shutil.rmtree(staging_dir, ignore_errors=True)
        quarantine_stale_bams(invalidate_bams_dir, sample, dry_run=False)
        print(
            f"[DONE] {sample}: {len(runs)} run(s) synchronized & verified in {time.time()-t0:.1f}s "
            f"(R1={r1_final.stat().st_size/1e9:.2f} GB, R2={r2_final.stat().st_size/1e9:.2f} GB)"
        )
        return action_label.lower()
    except Exception:
        r1_tmp.unlink(missing_ok=True)
        r2_tmp.unlink(missing_ok=True)
        raise


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    parser = argparse.ArgumentParser(
        description="Parallel AWS S3 multi-run 1KGP exome FASTQ sync & lossless gzip merger."
    )
    parser.add_argument("--runs-manifest", type=Path, help="Per-run TSV manifest (SampleID, RunAccession, ...).")
    parser.add_argument("--sample-manifest", type=Path, help="Sample-level manifest TSV (used with --sequence-index).")
    parser.add_argument(
        "--sequence-index",
        type=Path,
        default=Path(os.environ.get("KGP_INDEX_FILE", "data/1kgp_exomes_fastq/20130502.phase3.sequence.index")),
        help="1KGP Phase 3 sequence index file.",
    )
    parser.add_argument("--write-runs-manifest", type=Path, help="Optional path to save resolved per-run manifest TSV.")
    parser.add_argument("--center", default="BI", help="Sequencing center filter when resolving from index.")
    parser.add_argument("--instrument", default="Illumina", help="Instrument substring filter when resolving from index.")
    parser.add_argument("--dest-dir", type=Path, required=True, help="Output directory for <SAMPLE>_1/2.fastq.gz.")
    parser.add_argument(
        "--invalidate-bams-dir",
        type=Path,
        default=None,
        help="Optional aligned_bams dir; stale partial BAMs are moved to stale_partial_bams/ when a sample is upgraded.",
    )
    parser.add_argument("--samples", default="", help="Optional comma-separated subset of SampleIDs to process.")
    parser.add_argument("--workers", type=int, default=8, help="Parallel S3 download workers per sample.")
    parser.add_argument("--skip-merged-gzip-test", action="store_true", help="Skip final gzip -t on merged output (individual members are always verified).")
    parser.add_argument("--dry-run", action="store_true", help="Inspect and print planned actions without downloading or moving files.")
    args = parser.parse_args()

    if args.runs_manifest and safe_is_file(args.runs_manifest):
        by_sample = load_runs_manifest(args.runs_manifest)
    elif args.sample_manifest and safe_is_file(args.sample_manifest):
        by_sample = build_runs_from_sequence_index(
            args.sample_manifest,
            args.sequence_index,
            center_filter=args.center,
            instrument_substr=args.instrument,
        )
        if args.write_runs_manifest and not args.dry_run:
            write_runs_manifest(by_sample, args.write_runs_manifest)
            print(f"[INFO] Wrote resolved multi-run manifest ({sum(len(v) for v in by_sample.values())} runs) -> {args.write_runs_manifest}")
    else:
        parser.error("Provide either --runs-manifest or --sample-manifest (with --sequence-index).")

    if args.samples:
        wanted = {s.strip() for s in args.samples.split(",") if s.strip()}
        by_sample = {k: v for k, v in by_sample.items() if k in wanted}

    if not args.dry_run:
        args.dest_dir.mkdir(parents=True, exist_ok=True)

    counts = collections.Counter()
    total_samples = len(by_sample)
    total_runs = sum(len(v) for v in by_sample.values())
    print(f"=== 1KGP Multi-Run FASTQ Sync: {total_samples} samples, {total_runs} total runs (workers={args.workers}, dry_run={args.dry_run}) ===")

    for sample in sorted(by_sample.keys()):
        status = sync_sample(
            sample=sample,
            runs=by_sample[sample],
            dest_dir=args.dest_dir,
            workers=args.workers,
            invalidate_bams_dir=args.invalidate_bams_dir,
            verify_merged_gzip=not args.skip_merged_gzip_test,
            dry_run=args.dry_run,
        )
        counts[status] += 1

    print("=== Summary ===", dict(counts))


if __name__ == "__main__":
    main()
