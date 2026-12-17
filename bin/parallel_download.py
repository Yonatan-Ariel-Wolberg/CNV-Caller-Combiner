#!/usr/bin/env python3
"""
Purpose:
    Multi-threaded HTTP range-request downloader with automatic single-stream
    fallback, strict HTTP 206 & byte-length verification, thread-exception propagation,
    gzip/tar archive integrity verification, and optional SHA-256 checksum validation.
Usage:
    python3 bin/parallel_download.py <URL> <output_path> [num_threads] [--sha256 <hex>]
Inputs:
    URL         : Remote archive URL (e.g. AnnotSV Annotations_Human_*.tar.gz).
    output_path : Destination file path on local/cluster storage.
    num_threads : Optional concurrent range-request worker count (default: 16).
    --sha256    : Optional expected SHA-256 hex digest for supply-chain verification.
Outputs:
    Verified downloaded archive at <output_path> (deleted if integrity/checksum fails).
Author/Context: CNV-Caller-Combiner Nextflow Pipeline (DOWNLOAD_ANNOTSV_DB)
"""

import argparse
import concurrent.futures
import hashlib
import os
import shutil
import sys
import tarfile
import time
import urllib.request

# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide standalone fallbacks when invoked outside the pipeline repository layout
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Write suppressed exception details to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Run fn directly when shared diagnostic helpers are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    """Parse positional download parameters and optional SHA-256 checksum."""
    parser = argparse.ArgumentParser(description="Verified parallel HTTP range downloader.")
    parser.add_argument("url", help="Remote file URL.")
    parser.add_argument("output_path", help="Local destination path.")
    parser.add_argument("num_threads", nargs="?", type=int, default=16, help="Worker thread count (default: 16).")
    parser.add_argument("--sha256", default=None, help="Optional expected SHA-256 hex digest.")
    return parser.parse_args()


def download_segment(url, start_byte, end_byte, part_num, temp_dir):
    """Download a single inclusive HTTP byte range with retry backoff and exact length verification."""
    # Calculate expected segment length and attach an explicit HTTP Range header
    expected_len = end_byte - start_byte + 1
    part_path = os.path.join(temp_dir, f"part_{part_num}")
    req = urllib.request.Request(url)
    req.add_header("Range", f"bytes={start_byte}-{end_byte}")

    # Retry transient socket or HTTP failures up to 5 times with exponential backoff
    attempts = 5
    last_err = None
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(req, timeout=60) as response:
                status = getattr(response, "status", response.getcode())
                # Require HTTP 206 Partial Content so a full-file HTTP 200 response cannot corrupt stitching
                if status != 206:
                    raise RuntimeError(
                        f"Server ignored Range request for segment {part_num}: expected HTTP 206, got HTTP {status}."
                    )
                # Stream the segment to disk in 1 MiB chunks to bound worker memory usage
                written = 0
                with open(part_path, "wb") as fh:
                    while True:
                        chunk = response.read(1024 * 1024)
                        if not chunk:
                            break
                        fh.write(chunk)
                        written += len(chunk)
            # Fail immediately if the server closed the stream early
            if written != expected_len:
                raise IOError(
                    f"Segment {part_num} truncated: expected {expected_len} bytes, got {written} bytes."
                )
            print(f"Segment {part_num} downloaded successfully ({written} bytes).")
            return part_path
        except Exception as e:
            last_err = e
            # Remove any incomplete part file before retrying
            if os.path.exists(part_path):
                try:
                    os.remove(part_path)
                except OSError:
                    pass
            print(f"Attempt {attempt + 1}/{attempts} failed for segment {part_num}: {e}", file=sys.stderr)
            if attempt + 1 < attempts:
                time.sleep(min(2 ** attempt, 16))
    raise RuntimeError(f"Failed to download segment {part_num} after {attempts} attempts: {last_err}")


def download_single_stream(url, out_path, expected_size=None):
    """Download a remote file sequentially when HTTP range requests are unsupported or unnecessary."""
    attempts = 3
    last_err = None
    # Retry up to 3 times on network hiccups, removing partial outputs between attempts
    for attempt in range(attempts):
        try:
            written = 0
            # Stream in 1 MiB chunks to avoid buffering multi-gigabyte archives in RAM
            with urllib.request.urlopen(url, timeout=120) as response, open(out_path, "wb") as fh:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    fh.write(chunk)
                    written += len(chunk)
            # Verify downloaded length matches Content-Length when reported by the server
            if expected_size is not None and written != expected_size:
                raise IOError(f"Single-stream download truncated: expected {expected_size} bytes, got {written}.")
            print(f"Single-stream download complete ({written} bytes).")
            return
        except Exception as e:
            last_err = e
            if os.path.exists(out_path):
                try:
                    os.remove(out_path)
                except OSError:
                    pass
            print(f"Single-stream attempt {attempt + 1}/{attempts} failed: {e}", file=sys.stderr)
            if attempt + 1 < attempts:
                time.sleep(min(2 ** attempt, 16))
    raise RuntimeError(f"Single-stream download failed after {attempts} attempts: {last_err}")


def verify_download(out_path, expected_size=None, expected_sha256=None):
    """Verify file existence, byte length, optional SHA-256 digest, and tar.gz archive integrity."""
    # Check file existence and exact byte size against HTTP Content-Length
    if not os.path.exists(out_path):
        raise FileNotFoundError(f"Downloaded file missing: {out_path}")

    actual_size = os.path.getsize(out_path)
    if expected_size is not None and actual_size != expected_size:
        raise IOError(f"Downloaded size mismatch: expected {expected_size} bytes, got {actual_size} bytes.")

    # Compute streaming SHA-256 digest when an expected hash was supplied
    if expected_sha256:
        h = hashlib.sha256()
        with open(out_path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        actual_hex = h.hexdigest().lower()
        if actual_hex != expected_sha256.strip().lower():
            raise ValueError(
                f"SHA-256 checksum mismatch for {out_path}: expected {expected_sha256}, got {actual_hex}."
            )
        print(f"SHA-256 checksum verified: {actual_hex}")

    # Walk gzipped tar headers to catch corrupt or truncated archives before extraction
    if out_path.endswith((".tar.gz", ".tgz")):
        print("Verifying gzip/tar archive integrity...")
        with tarfile.open(out_path, "r:gz") as tar:
            tar.getnames()
        print("Archive integrity verified (not corrupted).")


def main():
    """Probe remote HTTP capabilities, execute parallel or fallback download, and verify integrity."""
    args = parse_args()
    url = args.url
    out_path = args.output_path
    num_threads = max(1, int(args.num_threads))

    # Send an HTTP HEAD probe to determine Content-Length and byte-range support
    print(f"Retrieving headers from {url}...")
    req = urllib.request.Request(url, method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            headers = resp.info()
            content_length = headers.get("Content-Length")
            accept_ranges = (headers.get("Accept-Ranges") or "").strip().lower()
    except Exception as e:
        print(f"Failed to get headers: {e}", file=sys.stderr)
        sys.exit(1)

    total_size = int(content_length) if content_length and content_length.isdigit() else None
    if total_size is not None:
        print(f"Total file size: {total_size / (1024 * 1024):.2f} MB")

    # Enable parallel HTTP 206 transfers only when the server advertises byte ranges and file size is sufficient
    start_time = time.time()
    use_parallel = (
        accept_ranges == "bytes"
        and total_size is not None
        and total_size >= num_threads * 1024
        and num_threads > 1
    )

    if not use_parallel:
        print("Using verified single-stream download...")
        download_single_stream(url, out_path, expected_size=total_size)
    else:
        # Partition the total byte length into contiguous inclusive ranges across worker threads
        temp_dir = out_path + ".parts"
        os.makedirs(temp_dir, exist_ok=True)
        segment_size = total_size // num_threads
        ranges = []
        for i in range(num_threads):
            start_byte = i * segment_size
            end_byte = (i + 1) * segment_size - 1 if i < num_threads - 1 else total_size - 1
            ranges.append((start_byte, end_byte, i))

        # Download all byte segments concurrently and reassemble in exact part order
        print(f"Launching {num_threads} threads for parallel HTTP 206 download...")
        try:
            with concurrent.futures.ThreadPoolExecutor(max_workers=num_threads) as executor:
                futures = [
                    executor.submit(download_segment, url, sb, eb, idx, temp_dir)
                    for sb, eb, idx in ranges
                ]
                for fut in futures:
                    # Propagates any worker exception immediately (no silent partial stitch)
                    fut.result()

            # Stitch verified parts sequentially into the final archive and remove each part once copied
            print("All segments verified. Stitching segments together...")
            with open(out_path, "wb") as final_fh:
                for i in range(num_threads):
                    part_path = os.path.join(temp_dir, f"part_{i}")
                    with open(part_path, "rb") as part_fh:
                        shutil.copyfileobj(part_fh, final_fh, length=1024 * 1024)
                    os.remove(part_path)
        finally:
            # Always clean up the temporary staging directory on success or failure
            if os.path.isdir(temp_dir):
                shutil.rmtree(temp_dir, ignore_errors=True)

    # Always verify size, optional SHA-256, and tar/gzip integrity on BOTH parallel and fallback paths
    try:
        verify_download(out_path, expected_size=total_size, expected_sha256=args.sha256)
    except Exception as e:
        # Delete any corrupted file so Nextflow cache resumption cannot reuse a broken archive
        print(f"Error: Downloaded archive failed verification: {e}", file=sys.stderr)
        if os.path.exists(out_path):
            os.remove(out_path)
        sys.exit(2)

    # Report total elapsed transfer and verification time
    duration = time.time() - start_time
    print(f"Download complete! Verified and saved to {out_path} in {duration:.2f} seconds.")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "parallel_download.py"))
