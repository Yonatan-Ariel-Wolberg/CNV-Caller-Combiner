#!/usr/bin/env bash
# =============================================================================
# reindex_bams.sh: Re-indexes all BAMs in parallel to standard BAI format (BAI\x01)
# =============================================================================
set -euo pipefail

# Target cohort directory of converted BAMs and optional HPC samtools environment module
BAM_DIR="/path/to/workspace/2-test-cnv-caller-combiner/converted_bams"
module load samtools/1.23 || true

echo "Scanning BAM files in ${BAM_DIR}..."

# Inspect a single BAM's companion .bai magic header; rebuild a standard BAI\x01 index
# (replacing any CSI or missing index) and synchronise its mtime to the BAM file.
reindex_one() {
    bam="$1"
    bai="${bam}.bai"
    # Read the leading 4-byte format signature from the existing index (if present)
    magic=$(head -c 4 "$bai" 2>/dev/null || true)
    if [ "$magic" != $'BAI\x01' ]; then
        echo "[RE-INDEX] Re-indexing $(basename "$bam") to true BAI format..."
        rm -f "$bai"
        # Force canonical BAI indexing with 2 BGZF threads and align timestamp for GATK/Picard
        samtools index -b -@ 2 "$bam"
        touch -r "$bam" "$bai" 2>/dev/null || true
    else
        echo "[OK] $(basename "$bam") already has valid BAI format."
    fi
}
# Export reindex_one so xargs child bash shells can invoke it across 12 parallel workers
export -f reindex_one

# Fan out parallel BAI validation and repair across every BAM under BAM_DIR
find "${BAM_DIR}" -name "*.bam" | xargs -n 1 -P 12 -I {} bash -c 'reindex_one "{}"'

# Run a post-repair Python verification pass asserting every index carries the BAI\x01 header
echo "=========================================================================="
echo "Verification Summary:"
python3 -c '
import glob
bais = glob.glob("/path/to/workspace/2-test-cnv-caller-combiner/converted_bams/*.bam.bai")
valid = 0
for f in bais:
    with open(f, "rb") as fh:
        if fh.read(4) == b"BAI\x01":
            valid += 1
print(f"Total BAI files: {len(bais)}")
print(f"Valid standard BAI (BAI\\x01): {valid}")
assert valid == len(bais) and len(bais) >= 90, "Not all BAMs have valid BAI indices!"
print("All BAM indices verified successfully!")
'
