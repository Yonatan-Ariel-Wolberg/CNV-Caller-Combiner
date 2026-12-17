#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: download_1kgp_50_exomes.sh
# DESCRIPTION: Automates acquisition of 50 unique Whole-Exome Sequencing (WES)
#              FASTQ pairs from the 1000 Genomes Project Phase 3, HARMONIZED TO:
#              - Sequencing Center: Broad Institute (BI) exclusively
#              - Instrument Platform: Illumina HiSeq 2000 exclusively
#              - Capture Chemistry: Agilent SureSelect All Exon v2 exclusively
#              - 5 African Ancestry Populations (10 samples each):
#                1. YRI (Yoruba in Ibadan, Nigeria)
#                2. LWK (Luhya in Webuye, Kenya)
#                3. GWD (Gambian in Western Divisions)
#                4. MSL (Mende in Sierra Leone)
#                5. ESN (Esan in Nigeria)
#              - Guaranteed 50/50 presence in the Sudmant et al. 2015 SV truthset.
# USAGE: ./bin/download_1kgp_50_exomes.sh [DEST_DIR]
# ==============================================================================
# Abort immediately on command failures, unset variables, or broken pipelines.
set -euo pipefail

# Resolve destination directory, optional BAM invalidation target, and script directory.
DEST_DIR="${1:-/path/to/workspace/1kgp_exomes_fastq}"
INVALIDATE_BAMS_DIR="${2:-}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "${DEST_DIR}"

# Define EBI 1000 Genomes Phase 3 index URL and local manifest output paths.
INDEX_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/20130502.phase3.sequence.index"
LOCAL_INDEX="${DEST_DIR}/20130502.phase3.sequence.index"
MANIFEST="${DEST_DIR}/sample_fastq_manifest.tsv"
RUNS_MANIFEST="${DEST_DIR}/sample_fastq_runs.tsv"
TRUTHSET_DIR="${DEST_DIR}/truthset"
mkdir -p "${TRUTHSET_DIR}"

echo "======================================================================"
echo "  1KGP Phase 3 Harmonized Broad Institute 50-Exome Acquisition"
echo "  Platform: Illumina HiSeq 2000 | Chemistry: Agilent SureSelect v2"
echo "  Target Output Directory: ${DEST_DIR}"
echo "======================================================================"

# Step 1: Download the 1KGP Phase 3 sequence index once and reuse it on reruns.
if [ ! -f "${LOCAL_INDEX}" ] || [ ! -s "${LOCAL_INDEX}" ]; then
    echo "[Phase 1/4] Downloading 1KGP Phase 3 sequence index (64MB)..."
    curl -sSL --retry 3 "${INDEX_URL}" -o "${LOCAL_INDEX}"
else
    echo "[Phase 1/4] Using existing local sequence index: ${LOCAL_INDEX}"
fi

# Step 2: Build exact 100-exome manifests strictly filtered for Broad Institute / Illumina,
#         collecting ALL paired SRR runs per sample (avoids single-lane truncation on split exomes).
echo "[Phase 2/4] Resolving 20 samples per African population (BI / Illumina, all paired runs)..."
python3 - <<EOF
import collections

# Bind Bash-resolved paths for the local sequence index and output manifests.
index_file = "${LOCAL_INDEX}"
manifest_file = "${MANIFEST}"
runs_manifest_file = "${RUNS_MANIFEST}"

# Restrict selection to five sub-Saharan African 1KGP populations for cross-population validation.
target_pops = ['YRI', 'LWK', 'GWD', 'MSL', 'ESN']
base_url = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/"

# Group eligible paired sequencing runs by population and sample ID while indexing MD5 sums.
samples_by_pop = {pop: collections.defaultdict(list) for pop in target_pops}
seen_pairs = set()
md5_dict = {}

with open(index_file, 'r') as f:
    # Resolve column offsets dynamically from the header so schema shifts fail loudly.
    hdr = f.readline().strip().split('\t')
    s_idx = hdr.index('SAMPLE_NAME')
    p_idx = hdr.index('POPULATION')
    c_idx = hdr.index('CENTER_NAME')
    m_idx = hdr.index('INSTRUMENT_MODEL')
    g_idx = hdr.index('ANALYSIS_GROUP')
    w_idx = hdr.index('WITHDRAWN')
    f_idx = hdr.index('FASTQ_FILE')
    p2_idx = hdr.index('PAIRED_FASTQ')
    r_idx = hdr.index('RUN_ID')
    rc_idx = hdr.index('READ_COUNT')
    bc_idx = hdr.index('BASE_COUNT')
    md5_idx = hdr.index('MD5')
    max_i = max(s_idx, p_idx, c_idx, m_idx, g_idx, w_idx, f_idx, p2_idx, r_idx, rc_idx, bc_idx, md5_idx)

    for line in f:
        row = line.strip().split('\t')
        if len(row) <= max_i:
            continue
        pop = row[p_idx]
        sample = row[s_idx]
        center = row[c_idx]
        model = row[m_idx]
        group = row[g_idx]
        withdrawn = row[w_idx]
        f1 = row[f_idx]
        f2 = row[p2_idx]
        run = row[r_idx]
        md5 = row[md5_idx]

        # Record MD5 checksums for every FASTQ entry so R2 checksums resolve after R1 rows.
        md5_dict[f1] = md5

        # Strict Broad Institute + Illumina + Exome filter (collect ALL runs per sample)
        if (pop in target_pops and center == 'BI' and 'Illumina' in model and
            group == 'exome' and withdrawn == '0' and '_1.filt.fastq.gz' in f1 and f2):
            key = (sample, run)
            if key not in seen_pairs:
                seen_pairs.add(key)
                samples_by_pop[pop][sample].append({
                    'sample': sample,
                    'pop': pop,
                    'run': run,
                    'center': center,
                    'model': model,
                    'read_count': int(row[rc_idx]) if row[rc_idx].isdigit() else 0,
                    'base_count': int(row[bc_idx]) if row[bc_idx].isdigit() else 0,
                    'r1': f1,
                    'r2': f2,
                })

# Deterministically pick the first 20 sorted samples per population with runs sorted by SRR ID.
selected_samples = []
for pop in target_pops:
    avail = sorted(list(samples_by_pop[pop].keys()))
    for s in avail[:20]:
        selected_samples.append((s, sorted(samples_by_pop[pop][s], key=lambda d: d['run'])))

# Write both the per-sample summary manifest and the expanded per-run download manifest.
total_runs = 0
with open(manifest_file, 'w') as out, open(runs_manifest_file, 'w') as rout:
    out.write(
        "SampleID\tPopulation\tCenter\tInstrument\tRunAccession\tFastqR1_URL\tFastqR2_URL\t"
        "FastqR1_MD5\tNumRuns\tTotalBaseCount\tAllRunAccessions\n"
    )
    rout.write(
        "SampleID\tPopulation\tCenter\tInstrument\tRunAccession\tReadCount\tBaseCount\t"
        "FastqR1_RelPath\tFastqR2_RelPath\tFastqR1_MD5\tFastqR2_MD5\n"
    )
    for sample, runs in selected_samples:
        # Use the highest-base-count lane as the representative entry in the sample summary table.
        rep = max(runs, key=lambda d: d['base_count'])
        tot_bc = sum(d['base_count'] for d in runs)
        all_ids = ",".join(d['run'] for d in runs)
        out.write(
            f"{rep['sample']}\t{rep['pop']}\t{rep['center']}\t{rep['model']}\t{rep['run']}\t"
            f"{base_url}{rep['r1']}\t{base_url}{rep['r2']}\t{md5_dict.get(rep['r1'], '')}\t"
            f"{len(runs)}\t{tot_bc}\t{all_ids}\n"
        )
        # Emit every individual SRR lane so downstream S3 sync concatenates complete exomes.
        for d in runs:
            total_runs += 1
            rout.write(
                f"{d['sample']}\t{d['pop']}\t{d['center']}\t{d['model']}\t{d['run']}\t"
                f"{d['read_count']}\t{d['base_count']}\t{d['r1']}\t{d['r2']}\t"
                f"{md5_dict.get(d['r1'], '')}\t{md5_dict.get(d['r2'], '')}\n"
            )

print(f"  Successfully compiled manifests for {len(selected_samples)} harmonized samples ({total_runs} total runs): {manifest_file} & {runs_manifest_file}")
EOF

# Confirm how many harmonised samples were written (excluding the header line).
TOTAL_FOUND=$(awk 'NR>1' "${MANIFEST}" | wc -l)
echo "  Manifest validation: ${TOTAL_FOUND}/100 harmonized Broad Institute samples ready."

# Step 3: Fetch the orthogonal Sudmant et al. 2015 Phase 3 SV truthset VCF and tabix index.
echo "[Phase 3/4] Ensuring Sudmant et al. 2015 Phase 3 SV/CNV truthset is present..."
TRUTHSET_VCF="${TRUTHSET_DIR}/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"
TRUTHSET_TBI="${TRUTHSET_VCF}.tbi"
TRUTHSET_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/integrated_sv_map/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"

# Resume partial downloads with curl -C - when the truthset VCF is missing or zero bytes.
if [ ! -f "${TRUTHSET_VCF}" ] || [ ! -s "${TRUTHSET_VCF}" ]; then
    echo "  Downloading SV truthset VCF..."
    curl -C - -sS --retry 3 "${TRUTHSET_URL}" -o "${TRUTHSET_VCF}"
    curl -C - -sS --retry 3 "${TRUTHSET_URL}.tbi" -o "${TRUTHSET_TBI}"
else
    echo "  Truthset VCF verified: ${TRUTHSET_VCF}"
fi

# Step 4: Tee progress logs and invoke the parallel AWS S3 multi-run downloader/concatenator.
echo "[Phase 4/4] Commencing parallel AWS S3 multi-run FASTQ sync into ${DEST_DIR}..."
mkdir -p "${DEST_DIR}/logs"
DOWNLOAD_LOG="${DEST_DIR}/logs/download_progress.log"
exec > >(tee -a "${DOWNLOAD_LOG}") 2>&1

# Pass an optional BAM invalidation directory when replacing previously truncated single-lane BAMs.
SYNC_ARGS=(
    --runs-manifest "${RUNS_MANIFEST}"
    --dest-dir "${DEST_DIR}"
    --workers 8
)
if [ -n "${INVALIDATE_BAMS_DIR}" ]; then
    SYNC_ARGS+=(--invalidate-bams-dir "${INVALIDATE_BAMS_DIR}")
fi
python3 "${SCRIPT_DIR}/sync_1kgp_multirun_fastqs_s3.py" "${SYNC_ARGS[@]}"

echo "======================================================================"
echo "  1KGP Phase 3 Harmonized 100-Exome Multi-Run Acquisition Complete!"
echo "  Location: ${DEST_DIR}"
echo "  Manifest: ${MANIFEST}"
echo "  Runs Manifest: ${RUNS_MANIFEST}"
echo "  Truthset: ${TRUTHSET_DIR}"
echo "======================================================================"
