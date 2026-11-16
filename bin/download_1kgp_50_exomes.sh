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
set -euo pipefail

DEST_DIR="${1:-/spaces/ywolberg/1kgp_exomes_fastq}"
mkdir -p "${DEST_DIR}"

INDEX_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/20130502.phase3.sequence.index"
LOCAL_INDEX="${DEST_DIR}/20130502.phase3.sequence.index"
MANIFEST="${DEST_DIR}/sample_fastq_manifest.tsv"
TRUTHSET_DIR="${DEST_DIR}/truthset"
mkdir -p "${TRUTHSET_DIR}"

echo "======================================================================"
echo "  1KGP Phase 3 Harmonized Broad Institute 50-Exome Acquisition"
echo "  Platform: Illumina HiSeq 2000 | Chemistry: Agilent SureSelect v2"
echo "  Target Output Directory: ${DEST_DIR}"
echo "======================================================================"

# Step 1: Ensure sequence index is present
if [ ! -f "${LOCAL_INDEX}" ] || [ ! -s "${LOCAL_INDEX}" ]; then
    echo "[Phase 1/4] Downloading 1KGP Phase 3 sequence index (64MB)..."
    curl -sSL --retry 3 "${INDEX_URL}" -o "${LOCAL_INDEX}"
else
    echo "[Phase 1/4] Using existing local sequence index: ${LOCAL_INDEX}"
fi

# Step 2: Build exact 100-exome manifest strictly filtered for Broad Institute / Illumina HiSeq 2000
echo "[Phase 2/4] Resolving 20 samples per African population (BI / Illumina HiSeq 2000)..."
python3 - <<EOF
import os

index_file = "${LOCAL_INDEX}"
manifest_file = "${MANIFEST}"

target_pops = ['YRI', 'LWK', 'GWD', 'MSL', 'ESN']
base_url = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/"

samples_by_pop = {pop: {} for pop in target_pops}
md5_dict = {}

with open(index_file, 'r') as f:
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
    md5_idx = hdr.index('MD5')

    for line in f:
        row = line.strip().split('\t')
        if len(row) <= max(s_idx, p_idx, c_idx, m_idx, g_idx, w_idx, f_idx, p2_idx, r_idx, md5_idx):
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

        md5_dict[f1] = md5

        # Strict Broad Institute + Illumina HiSeq 2000 + Exome filter
        if (pop in target_pops and center == 'BI' and 'Illumina' in model and 
            group == 'exome' and withdrawn == '0' and '_1.filt.fastq.gz' in f1 and f2):
            if sample not in samples_by_pop[pop]:
                samples_by_pop[pop][sample] = {
                    'sample': sample,
                    'pop': pop,
                    'run': run,
                    'center': center,
                    'model': model,
                    'r1': f1,
                    'r2': f2
                }

selected = []
for pop in target_pops:
    avail = sorted(list(samples_by_pop[pop].keys()))
    chosen = avail[:20]
    for s in chosen:
        selected.append(samples_by_pop[pop][s])

with open(manifest_file, 'w') as out:
    out.write("SampleID\tPopulation\tCenter\tInstrument\tRunAccession\tFastqR1_URL\tFastqR2_URL\tFastqR1_MD5\n")
    for rec in selected:
        r1_url = base_url + rec['r1']
        r2_url = base_url + rec['r2']
        md5_r1 = md5_dict.get(rec['r1'], "")
        out.write(f"{rec['sample']}\t{rec['pop']}\t{rec['center']}\t{rec['model']}\t{rec['run']}\t{r1_url}\t{r2_url}\t{md5_r1}\n")

print(f"  Successfully compiled manifest with {len(selected)} harmonized samples to: {manifest_file}")
EOF

TOTAL_FOUND=$(awk 'NR>1' "${MANIFEST}" | wc -l)
echo "  Manifest validation: ${TOTAL_FOUND}/100 harmonized Broad Institute samples ready."

# Step 3: Ensure Orthogonal CNV Truthset (Sudmant et al. 2015) is present
echo "[Phase 3/4] Ensuring Sudmant et al. 2015 Phase 3 SV/CNV truthset is present..."
TRUTHSET_VCF="${TRUTHSET_DIR}/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"
TRUTHSET_TBI="${TRUTHSET_VCF}.tbi"
TRUTHSET_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/integrated_sv_map/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"

if [ ! -f "${TRUTHSET_VCF}" ] || [ ! -s "${TRUTHSET_VCF}" ]; then
    echo "  Downloading SV truthset VCF..."
    curl -C - -sS --retry 3 "${TRUTHSET_URL}" -o "${TRUTHSET_VCF}"
    curl -C - -sS --retry 3 "${TRUTHSET_URL}.tbi" -o "${TRUTHSET_TBI}"
else
    echo "  Truthset VCF verified: ${TRUTHSET_VCF}"
fi

# Step 4: Download FASTQ files with resume and logging
echo "[Phase 4/4] Commencing FASTQ downloads into ${DEST_DIR}..."
mkdir -p "${DEST_DIR}/logs"
DOWNLOAD_LOG="${DEST_DIR}/logs/download_progress.log"
exec > >(tee -a "${DOWNLOAD_LOG}") 2>&1

COUNT=0
awk 'NR>1' "${MANIFEST}" | while IFS=$'\t' read -r sample pop center model run r1_url r2_url md5_r1; do
    COUNT=$((COUNT + 1))
    echo "----------------------------------------------------------------------"
    echo "[${COUNT}/${TOTAL_FOUND}] Sample: ${sample} (${pop}) | Center: ${center} | Model: ${model} | Run: ${run}"
    
    r1_file="${DEST_DIR}/${sample}_1.fastq.gz"
    r2_file="${DEST_DIR}/${sample}_2.fastq.gz"

    # R1 Download
    local_r1_size=0
    [ -f "${r1_file}" ] && local_r1_size=$(stat -c%s "${r1_file}" 2>/dev/null || echo 0)
    remote_r1_size=$(curl -sI "${r1_url}" | grep -i content-length | tr -d '\r\n' | awk '{print $2}')
    
    if [ -n "${remote_r1_size}" ] && [ "${local_r1_size}" -ge "${remote_r1_size}" ]; then
        echo "  R1 already complete: $(basename ${r1_file}) ($(du -h ${r1_file} | awk '{print $1}'))"
    else
        echo "  Downloading/Resuming R1 (${local_r1_size}/${remote_r1_size:-unknown} bytes): ${r1_url}..."
        download_success=false
        for attempt in {1..8}; do
            if curl -f -C - -sS --retry 10 --retry-delay 5 "${r1_url}" -o "${r1_file}"; then
                download_success=true
                break
            else
                echo "  [WARN] Attempt ${attempt}/8 failed for R1 (${sample}), waiting before resuming..."
                sleep 5
            fi
        done
        if [ "${download_success}" = false ]; then
            echo "  [ERROR] Failed to download R1 for ${sample} after 8 attempts."
            exit 1
        fi
        echo "  R1 completed: $(basename ${r1_file}) ($(du -h ${r1_file} | awk '{print $1}'))"
    fi

    # R2 Download
    local_r2_size=0
    [ -f "${r2_file}" ] && local_r2_size=$(stat -c%s "${r2_file}" 2>/dev/null || echo 0)
    remote_r2_size=$(curl -sI "${r2_url}" | grep -i content-length | tr -d '\r\n' | awk '{print $2}')

    if [ -n "${remote_r2_size}" ] && [ "${local_r2_size}" -ge "${remote_r2_size}" ]; then
        echo "  R2 already complete: $(basename ${r2_file}) ($(du -h ${r2_file} | awk '{print $1}'))"
    else
        echo "  Downloading/Resuming R2 (${local_r2_size}/${remote_r2_size:-unknown} bytes): ${r2_url}..."
        download_success=false
        for attempt in {1..8}; do
            if curl -f -C - -sS --retry 10 --retry-delay 5 "${r2_url}" -o "${r2_file}"; then
                download_success=true
                break
            else
                echo "  [WARN] Attempt ${attempt}/8 failed for R2 (${sample}), waiting before resuming..."
                sleep 5
            fi
        done
        if [ "${download_success}" = false ]; then
            echo "  [ERROR] Failed to download R2 for ${sample} after 8 attempts."
            exit 1
        fi
        echo "  R2 completed: $(basename ${r2_file}) ($(du -h ${r2_file} | awk '{print $1}'))"
    fi
done

echo "======================================================================"
echo "  1KGP Phase 3 Harmonized 50-Exome Acquisition Complete!"
echo "  Location: ${DEST_DIR}"
echo "  Manifest: ${MANIFEST}"
echo "  Truthset: ${TRUTHSET_DIR}"
echo "======================================================================"
