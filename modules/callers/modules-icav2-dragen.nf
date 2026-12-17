#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: Illumina DRAGEN Germline Enrichment v4.4.6 (ICAv2 Cloud Wrapper)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & FPGA CLOUD ACCELERATION:
 * -------------------------------------------------------------------------------------------------
 * Illumina DRAGEN (Dynamic Read Analysis for GENomics) Germline Enrichment pipeline leverages
 * hardware-accelerated FPGA architecture to perform ultra-rapid, highly accurate variant calling.
 *
 * This module orchestrates cloud-based DRAGEN v4.4.6 execution via the Illumina Connected Analytics (ICAv2)
 * REST API, extracting both read-depth CNVs and split-read assembly structural variants:
 *   1. DRAGEN CNV Caller:
 *      - Implements tangent space projection against a Panel of Normals (PoN) or dynamically creates an
 *        in-run PoN (--cnv-enable-in-run-pon true), excluding extreme coverage outliers (.cnv.excluded_samples.txt.gz).
 *      - Models log2 coverage ratios across target bins using Heteroscedastic Segment Level Modeling (HSLM).
 *   2. DRAGEN SV Caller (Manta-derived):
 *      - Performs graph-based local de novo assembly of soft-clipped and split reads, discovering
 *        nucleotide-resolved breakends (BND), large deletions, insertions, tandem duplications, and inversions.
 *
 * PIPELINE WORKFLOW & ICAv2 CLOUD LIFECYCLE:
 * -------------------------------------------------------------------------------------------------
 * 1. Synchronous Cohort Size Gate (>= 5 samples required for in-run PoN before any cloud upload).
 * 2. Cloud Alignment Staging (UPLOAD_CRAM_FILES):
 *    Uploads local BAM/CRAM and index files to ICAv2 with strict status (.details.status // .status),
 *    upload exit-code verification, and ^fil\.[a-zA-Z0-9]+$ ID validation.
 * 3. Availability Verification (CHECK_FILE_STATUS):
 *    Uses --max-items 0 and clean_json to verify every uploaded CRAM/CRAI ID is AVAILABLE.
 * 4. Asynchronous Pipeline Launch & Telemetry Polling (START_ANALYSIS_BATCH, CHECK_ANALYSIS_STATUS):
 *    Polls with transient API error resilience and exits non-zero on FAILED/ABORTED/TIMEOUT.
 * 5. Run-Scoped Results Retrieval & Standardization (DOWNLOAD_ANALYSIS_OUTPUT -> BGZIP_SORT_INDEX_*):
 *    Stages *.cnv.vcf.gz and *.sv.vcf.gz directly through Nextflow output channels into centralized
 *    BGZIP_SORT_INDEX_VCF and BGZIP_SORT_INDEX_SV_VCF standardization (no redundant double-annotation).
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_VCF; BGZIP_SORT_INDEX_SV_VCF } from '../common/bgzip-sort-index.nf'

// =====================================================================================
// PROCESSES FOR ICAv2 DRAGEN GERMLINE ENRICHMENT
// =====================================================================================

outdir = file(params.outdir, type: 'dir')

// Inspired by a workflow by Reagan Cannell @ https://github.com/SBIMB/ica-elwazi/tree/main/nextflow_workflows/cram_input_dragen_ica_workflow

/**
 * Step 1: Idempotently stage each sample's CRAM/BAM and index file into the ICAv2 cloud project.
 * Checks for existing complete cloud objects, deletes PARTIAL/DELETED remnants, retries transient
 * network failures, and validates canonical `fil.<alnum>` object IDs before emitting manifest lines.
 */
process UPLOAD_CRAM_FILES {
    debug true
    tag "$sampleId"
    label 'icav2_dragen'
    maxForks params.maxUploadForks
    cpus 1
    time '4h'

    errorStrategy { task.exitStatus == 100 ? 'terminate' : 'retry' }
    maxRetries params.uploadRetries

    input:
    tuple val(sampleId), file(cramPair)

    output:
    path "data_upload.txt", emit: dataFile

    script:
    def projectId = params.projectId
    def uploadPath = params.icaUploadPath
    def cramCode = params.cramAnalysisDataCode
    def craiCode = params.cramIndexAnalysisDataCode
    def (cram_file, crai_file) = cramPair
    """
    #!/bin/bash
    set -euo pipefail

    # Stagger concurrent cloud uploads with 0-14 s jitter to prevent ICAv2 API rate-limit bursts
    sleep \$((RANDOM % 15))
    : > data_upload.txt

    # Strip any CLI warning banners preceding the JSON response body
    clean_json() { sed -n '/^{/,\$p'; }

    # Reuse an existing healthy ICAv2 file ID or perform a timeout-guarded fresh upload
    get_or_upload_file() {
        local fpath=\$1
        local folder=\$2
        local pid=\$3
        local fname=\$(basename "\$fpath")

        # Query exact filename match inside the target ICAv2 staging folder
        local list_raw=\$(icav2 projectdata list --project-id "\$pid" --parent-folder "\$folder" --file-name "\$fname" --match-mode EXACT -o json 2>&1 || true)
        local existing_id=\$(echo "\$list_raw" | clean_json | jq -r --arg n "\$fname" '.items[]? | select((.details.name // .name) == \$n) | .id // empty' 2>/dev/null | head -n 1 | tr -d '\\r[:space:]' || true)
        local existing_status=\$(echo "\$list_raw" | clean_json | jq -r --arg n "\$fname" '.items[]? | select((.details.name // .name) == \$n) | (.details.status // .status // empty)' 2>/dev/null | head -n 1 | tr -d '\\r[:space:]' || true)

        if [[ "\$existing_id" =~ ^fil\\.[a-zA-Z0-9]+\$ ]]; then
            # Purge partial/deleted cloud artifacts; otherwise confirm object availability and reuse ID
            if [ "\$existing_status" = "PARTIAL" ] || [ "\$existing_status" = "DELETED" ]; then
                echo "[DRAGEN UPLOAD] Removing incomplete/deleted existing object \$existing_id (status=\$existing_status) for \$fname" >&2
                icav2 projectdata delete "\$existing_id" --project-id "\$pid" >/dev/null 2>&1 || true
            else
                local chk_raw=\$(icav2 projectdata get "\$existing_id" --project-id "\$pid" -o json 2>&1 || true)
                local chk_id=\$(echo "\$chk_raw" | clean_json | jq -r '.id // empty' 2>/dev/null | tr -d '\\r[:space:]' || true)
                local chk_status=\$(echo "\$chk_raw" | clean_json | jq -r '(.details.status // .status // empty)' 2>/dev/null | tr -d '\\r[:space:]' || true)
                if [ "\$chk_id" = "\$existing_id" ] && [ "\$chk_status" != "PARTIAL" ] && [ "\$chk_status" != "DELETED" ]; then
                    echo "\$existing_id"
                    return 0
                fi
            fi
        fi

        # Dereference staged symlink and upload under a 1-hour walltime guard
        local real_fpath=\$(realpath "\$fpath")
        local rc=0
        local upload_raw
        upload_raw=\$(timeout 3600 icav2 projectdata upload "\$real_fpath" "\$folder" --project-id "\$pid" -o json 2>&1) || rc=\$?
        if [ "\$rc" -ne 0 ]; then
            echo "[DRAGEN UPLOAD ERROR] icav2 upload failed (rc=\$rc) for \$fname: \$upload_raw" >&2
            return 1
        fi

        # Parse newly created ICAv2 file ID from JSON (with regex fallback) and enforce strict format
        local new_id=\$(echo "\$upload_raw" | clean_json | jq -r '.id // empty' 2>/dev/null | tr -d '\\r[:space:]' || true)
        if [ -z "\$new_id" ] || [ "\$new_id" = "null" ]; then
            new_id=\$(echo "\$upload_raw" | grep -oE 'fil\\.[a-zA-Z0-9]+' | head -n 1 | tr -d '\\r[:space:]' || true)
        fi

        if [[ ! "\$new_id" =~ ^fil\\.[a-zA-Z0-9]+\$ ]]; then
            echo "[DRAGEN UPLOAD ERROR] Failed to parse valid ICAv2 file ID ('\$new_id') for \$fname. Raw output: \$upload_raw" >&2
            return 1
        fi

        echo "\$new_id"
    }

    # Upload both primary alignment and companion index file, then record ICAv2 IDs
    CRAM_ID=\$(get_or_upload_file "${cram_file}" "${uploadPath}" "${projectId}")
    CRAI_ID=\$(get_or_upload_file "${crai_file}" "${uploadPath}" "${projectId}")

    if [[ ! "\$CRAM_ID" =~ ^fil\\.[a-zA-Z0-9]+\$ ]] || [[ ! "\$CRAI_ID" =~ ^fil\\.[a-zA-Z0-9]+\$ ]]; then
        echo "[DRAGEN UPLOAD ERROR] Invalid CRAM_ID='\$CRAM_ID' or CRAI_ID='\$CRAI_ID' for sample ${sampleId}" >&2
        exit 1
    fi

    echo "sampleId:${sampleId}" >> data_upload.txt
    echo "${cramCode}:\$CRAM_ID" >> data_upload.txt
    echo "${craiCode}:\$CRAI_ID" >> data_upload.txt
    """
}

/**
 * Step 2: Append static pre-staged ICAv2 reference asset IDs (DRAGEN multigenome hash table,
 * capture target BED, and CRAM reference FASTA) to the aggregated upload manifest.
 */
process GET_STATIC_FILES {
    debug true
    tag "Validating Static Files"
    label 'icav2_dragen'
    cpus 1

    input:
    path(dataFile)

    output:
    path "data_static.txt", emit: dataFile

    script:
    def refCode = params.referenceAnalysisDataCode
    def refId = params.referenceFileId
    def bedCode = params.targetBedAnalysisDataCode
    def bedId = params.targetBedFileId
    def cramRefCode = params.cramReferenceAnalysisDataCode
    def cramRefId = params.cramReferenceFileId
    """
    #!/bin/bash
    set -euo pipefail
    # Append immutable cloud reference, target BED, and CRAM FASTA file IDs to manifest
    cat ${dataFile} > data_static.txt
    echo "${refCode}:${refId}" >> data_static.txt
    echo "${bedCode}:${bedId}" >> data_static.txt
    echo "${cramRefCode}:${cramRefId}" >> data_static.txt
    """
}

/**
 * Step 3: Poll ICAv2 projectdata status using unpaginated listing (`--max-items 0`) until
 * every uploaded CRAM/CRAI object ID transitions to AVAILABLE, failing fast on FAILED/DELETED.
 */
process CHECK_FILE_STATUS {
    debug true
    tag "Checking Folder Status"
    label 'icav2_dragen'
    cpus 1

    input:
    path(dataFile)

    output:
    path "data_checked.txt", emit: dataFile

    script:
    def projectId = params.projectId
    def uploadPath = params.icaUploadPath
    def interval = params.fileStatusCheckInterval
    def limit = params.fileStatusCheckLimit
    def cramCode = params.cramAnalysisDataCode
    def craiCode = params.cramIndexAnalysisDataCode
    """
    #!/bin/bash
    set -euo pipefail
    cat ${dataFile} > data_checked.txt

    clean_json() { sed -n '/^{/,\$p'; }

    # Build authoritative list of all uploaded CRAM/CRAI file IDs from dataFile
    grep -E "^(${cramCode}|${craiCode}):" "${dataFile}" \\
        | cut -f2- -d: | tr -d '\\r[:space:]' | awk 'NF' | LC_ALL=C sort -u > expected_ids.txt
    expected_count=\$(wc -l < expected_ids.txt)
    if [ "\$expected_count" -eq 0 ]; then
        echo "[DRAGEN ERROR] No uploaded CRAM/CRAI file IDs found in ${dataFile}." >&2
        exit 1
    fi

    check_count=0
    while true; do
        ((check_count+=1))
        echo "Attempt \${check_count}/${limit} (verifying \${expected_count} uploaded files)..."

        rc=0
        list_raw=\$(icav2 projectdata list --project-id "${projectId}" --parent-folder "${uploadPath}" --max-items 0 -o json 2>&1) || rc=\$?
        list_json=\$(echo "\$list_raw" | clean_json)

        if [ "\$rc" -ne 0 ] || [ -z "\$list_json" ]; then
            echo "Warning: ICAv2 API hiccup during projectdata list (rc=\$rc). Retrying..." >&2
        else
            # Abort immediately if any expected file entered a terminal failed/deleted state
            echo "\$list_json" | jq -r '.items[]? | select((.details.status // .status) == "FAILED" or (.details.status // .status) == "DELETED") | .id // empty' 2>/dev/null | LC_ALL=C sort -u > bad_ids.txt || : > bad_ids.txt
            bad_matches=\$(comm -12 expected_ids.txt bad_ids.txt)
            if [ -n "\$bad_matches" ]; then
                echo "[DRAGEN ERROR] Uploaded files entered FAILED/DELETED state: \$bad_matches" >&2
                exit 1
            fi

            # Verify every expected uploaded file ID is strictly AVAILABLE
            echo "\$list_json" | jq -r '.items[]? | select((.details.status // .status) == "AVAILABLE") | .id // empty' 2>/dev/null | LC_ALL=C sort -u > avail_ids.txt || : > avail_ids.txt
            missing_ids=\$(comm -23 expected_ids.txt avail_ids.txt)
            if [ -z "\$missing_ids" ]; then
                echo "All \${expected_count} uploaded files verified AVAILABLE in ICAv2."
                break
            else
                n_missing=\$(echo "\$missing_ids" | wc -l)
                echo "\${n_missing}/\${expected_count} uploaded files still syncing. Waiting..."
            fi
        fi

        if [ "\${check_count}" -ge ${limit} ]; then
            echo "[DRAGEN ERROR] Timeout waiting for uploaded files to become AVAILABLE." >&2
            exit 1
        fi
        sleep ${interval}
    done
    rm -f expected_ids.txt avail_ids.txt bad_ids.txt
    """
}

/**
 * Step 4: Submit the ICAv2 DRAGEN Germline Enrichment v4.4.6 batch analysis with in-run Panel
 * of Normals (>= 5 samples), GC-bias correction, CNV + Manta-derived SV calling, and QC reporting.
 */
process START_ANALYSIS_BATCH {
    debug true
    tag "Launch Batch Analysis"
    label 'icav2_dragen'
    cpus 1

    input:
    path(dataFile)

    output:
    path "data_analysis.txt", emit: dataFile

    script:
    def projectId = params.projectId
    def pipelineId = params.pipelineId
    def storageSize = params.storageSize
    def userRefPrefix = params.userReference
    def samplesPerNode = params.samplesPerNode ?: 8

    def cramCode = params.cramAnalysisDataCode
    def craiCode = params.cramIndexAnalysisDataCode
    def refCode = params.referenceAnalysisDataCode
    def bedCode = params.targetBedAnalysisDataCode
    def cramRefCode = params.cramReferenceAnalysisDataCode
    """
    #!/bin/bash
    set -euo pipefail
    cat ${dataFile} > data_analysis.txt

    clean_json() { sed -n '/^{/,\$p'; }

    # Validate minimum 5 samples required for in-run panel of normals
    sample_count=\$(grep -c "^${cramCode}:" data_analysis.txt || true)
    if [ "\$sample_count" -lt 5 ]; then
        echo "Error: minimum 5 samples required for in-run panel of normals. Found \$sample_count." >&2
        exit 1
    fi
    echo "Sample count: \$sample_count (minimum 5 satisfied for in-run panel of normals)"

    # Parse static reference asset IDs and deduplicated CSV lists of uploaded CRAM/CRAI IDs
    ref_id=\$(grep '^${refCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')
    bed_id=\$(grep '^${bedCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')
    cram_ref_id=\$(grep '^${cramRefCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')

    cram_ids_list=\$(grep '^${cramCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]' | sort -u | paste -sd "," -)
    crai_ids_list=\$(grep '^${craiCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]' | sort -u | paste -sd "," -)

    user_ref="${userRefPrefix}-batch"

    # Launch DRAGEN v4.4.6 FPGA batch with in-run PoN, GC correction, CNV, and SV calling enabled
    rc=0
    analysis_response_raw=\$(icav2 projectpipelines start nextflow ${pipelineId} \\
        --project-id ${projectId} \\
        --user-reference "\${user_ref}" \\
        --storage-size ${storageSize} \\
        --input ${refCode}:\${ref_id} \\
        --input ${bedCode}:\${bed_id} \\
        --input ${cramRefCode}:\${cram_ref_id} \\
        --input ${cramCode}:\${cram_ids_list} \\
        --input ${craiCode}:\${crai_ids_list} \\
        --parameters enable_map_align:true \\
        --parameters enable_map_align_output:true \\
        --parameters output_format:CRAMv3.1 \\
        --parameters enable_duplicate_marking:true \\
        --parameters enable_variant_caller:true \\
        --parameters vc_emit_ref_confidence:GVCF \\
        --parameters vc_enable_vcf_output:true \\
        --parameters enable_cnv:true \\
        --parameters cnv_enable_in_run_pon:true \\
        --parameters cnv_enable_gcbias_correction:true \\
        --parameters enable_sv:true \\
        --parameters qc_coverage_report:cov_report \\
        --parameters qc_coverage_filters:"'mapq<20,bq<20'" \\
        --parameters qc_detect_contamination:true \\
        --parameters enable_variant_annotation:true \\
        --parameters samples_per_node:${samplesPerNode} 2>&1) || rc=\$?

    if [ "\$rc" -ne 0 ]; then
        echo "[DRAGEN LAUNCH ERROR] icav2 projectpipelines start failed (rc=\$rc): \$analysis_response_raw" >&2
        exit 1
    fi

    # Extract cloud analysis UUID and persist metadata for downstream polling and cleanup
    analysis_id=\$(echo "\$analysis_response_raw" | clean_json | jq -r ".id // empty" 2>/dev/null | tr -d '\\r[:space:]' || true)

    if [ -z "\${analysis_id}" ] || [ "\${analysis_id}" = "null" ]; then
        echo "[DRAGEN LAUNCH ERROR] Could not parse analysis ID from response: \$analysis_response_raw" >&2
        exit 1
    fi

    echo "analysisId:\${analysis_id}" >> data_analysis.txt
    echo "analysisRef:\${user_ref}" >> data_analysis.txt
    echo "batchMode:true" >> data_analysis.txt
    """
}

/**
 * Step 5: Poll ICAv2 cloud analysis state until SUCCEEDED, tolerating transient API errors
 * while terminating non-zero on FAILED, FAILED_FINAL, ABORTED, TIMED_OUT, or polling timeout.
 */
process CHECK_ANALYSIS_STATUS {
    debug true
    tag "Monitor Analysis"
    label 'icav2_dragen'
    cpus 1

    input:
    path(dataFile)

    output:
    path "data_status.txt", emit: dataFile

    script:
    def interval = params.analysisStatusCheckInterval
    def limit = params.analysisStatusCheckLimit
    def projectId = params.projectId
    """
    #!/bin/bash
    set -euo pipefail
    cat ${dataFile} > data_status.txt

    clean_json() { sed -n '/^{/,\$p'; }

    # Recover submitted ICAv2 analysis UUID from the launch manifest
    analysis_id=\$(grep '^analysisId:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')
    if [ -z "\${analysis_id}" ]; then
        echo "[DRAGEN ERROR] Missing analysisId in ${dataFile}." >&2
        exit 1
    fi

    # Poll cloud job status at configured interval up to analysisStatusCheckLimit attempts
    check_count=0
    while true; do
        ((check_count+=1))

        rc=0
        status_raw=\$(icav2 projectanalyses get "\${analysis_id}" --project-id "${projectId}" -o json 2>&1) || rc=\$?
        status=""
        if [ "\$rc" -eq 0 ]; then
            status=\$(echo "\${status_raw}" | clean_json | jq -r ".status // empty" 2>/dev/null | tr -d '\\r[:space:]' || true)
        fi

        # Distinguish transient REST glitches from terminal SUCCEEDED or failure states
        if [ -z "\${status}" ]; then
            echo "[DRAGEN WARNING] Transient API error polling analysis \${analysis_id} (attempt \${check_count}/${limit}, rc=\${rc}). Retrying..." >&2
        elif [ "\${status}" = "SUCCEEDED" ]; then
            echo "analysisStatus:SUCCEEDED" >> data_status.txt
            break
        elif [ "\${status}" = "FAILED" ] || [ "\${status}" = "FAILED_FINAL" ] || [ "\${status}" = "ABORTED" ] || [ "\${status}" = "TIMED_OUT" ]; then
            echo "analysisStatus:\${status}" >> data_status.txt
            echo "[DRAGEN ERROR] Cloud analysis \${analysis_id} terminated with status: \${status}" >&2
            exit 1
        else
            echo "[DRAGEN] Analysis \${analysis_id} status: \${status} (attempt \${check_count}/${limit})"
        fi

        if [ "\${check_count}" -ge ${limit} ]; then
            echo "analysisStatus:TIMEOUT" >> data_status.txt
            echo "[DRAGEN ERROR] Polling timeout reached for analysis \${analysis_id} after ${limit} attempts." >&2
            exit 1
        fi
        sleep ${interval}
    done
    """
}

/**
 * Step 6: Download completed DRAGEN outputs into an analysis-scoped workdir, optionally mirror
 * raw outputs to `localDownloadPath`, and stage CNV and SV VCFs cleanly via Nextflow channels.
 */
process DOWNLOAD_ANALYSIS_OUTPUT {
    debug true
    tag "Download Output"
    label 'icav2_dragen'
    cpus 1

    input:
    path(dataFile)

    output:
    path "data_final.txt", emit: dataFile
    path "staged_cnv_vcfs/*.cnv.vcf.gz", emit: cnv_vcfs
    path "staged_sv_vcfs/*.sv.vcf.gz", emit: sv_vcfs, optional: true

    script:
    def mirrorPath = params.get('localDownloadPath', null) ?: ""
    def projectId = params.projectId
    """
    #!/bin/bash
    set -euo pipefail
    cat ${dataFile} > data_final.txt

    clean_json() { sed -n '/^{/,\$p'; }

    # Guard against downloading outputs from any non-SUCCEEDED analysis manifest
    status=\$(grep '^analysisStatus:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')
    analysis_id=\$(grep '^analysisId:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')

    if [ "\$status" != "SUCCEEDED" ]; then
        echo "[DRAGEN ERROR] Cannot download outputs for analysis '\${analysis_id}' with status '\${status}'." >&2
        exit 1
    fi

    # Resolve root ICAv2 output folder ID for the completed DRAGEN run
    output_raw=\$(icav2 projectanalyses output "\${analysis_id}" --project-id "${projectId}" -o json 2>&1)
    folder_id=\$(echo "\${output_raw}" | clean_json | jq -r ".items[0].data[0].dataId // empty" 2>/dev/null | tr -d '\\r[:space:]' || true)

    if [ -z "\${folder_id}" ] || [ "\${folder_id}" = "null" ]; then
        echo "[DRAGEN ERROR] Null/empty output folder ID for analysis '\${analysis_id}'. Raw output: \${output_raw}" >&2
        exit 1
    fi

    # Download into a run-scoped work directory to guarantee zero cross-run VCF contamination
    run_dl_dir="dragen_run_\${analysis_id}"
    mkdir -p "\${run_dl_dir}" staged_cnv_vcfs staged_sv_vcfs

    icav2 projectdata download "\${folder_id}" "\${run_dl_dir}" --project-id "${projectId}"

    # Optionally mirror raw DRAGEN output bundle to user-configured localDownloadPath
    if [ -n "${mirrorPath}" ]; then
        mkdir -p "${mirrorPath}/\${analysis_id}"
        cp -r "\${run_dl_dir}/." "${mirrorPath}/\${analysis_id}/" || true
    fi

    # Stage CNV and SV VCFs explicitly via Nextflow output channels
    cnv_count=0
    while IFS= read -r vcf; do
        [ -n "\$vcf" ] || continue
        cp "\$vcf" "staged_cnv_vcfs/\$(basename "\$vcf")"
        cnv_count=\$((cnv_count + 1))
    done < <(find "\${run_dl_dir}" -type f -name "*.cnv.vcf.gz" | LC_ALL=C sort)

    sv_count=0
    while IFS= read -r vcf; do
        [ -n "\$vcf" ] || continue
        cp "\$vcf" "staged_sv_vcfs/\$(basename "\$vcf")"
        sv_count=\$((sv_count + 1))
    done < <(find "\${run_dl_dir}" -type f -name "*.sv.vcf.gz" ! -name "*.cnv.vcf.gz" | LC_ALL=C sort)

    # Assert at least one CNV callset was downloaded before flagging cloud storage for cleanup
    if [ "\$cnv_count" -eq 0 ]; then
        echo "[DRAGEN ERROR] Downloaded output folder \${folder_id} contained 0 *.cnv.vcf.gz files." >&2
        exit 1
    fi

    echo "[DRAGEN] Staged \${cnv_count} CNV VCF(s) and \${sv_count} SV VCF(s) from analysis \${analysis_id}."
    echo "outputFolderId:\${folder_id}" >> data_final.txt
    echo "deleteData:true" >> data_final.txt
    """
}

/**
 * Step 7: Best-effort cloud cleanup deleting staged CRAM/CRAI objects and the cloud output
 * folder from ICAv2 after local retrieval succeeds (`errorStrategy 'ignore'`).
 */
process DELETE_DATA {
    debug true
    tag "Cleanup"
    label 'icav2_dragen'
    cpus 1
    errorStrategy 'ignore'

    input:
    path(dataFile)

    output:
    stdout

    script:
    def projectId = params.projectId
    def cramCode = params.cramAnalysisDataCode
    def craiCode = params.cramIndexAnalysisDataCode
    """
    #!/bin/bash
    # Purge transient ICAv2 uploads and output folder only when download completed cleanly
    delete_flag=\$(grep '^deleteData:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')
    if [ "\$delete_flag" = "true" ]; then
        for id in \$(grep '^${cramCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]'); do
            [ -n "\$id" ] && icav2 projectdata delete "\$id" --project-id "${projectId}" || true
        done
        for id in \$(grep '^${craiCode}:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]'); do
            [ -n "\$id" ] && icav2 projectdata delete "\$id" --project-id "${projectId}" || true
        done
        folder_id=\$(grep '^outputFolderId:' ${dataFile} | cut -f2- -d: | tr -d '\\r[:space:]')
        if [ -n "\${folder_id}" ] && [ "\${folder_id}" != "null" ]; then
            icav2 projectdata delete "\${folder_id}" --project-id "${projectId}" || true
        fi
    fi
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

/**
 * End-to-end Illumina ICAv2 DRAGEN Germline Enrichment v4.4.6 cloud subworkflow.
 * Enforces a synchronous >= 5 sample PoN barrier prior to cloud upload, orchestrates upload,
 * availability polling, FPGA batch calling, status monitoring, run-scoped download, cloud
 * cleanup, and centralized BGZF/tabix/INFO-TOOL standardisation for both CNV and SV callsets.
 */
workflow DRAGEN {
    take:
    cram_ch  // channel: tuple(sampleId, [cram_file, crai_file])

    main:
    // Synchronous barrier: validate minimum 5 samples required for in-run PoN BEFORE uploading any file
    validated_cram_ch = cram_ch
        .toList()
        .flatMap { list ->
            if (list.size() < 5) {
                error("Error: minimum 5 samples required for DRAGEN in-run panel of normals. Found ${list.size()}.")
            }
            return list
        }

    // Step 1: Upload CRAM/BAM and index files to ICAv2
    UPLOAD_CRAM_FILES(validated_cram_ch)

    // Step 2: Combine all per-sample upload metadata into a single file
    combined_upload_ch = UPLOAD_CRAM_FILES.out.dataFile
        .collectFile(name: 'combined_data.txt')

    // Step 3: Append static reference file IDs
    GET_STATIC_FILES(combined_upload_ch)

    // Step 4: Verify every uploaded CRAM/CRAI file ID is AVAILABLE
    CHECK_FILE_STATUS(GET_STATIC_FILES.out.dataFile)

    // Step 5: Launch DRAGEN Germline Enrichment batch analysis on ICAv2
    START_ANALYSIS_BATCH(CHECK_FILE_STATUS.out.dataFile)

    // Step 6: Monitor cloud analysis status until SUCCEEDED (exits non-zero on FAILED/ABORTED/TIMEOUT)
    CHECK_ANALYSIS_STATUS(START_ANALYSIS_BATCH.out.dataFile)

    // Step 7: Download outputs into run-scoped directory and emit staged CNV & SV VCF channels
    DOWNLOAD_ANALYSIS_OUTPUT(CHECK_ANALYSIS_STATUS.out.dataFile)

    // Step 8: Clean up temporary CRAM files and output folder from ICAv2
    DELETE_DATA(DOWNLOAD_ANALYSIS_OUTPUT.out.dataFile)

    // Step 9: Standardize CNV and SV VCFs via bgzip-sort-index.nf (single authoritative TOOL=DRAGEN annotation)
    BGZIP_SORT_INDEX_VCF(DOWNLOAD_ANALYSIS_OUTPUT.out.cnv_vcfs.flatten(), 'DRAGEN', 'out_DRAGEN')
    BGZIP_SORT_INDEX_SV_VCF(DOWNLOAD_ANALYSIS_OUTPUT.out.sv_vcfs.flatten(), 'DRAGEN', 'out_DRAGEN/sv_vcfs')

    emit:
    result           = DOWNLOAD_ANALYSIS_OUTPUT.out.dataFile
    annotated_vcfs   = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
    sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
    sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
    sv_vcf           = BGZIP_SORT_INDEX_SV_VCF.out.sorted_vcf
    sv_vcf_index     = BGZIP_SORT_INDEX_SV_VCF.out.sorted_vcf_index
    sv_vcf_tuple     = BGZIP_SORT_INDEX_SV_VCF.out.sv_vcf_tuple
}
