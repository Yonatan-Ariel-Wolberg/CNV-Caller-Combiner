#!/bin/bash
# =============================================================================
# SCRIPT: combine_picard_qc_metrics.sh
# =============================================================================
# Purpose:
#   Aggregates Picard CollectHsMetrics (`*.hs_metrics.txt`) and
#   CollectInsertSizeMetrics (`*.insert_size_metrics.txt`) across all samples
#   in the current working directory into a single tab-delimited `qcs_metrics`
#   table for CLAMMS reference panel selection and cohort QC.
#
# Extracted HS Metrics columns (matched strictly by header name so column order
# remains safe across Picard versions):
#   - PCT_PF_UQ_READS
#   - AT_DROPOUT
#   - GC_DROPOUT
#   - ON_BAIT_VS_SELECTED
#   - PCT_TARGET_BASES_10X
#   - PCT_TARGET_BASES_50X
#
# Extracted Insert Size Metrics columns (matched by header name):
#   - MEDIAN_INSERT_SIZE (fallback: MEAN_INSERT_SIZE)
#
# Outputs:
#   - hs_metrics.txt           : Per-sample hybrid-selection metrics table
#   - insert_size_metrics.txt  : Per-sample insert-size table
#   - qcs_metrics              : Outer-joined combined QC table keyed on SAMPLE
# =============================================================================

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

# Enable nullglob so unmatched glob patterns expand to empty arrays rather than literal strings
# Collect all Picard HS and insert-size metric files staged into the task working directory
shopt -s nullglob
hs_files=( *.hs_metrics.txt )
ins_files=( *.insert_size_metrics.txt )

# Define canonical tab-delimited output headers shared with downstream CLAMMS KNN scripts
HS_HEADER="SAMPLE\tPCT_PF_UQ_READS\tAT_DROPOUT\tGC_DROPOUT\tON_BAIT_VS_SELECTED\tPCT_TARGET_BASES_10X\tPCT_TARGET_BASES_50X"
INS_HEADER="SAMPLE\tMEDIAN_INSERT_SIZE"

# If no Picard metric files exist (e.g. skipped QC stage), emit a valid header-only table so
# downstream R scripts degrade gracefully to SVD-PCA-only reference panel selection
if [ ${#hs_files[@]} -eq 0 ] && [ ${#ins_files[@]} -eq 0 ]; then
    printf "%b\tMEDIAN_INSERT_SIZE\n" "${HS_HEADER}" > qcs_metrics
    exit 0
fi

# Extract required hybrid-selection metrics from each sample's CollectHsMetrics report
# Columns are resolved strictly by header name rather than fixed index to remain immune
# to schema shifts across Picard releases; missing or '?' entries are normalised to NA
printf "%b\n" "${HS_HEADER}" > hs_metrics.txt
for hs_metrics in "${hs_files[@]}"; do
    # Derive canonical sample identifier by stripping the Picard HS metrics suffix
    sample="${hs_metrics%.hs_metrics.txt}"
    # Locate the '## METRICS CLASS' block, map column names to indices, and read the first data row
    awk -F'\t' -v OFS='\t' -v sample="${sample}" '
    BEGIN {
        in_table = 0;
        found_row = 0;
        n_req = split("PCT_PF_UQ_READS AT_DROPOUT GC_DROPOUT ON_BAIT_VS_SELECTED PCT_TARGET_BASES_10X PCT_TARGET_BASES_50X", req, " ");
    }
    {
        gsub(/\r$/, "");
    }
    /^## METRICS CLASS/ {
        in_table = 1;
        next;
    }
    in_table == 1 && NF > 0 {
        for (i = 1; i <= NF; i++) {
            col[$i] = i;
        }
        in_table = 2;
        next;
    }
    in_table == 2 {
        if ($0 ~ /^[[:space:]]*$/) {
            in_table = 0;
            next;
        }
        out = sample;
        for (k = 1; k <= n_req; k++) {
            idx = col[req[k]];
            val = (idx > 0 && idx <= NF && $idx != "" && $idx != "?") ? $idx : "NA";
            out = out OFS val;
        }
        print out;
        found_row = 1;
        exit;
    }
    END {
        if (!found_row) {
            print sample, "NA", "NA", "NA", "NA", "NA", "NA";
        }
    }' "${hs_metrics}" >> hs_metrics.txt
done

# Extract median insert size (falling back to mean insert size when absent) from each sample's
# CollectInsertSizeMetrics report; missing metric blocks emit an NA placeholder row
printf "%b\n" "${INS_HEADER}" > insert_size_metrics.txt
for ins_metrics in "${ins_files[@]}"; do
    # Derive canonical sample identifier by stripping the Picard insert-size suffix
    sample="${ins_metrics%.insert_size_metrics.txt}"
    # Parse header names dynamically and fall back to NA if the metrics table is missing
    awk -F'\t' -v OFS='\t' -v sample="${sample}" '
    BEGIN {
        in_table = 0;
        found_row = 0;
    }
    {
        gsub(/\r$/, "");
    }
    /^## METRICS CLASS/ {
        in_table = 1;
        next;
    }
    in_table == 1 && NF > 0 {
        for (i = 1; i <= NF; i++) {
            col[$i] = i;
        }
        in_table = 2;
        next;
    }
    in_table == 2 {
        if ($0 ~ /^[[:space:]]*$/) {
            in_table = 0;
            next;
        }
        idx = (col["MEDIAN_INSERT_SIZE"] > 0) ? col["MEDIAN_INSERT_SIZE"] : col["MEAN_INSERT_SIZE"];
        val = (idx > 0 && idx <= NF && $idx != "" && $idx != "?") ? $idx : "NA";
        print sample, val;
        found_row = 1;
        exit;
    }
    END {
        if (!found_row) {
            print sample, "NA";
        }
    }' "${ins_metrics}" >> insert_size_metrics.txt
done

# Perform a full outer join of hybrid-selection and insert-size tables keyed on SAMPLE:
# - First pass indexes insert-size values in memory (NR == FNR)
# - Second pass streams HS rows and appends matched insert sizes (or NA if missing)
# - END block appends any insert-size-only samples with NA placeholders across HS columns
awk -F'\t' -v OFS='\t' '
NR == FNR {
    if (FNR == 1) {
        ins_hdr = $2;
    } else {
        ins[$1] = $2;
        seen_ins[$1] = 1;
    }
    next;
}
FNR == 1 {
    print $0, (ins_hdr != "" ? ins_hdr : "MEDIAN_INSERT_SIZE");
    next;
}
{
    val = ($1 in ins) ? ins[$1] : "NA";
    print $0, val;
    seen_hs[$1] = 1;
}
END {
    for (s in seen_ins) {
        if (!(s in seen_hs)) {
            print s, "NA", "NA", "NA", "NA", "NA", "NA", ins[s];
        }
    }
}' insert_size_metrics.txt hs_metrics.txt > qcs_metrics
