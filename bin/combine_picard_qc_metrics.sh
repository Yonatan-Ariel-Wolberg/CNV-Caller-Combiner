#!/bin/bash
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

# =============================================================================
# Detailed documentation: combine_picard_qc_metrics.sh
# Purpose: Aggregates Picard CollectHsMetrics and CollectInsertSizeMetrics
#   across samples in the working directory by matching exact column header names
#   (tab-delimited, Picard-version-independent), producing `qcs_metrics`.
#
# Extracted HS Metrics Columns (matched strictly by header name):
#   - PCT_PF_UQ_READS
#   - AT_DROPOUT
#   - GC_DROPOUT
#   - ON_BAIT_VS_SELECTED
#   - PCT_TARGET_BASES_10X
#   - PCT_TARGET_BASES_50X
#
# Extracted Insert Size Metrics Columns (matched strictly by header name):
#   - MEDIAN_INSERT_SIZE (fallback: MEAN_INSERT_SIZE)
# =============================================================================

shopt -s nullglob
hs_files=( *.hs_metrics.txt )
ins_files=( *.insert_size_metrics.txt )

HS_HEADER="SAMPLE\tPCT_PF_UQ_READS\tAT_DROPOUT\tGC_DROPOUT\tON_BAIT_VS_SELECTED\tPCT_TARGET_BASES_10X\tPCT_TARGET_BASES_50X"
INS_HEADER="SAMPLE\tMEDIAN_INSERT_SIZE"

if [ ${#hs_files[@]} -eq 0 ] && [ ${#ins_files[@]} -eq 0 ]; then
    printf "%b\tMEDIAN_INSERT_SIZE\n" "${HS_HEADER}" > qcs_metrics
    exit 0
fi

printf "%b\n" "${HS_HEADER}" > hs_metrics.txt
for hs_metrics in "${hs_files[@]}"; do
    sample="${hs_metrics%.hs_metrics.txt}"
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

printf "%b\n" "${INS_HEADER}" > insert_size_metrics.txt
for ins_metrics in "${ins_files[@]}"; do
    sample="${ins_metrics%.insert_size_metrics.txt}"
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

# Outer-join HS metrics and insert size metrics on SAMPLE (header preserved on line 1)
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
