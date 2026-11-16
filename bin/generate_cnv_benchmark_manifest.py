#!/usr/bin/env python3
"""
generate_cnv_benchmark_manifest.py

Generates the exhaustive combinatorial manifest of all CNV caller evaluation configurations
across:
  - 3 Cohort QC Regimes: Cohort QC Enabled (N=63), Cohort QC Disabled (N=90), Cohort QC Penalised (N=90)
  - 12 Factorial Benchmark Suites:
      - Suites A1-A6 (Control Target BED)
      - Suites B1-B6 (Mosdepth Consensus Target BED)
      - Mergers: Truvari & SURVIVOR
      - Filtering Profiles: Balanced, Max Sensitivity, High Precision
  - 192 Ensemble Configurations: All subsets of size S in {k, ..., 6} across k in {1, ..., 6}
  - 2 Standalone Callers: DRAGEN Germline Enrichment v4.4.6 & 6-Caller Union + CatBoost (Pathway B)

Total configurations: 3 x 12 x 194 = 6,984 rows.
"""

import os
import sys
import csv
from itertools import combinations, product

qc_modes = ["Cohort QC Enabled", "Cohort QC Disabled", "Cohort QC Penalised"]
target_beds = ["Control", "Mosdepth"]
mergers = ["SURVIVOR", "Truvari"]
filtering_profiles = ["Balanced", "Max Sensitivity", "High Precision"]
ensemble_callers = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
standalone_callers = [
    ("DRAGEN Germline Enrichment", 1, 1, "Standalone"),
    ("6-Caller Union + CatBoost", 6, 1, "ML-Prioritised")
]

# Thesis Suite Mapping Dictionary
THESIS_SUITE_MAP = {
    ("Control", "Balanced", "Truvari"): "Suite A1",
    ("Control", "Balanced", "SURVIVOR"): "Suite A2",
    ("Control", "Max Sensitivity", "Truvari"): "Suite A3",
    ("Control", "Max Sensitivity", "SURVIVOR"): "Suite A4",
    ("Control", "High Precision", "Truvari"): "Suite A5",
    ("Control", "High Precision", "SURVIVOR"): "Suite A6",
    ("Mosdepth", "Balanced", "Truvari"): "Suite B1",
    ("Mosdepth", "Balanced", "SURVIVOR"): "Suite B2",
    ("Mosdepth", "Max Sensitivity", "Truvari"): "Suite B3",
    ("Mosdepth", "Max Sensitivity", "SURVIVOR"): "Suite B4",
    ("Mosdepth", "High Precision", "Truvari"): "Suite B5",
    ("Mosdepth", "High Precision", "SURVIVOR"): "Suite B6",
}

# Generate the 12 suites in exact order (1-12)
suites = [
    (suite_id, bed, profile, merger, THESIS_SUITE_MAP[(bed, profile, merger)])
    for suite_id, (bed, merger, profile) in enumerate(
        product(target_beds, mergers, filtering_profiles), start=1
    )
]

# Generate the 192 ensemble combinations + 2 standalone callers = 194 per suite
caller_entries = []
combo_id = 1
for min_k in range(1, len(ensemble_callers) + 1):
    for subset_size in range(min_k, len(ensemble_callers) + 1):
        for subset in combinations(ensemble_callers, subset_size):
            caller_entries.append((combo_id, ",".join(subset), subset_size, min_k, "Ensemble"))
            combo_id += 1

for caller_name, subset_size, min_k, caller_type in standalone_callers:
    caller_entries.append((combo_id, caller_name, subset_size, min_k, caller_type))
    combo_id += 1

def main():
    output_file = sys.argv[1] if len(sys.argv) > 1 else "/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.tsv"
    os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)

    with open(output_file, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([
            "Config_ID",
            "Cohort_QC_Mode",
            "Suite_ID",
            "Thesis_Suite_Code",
            "Target_BED",
            "Filtering_Profile",
            "Merger",
            "Combo_ID",
            "Caller_Type",
            "Callers",
            "Subset_Size",
            "Min_K",
        ])

        config_id = 1
        for qc_mode in qc_modes:
            for suite_id, bed, profile, merger, thesis_code in suites:
                for c_id, caller_str, subset_size, min_k, caller_type in caller_entries:
                    writer.writerow([
                        config_id,
                        qc_mode,
                        suite_id,
                        thesis_code,
                        bed,
                        profile,
                        merger,
                        c_id,
                        caller_type,
                        caller_str,
                        subset_size,
                        min_k,
                    ])
                    config_id += 1

    print(f"Successfully generated {config_id - 1} benchmark configurations in: {output_file}")

if __name__ == "__main__":
    main()
