#!/usr/bin/env python3
"""
=================================================================================================
SCRIPT: generate_qc_mosdepth_bed.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Empirical Consensus Target BED Generation (20x Depth-Quantised / 90% Cohort Recurrence)
=================================================================================================

SCIENTIFIC RATIONALE & PROBE PRUNING:
-------------------------------------------------------------------------------------------------
Vendor-supplied whole-exome capture BED files represent theoretical hybridization targets rather
than empirically well-sequenced exons. Capture probes overlapping extreme GC-content exons (<30% or
>70% GC), tandem repeats, or segmental duplications consistently fail to capture sufficient fragments,
leading to recurrent near-zero coverage dropouts that trigger widespread false-positive deletion calls.

This script constructs an empirical consensus target BED exclusively from certified QC-passed libraries:
    T_i in BED_consensus  <==>  Count(Depth(T_i, S_j) >= 20x) >= 0.90 * N_QC-Pass

KEY ARCHITECTURAL & MERGING PRINCIPLES:
-------------------------------------------------------------------------------------------------
1. QC-Passed Library Gating:
   Reads failed_samples.txt to strictly exclude the 27 degraded/noisy libraries, preventing poor
   libraries from artificially deflating capture recurrence across legitimate targets.
2. The 1,500-bp Merge Dilemma & The Two-Tier Solution:
   - Proximity clustering (d = 1,500 bp) bridges adjacent distinct exons across zero-depth introns,
     diluting average depth by 60-80% and masking single-exon deletions.
   - For read-depth counting callers, intra-exonic bait-tiling merge (d <= 50 bp or d=0) collapses
     overlapping probes within the same exon while strictly preserving zero-coverage intronic boundaries.
   - Proximity clustering (d = 1,000 bp) is reserved strictly for SvABA alignment slicing to prevent
     random-access seek thrashing across parallel cluster filesystems.
=================================================================================================
"""
import os
import glob
import subprocess

def main():
    """Build the 20x/90% cohort consensus target BED from QC-passed mosdepth BEDs."""
    # 1. Parse list of samples that failed Cohort QC gates so noisy libraries cannot erode recurrence
    failed_file = "/path/to/CNV-Caller-Combiner/qc_results_ddd_uk/summary_report/failed_samples.txt"
    # Strip the .md report suffix from each line to recover the canonical sample ID
    with open(failed_file) as f:
        failed_samples = set(line.strip().replace('.md', '') for line in f if line.strip())

    print(f"Loaded {len(failed_samples)} failed samples.")

    # 2. Collect per-sample usable 20x bed files from mosdepth across all sample subdirectories
    consensus_dir = "/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/100x-mosdepth/consensus"
    all_bed_files = glob.glob(os.path.join(consensus_dir, "*/*.usable_20x.bed"))
    print(f"Found {len(all_bed_files)} total usable_20x.bed files.")

    # 3. Filter strictly to certified QC-passed libraries (N=63) before intersecting intervals
    qc_passed_beds = []
    for bed_path in all_bed_files:
        # Derive the sample identifier from the leading dot-delimited filename prefix
        filename = os.path.basename(bed_path)
        sample_id = filename.split('.')[0]
        if sample_id not in failed_samples:
            qc_passed_beds.append(bed_path)

    print(f"Collected {len(qc_passed_beds)} QC-passed BED files.")
    # Guard against partial discovery or missing QC-pass files before building the reference track
    assert len(qc_passed_beds) == 63, f"Expected 63 QC-passed BED files, but found {len(qc_passed_beds)}"

    # Ensure the output directory exists and stage intermediate/final consensus BED paths
    output_dir = "/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth"
    os.makedirs(output_dir, exist_ok=True)
    temp_intersection = os.path.join(output_dir, "qc_passed_intersection.bed")
    final_bed = os.path.join(output_dir, "mosdepth_sanger_qc_passed.bed")

    # 4. Multi-sample interval intersection via bedtools multiinter inside the pinned container
    print("Running bedtools multiinter inside Apptainer...")
    container = "/path/to/home/.apptainer/cache/quay.io-biocontainers-bedtools-2.31.1--h13024bc_3.img"
    # Bind cluster storage roots so every sample BED path resolves inside the container
    cmd = [
        "apptainer", "exec",
        "-B", "/spaces,/path/to/references,/path/to/home",
        container,
        "bedtools", "multiinter", "-i"
    ] + qc_passed_beds
    # Stream bedtools multiinter output directly to disk to keep memory usage constant
    with open(temp_intersection, "w") as out_fh:
        subprocess.run(cmd, stdout=out_fh, check=True)

    # 5. Retain only genomic segments passing >= 20x in >= 90% (57 of 63) QC-passed libraries
    print("Filtering consensus regions (>=57 samples)...")
    count_kept = 0
    with open(temp_intersection) as in_fh, open(final_bed, "w") as out_fh:
        for line in in_fh:
            parts = line.strip().split("\t")
            # Column 4 (index 3) of bedtools multiinter holds the number of overlapping sample files
            if len(parts) >= 4:
                nsamples = int(parts[3])
                if nsamples >= 57:
                    out_fh.write(line)
                    count_kept += 1

    print(f"Consensus core BED created at {final_bed} with {count_kept} regions.")
    # Remove the large uncompressed multiinter intermediate once filtering succeeds
    if os.path.exists(temp_intersection):
        os.remove(temp_intersection)

if __name__ == "__main__":
    main()
