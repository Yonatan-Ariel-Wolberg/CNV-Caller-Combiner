#!/usr/bin/env python3
"""
Prepares the harmonized n=20 1KGP European (CEU) Control Arm:
  - Sequencing Center: Broad Institute (BI)
  - Instrument: Illumina HiSeq 2000
  - Capture Kit: Agilent SureSelect All Exon v2
  - Truthset: 1KGP Phase 3 SV Gold Standard (lifted over to GRCh38, exome-intersecting)
"""
import os, sys, gzip, subprocess
from pathlib import Path

# Ensure sibling bin/lib helpers are importable regardless of working directory
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from lib.kgp_truthset_utils import (
    extract_cnv_records_from_vcf,
    filter_bed_by_targets,
    run_liftover_with_qc,
    write_sorted_bed,
)

# Configurable input paths for 1KGP Phase 3 index, SV truthset VCF, liftOver, and hg38 targets
KGP_BASE_DIR = os.environ.get("KGP_EXOMES_DIR", "data/1kgp_exomes_fastq")
INDEX_FILE = os.environ.get("KGP_INDEX_FILE", os.path.join(KGP_BASE_DIR, "20130502.phase3.sequence.index"))
TRUTH_VCF = os.environ.get("KGP_TRUTH_VCF", os.path.join(KGP_BASE_DIR, "truthset", "ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"))
LIFTOVER = os.environ.get("KGP_LIFTOVER_BIN", os.path.join(KGP_BASE_DIR, "truthset", "liftOver"))
CHAIN = os.environ.get("KGP_LIFTOVER_CHAIN", os.path.join(KGP_BASE_DIR, "truthset", "hg19ToHg38.over.chain.gz"))
TARGET_BED = os.environ.get("KGP_TARGET_BED", os.path.join(KGP_BASE_DIR, "20130108.exome.targets.hg38.merged.bed"))

# Output directory layout for CEU manifests, sex annotations, and lifted GRCh38 truth BEDs
DEST_DIR = os.environ.get("KGP_EUR_DEST_DIR", "data/1kgp_eur_control_fastq")
TRUTH_DIR = os.path.join(DEST_DIR, "truthset")
MANIFEST = os.path.join(DEST_DIR, "sample_fastq_manifest.tsv")
RUNS_MANIFEST = os.path.join(DEST_DIR, "sample_fastq_runs.tsv")
SEX_INFO = os.path.join(DEST_DIR, "1kgp_20_ceu_sex.info")
PANEL_LOCAL = os.path.join(DEST_DIR, "integrated_call_samples_v3.20130502.ALL.panel")
TRUTH_HG19 = os.path.join(TRUTH_DIR, "1kgp-20-ceu-genome-wide.hg19.bed")
TRUTH_HG38_GW = os.path.join(TRUTH_DIR, "1kgp-20-ceu-genome-wide.hg38.bed")
TRUTH_UNMAPPED = os.path.join(TRUTH_DIR, "unmapped_ceu.bed")
TRUTH_HG38_EXOME = os.path.join(TRUTH_DIR, "1kgp-20-ceu-exome-cnv-truthset.hg38.bed")

# Target sample count matching the paired European control arm design
N_SAMPLES = 20

def main():
    """Build manifests, sex metadata, and GRCh38 exome CNV truth BED for the 20-sample CEU control arm."""
    os.makedirs(TRUTH_DIR, exist_ok=True)

    # 1. Read VCF sample IDs so only samples present in the Phase 3 SV truthset can be selected
    with gzip.open(TRUTH_VCF, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                vcf_header = line.strip().split("\t")
                vcf_samples = set(vcf_header[9:])
                break

    # 2. Select 20 harmonized CEU BI / Illumina HiSeq 2000 exomes and collect ALL paired runs per sample
    import collections
    ceu_runs = collections.defaultdict(list)
    seen_pairs = set()
    md5_dict = {}
    with open(INDEX_FILE) as f:
        # Resolve column positions dynamically from the 1KGP sequence index header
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
        # Filter for non-withdrawn Broad Institute HiSeq 2000 paired exome runs in CEU
        for line in f:
            r = line.strip().split("\t")
            if len(r) <= max_i:
                continue
            # Record MD5 for every file path so mate-2 checksums are available below
            md5_dict[r[fi]] = r[m5i]
            if (r[pi] == "CEU" and r[ci] == "BI" and "HiSeq 2000" in r[mi]
                    and r[gi] == "exome" and r[wi] == "0"
                    and "_1.filt.fastq.gz" in r[fi] and r[p2i]
                    and r[si] in vcf_samples):
                key = (r[si], r[ri])
                if key not in seen_pairs:
                    seen_pairs.add(key)
                    ceu_runs[r[si]].append(dict(
                        sample=r[si], pop="CEU", center=r[ci], model=r[mi],
                        run=r[ri],
                        read_count=int(r[rci]) if r[rci].isdigit() else 0,
                        base_count=int(r[bci]) if r[bci].isdigit() else 0,
                        r1=r[fi], r2=r[p2i], md5=r[m5i]
                    ))

    # Pick the first 20 samples lexicographically for deterministic cohort selection
    selected_ids = sorted(ceu_runs.keys())[:N_SAMPLES]
    assert len(selected_ids) == N_SAMPLES, f"Expected {N_SAMPLES} CEU samples, found {len(selected_ids)}"
    base_url = "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/"

    # Emit both the sample-level summary manifest and the full per-run lane manifest
    total_runs = 0
    with open(MANIFEST, "w") as out, open(RUNS_MANIFEST, "w") as rout:
        out.write(
            "SampleID\tPopulation\tCenter\tInstrument\tRunAccession\tFastqR1_URL\tFastqR2_URL\t"
            "FastqR1_MD5\tNumRuns\tTotalBaseCount\tAllRunAccessions\n"
        )
        rout.write(
            "SampleID\tPopulation\tCenter\tInstrument\tRunAccession\tReadCount\tBaseCount\t"
            "FastqR1_RelPath\tFastqR2_RelPath\tFastqR1_MD5\tFastqR2_MD5\n"
        )
        for s in selected_ids:
            # Order lanes by RunAccession and choose the deepest run as the representative summary row
            runs = sorted(ceu_runs[s], key=lambda x: x["run"])
            rep = max(runs, key=lambda x: x["base_count"])
            tot_bc = sum(x["base_count"] for x in runs)
            all_ids = ",".join(x["run"] for x in runs)
            out.write(
                f"{rep['sample']}\t{rep['pop']}\t{rep['center']}\t{rep['model']}\t{rep['run']}\t"
                f"{base_url}{rep['r1']}\t{base_url}{rep['r2']}\t{rep['md5']}\t"
                f"{len(runs)}\t{tot_bc}\t{all_ids}\n"
            )
            for d in runs:
                total_runs += 1
                r2_md5 = md5_dict.get(d["r2"], "")
                rout.write(
                    f"{d['sample']}\t{d['pop']}\t{d['center']}\t{d['model']}\t{d['run']}\t"
                    f"{d['read_count']}\t{d['base_count']}\t{d['r1']}\t{d['r2']}\t"
                    f"{d['md5']}\t{r2_md5}\n"
                )
    print(f"[1/4] Wrote manifests for {len(selected_ids)} CEU samples ({total_runs} total runs): {MANIFEST} & {RUNS_MANIFEST}")

    # 3. Fetch official 1KGP panel from public S3 mirror for exact biological sex annotations
    if not os.path.exists(PANEL_LOCAL) or os.path.getsize(PANEL_LOCAL) == 0:
        subprocess.run([
            "aws", "s3", "cp", "--no-sign-request",
            "s3://1000genomes/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",
            PANEL_LOCAL
        ], check=True)
    # Map 1KGP sample IDs to canonical M/F sex codes for CLAMMS and GATK-gCNV ploidy priors
    sex_map = {}
    with open(PANEL_LOCAL) as f:
        next(f)
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 4:
                sex_map[p[0]] = "M" if p[3].lower().startswith("m") else "F"
    with open(SEX_INFO, "w") as out:
        for s in selected_ids:
            out.write(f"{s}\t{sex_map.get(s, 'F')}\n")
    print(f"[2/4] Wrote sex info ({sum(1 for s in selected_ids if sex_map.get(s)=='M')} M / {sum(1 for s in selected_ids if sex_map.get(s)!='M')} F): {SEX_INFO}")

    # 4. Extract harmonised DEL/DUP CNVs for these 20 CEU samples from Phase 3 SV VCF
    #    Uses identical net diploid/haploid CN logic & 0-based BED coordinates as AFR (kgp_truthset_utils):
    #      - Preserves haploid <CN2> duplications (diploid CN3 1|2 and CN4 2|2)
    #      - Skips copy-neutral compound-het <CN0>|<CN2> (diploid CN = 2)
    _, genome_hg19, stats = extract_cnv_records_from_vcf(
        vcf_path=TRUTH_VCF,
        sample_ids=selected_ids,
        min_size=0,
        targets=None,
    )
    n_events = write_sorted_bed(genome_hg19, TRUTH_HG19)
    print(
        f"[3/4] Extracted {n_events:,} harmonised hg19 CNV occurrences for {len(selected_ids)} CEU samples "
        f"(skipped {stats['skipped_neutral_compound_het']:,} copy-neutral compound-het and "
        f"{stats['skipped_partial_missing_gt']:,} partial-missing GT loci)."
    )

    # 5. LiftOver hg19 -> hg38 (-minMatch=0.95 + <=10% length-distortion QC; AUD-115) FIRST,
    #    then intersect with Agilent SureSelect v2 hg38 targets
    lo_stats = run_liftover_with_qc(
        liftover_bin=LIFTOVER,
        chain_path=CHAIN,
        in_bed_path=TRUTH_HG19,
        out_bed_path=TRUTH_HG38_GW,
        unmapped_path=TRUTH_UNMAPPED,
        min_match=0.95,
        max_len_distortion=0.10,
    )
    # Restrict lifted genome-wide calls to intervals overlapping the exome capture BED
    exome_cnt, gw_cnt = filter_bed_by_targets(TRUTH_HG38_GW, TARGET_BED, TRUTH_HG38_EXOME)
    print(
        f"[4/4] Lifted over (-minMatch=0.95, dropped {lo_stats['dropped_length_distortion']:,} distorted) "
        f"& post-liftover intersected: {exome_cnt:,}/{gw_cnt:,} "
        f"exome-overlapping GRCh38 CEU truth CNVs (100.0% target overlap) -> {TRUTH_HG38_EXOME}"
    )

if __name__ == "__main__":
    main()
