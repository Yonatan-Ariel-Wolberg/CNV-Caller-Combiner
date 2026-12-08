# Beginner's Guide to CNV-Caller-Combiner

Welcome! If you are a clinician, student, or researcher with little or no bioinformatics programming experience, this guide is written for you.

**CNV-Caller-Combiner** finds **Copy Number Variations (CNVs)** — missing (`DEL`) or duplicated (`DUP`) stretches of DNA — from Whole Exome Sequencing (WES) files, filters out technical artefacts with machine learning, scores clinical pathogenicity (ACMG/ClinGen), and produces ready-to-view clinical plots and offline genome-browser reports.

---

## 1. What Does the Pipeline Actually Do? (In Plain English)

The pipeline is organised into **2 Parts, 8 Phases, and 20 Stages** (full technical map in [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md)):

* **Part 1 — Analytical Validity (Stages 1–15):**
  1. Checks your sequencing files (`BAM`/`CRAM`) and capture regions (`BED`) (**Stages 1–3**).
  2. Runs **six complementary local CNV callers** (`CANOES`, `CLAMMS`, `CNVkit`, `ExomeDepth`, `GATK-gCNV`, `XHMM`) plus optional breakpoint assembly (`SvABA`) and cloud `DRAGEN` (**Stage 4**).
  3. Filters noisy calls and puts every caller's confidence score on the same `0–1000` scale (**Stages 5–6**).
  4. Merges overlapping calls per patient, refines breakpoints, and aligns variants across your cohort (**Stages 7–9**).
  5. Extracts genomic features and scores real CNVs vs. technical artefacts using a **CatBoost machine learning classifier** (**Stages 10–13**).
  6. Calculates quality summaries and (if you have a validation truthset) sensitivity/precision plots (**Stages 14–15**).
* **Part 2 — Clinical Utility (Stages 16–20):**
  7. Filters out common cohort artefacts using Internal Allele Frequency (`IAF`, default `<= 1%`) (**Stage 16**).
  8. Annotates genes and calculates clinical **ACMG/ClinGen** pathogenicity tiers (`Class 1` Benign to `Class 5` Pathogenic) using **both AnnotSV and ClassifyCNV** (**Stages 17–18**).
  9. Generates static read-depth infographics (**SeeNV**, **Stage 19**) and clickable offline **IGV HTML** browser reports (**Stage 20**) that open directly in Chrome/Firefox with zero internet required.

---

## 2. Step 0: Test Your Setup in 10 Seconds (Zero Data Required!)

Before touching real patient files, confirm Nextflow and your container engine (`Docker`, `Apptainer`, `Singularity`, or `Podman`) work properly using the bundled synthetic chr22 test dataset:

```bash
git clone https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner.git
cd CNV-Caller-Combiner

# Pick ONE matching your machine:
nextflow run main.nf -profile test,docker       # Laptop / workstation with Docker
nextflow run main.nf -profile test,apptainer    # HPC cluster with Apptainer / Singularity
nextflow run main.nf -profile test -stub-run    # Ultra-fast dry run (no containers pulled)
```

If you see `CNV-Caller-Combiner Run Summary — COMPLETED SUCCESSFULLY`, everything is ready!

---

## 3. Running on Your Own Cohort (Guided Launcher)

You do **not** need to write Nextflow commands by hand. Run the interactive launcher:

```bash
./launch.sh
```

The wizard automatically detects your cluster scheduler (SLURM or local machine) and container engine, then asks six plain-English questions:
1. **Workflow mode**: `local` *(recommended default: 6 local callers + SvABA)*, `diagnostic` *(apply a pre-trained CatBoost model)*, `cloud` *(ICAv2 DRAGEN)*, or `evaluate`.
2. **Input alignments folder**: Path to your folder containing `.bam` or `.cram` files (must have matching `.bai` or `.crai` index files).
3. **Results folder**: Where outputs should be saved (default: `./results`).
4. **Sex metadata**: Automatically inferred from chrX/chrY depth via `bin/make_sexinfo.py`, or supply your own `sexinfo.tsv`.
5. **Filtering profile**:
   * `balanced` *(Recommended default — best overall balance of recall and precision)*
   * `high_precision` *(Strictest — minimal false positives, ideal before qPCR/MLPA confirmation)*
   * `max_sensitivity` *(Broadest — ideal when searching undiagnosed rare-disease cases)*
6. **Launch mode**: Submit to your HPC scheduler in the background (`--batch`) or run directly in your terminal (`--local`).

### Non-Interactive One-Liner (Once You Know Your Paths)
```bash
# HPC SLURM + Apptainer (with automatic Rocky/RHEL 9 FIPS handling)
./launch.sh -i /path/to/cohort_bams -o /path/to/results -p balanced --fips-strategy auto --batch

# Local workstation (8 CPUs, 32 GB RAM)
./launch.sh -i /path/to/cohort_bams -o /path/to/results -p balanced --max-cpus 8 --max-memory 32.GB --local

# Check everything BEFORE running (validates files, indexes, disk space & paths)
./launch.sh -i /path/to/cohort_bams -o /path/to/results --validate-only
```

---

## 4. Monitoring & Troubleshooting (Zero Guesswork)

```bash
# Live per-phase progress bar & SLURM queue dashboard (refreshes every 30s)
python3 bin/monitor_run.py --outdir /path/to/results --watch 30

# If anything ever fails, run the automatic root-cause diagnoser:
./launch.sh --diagnose /path/to/results
./debug_last_failed.sh
```

> **Tip (`-resume`):** Nextflow remembers every completed step. If a job stops or you want to try a different filtering preset, add `-resume` to skip already-finished steps automatically.

---

## 5. How to Read Your Clinical Results (No Coding Needed)

When your run completes, open your results folder (`--outdir`):

### 1. Executive Clinical Summary (`CLINICAL_SUMMARY_REPORT.md`)
Generate a plain-English clinical summary anytime:
```bash
python3 bin/summarize_results.py --results-dir /path/to/results
```

### 2. Spreadsheet-Ready Pathogenic Candidates (`*ACMG_4_5.tsv`)
Open `consensus_evaluate/*ACMG_4_5.tsv` (or `consensus_annotsv/`) in Microsoft Excel, LibreOffice Calc, or Google Sheets:
* **`SampleID`**: Patient / sample identifier.
* **`CHROM`, `POS`, `END`**: GRCh38 genomic coordinates.
* **`SVTYPE`**: `DEL` (Deletion) or `DUP` (Duplication).
* **`CALLERS` & `NUM_CALLERS`**: Which algorithms agreed on this variant (e.g., `CANOES;CLAMMS;EXOMEDEPTH;GCNV`).
* **`ACMG_CLASS`**: `5` (Pathogenic) or `4` (Likely Pathogenic), independently cross-checked by Stage 18 `ClassifyCNV`.
* **`GENES`**: Overlapped clinical genes.

### 3. Static Read-Depth Infographics (Stage 19 — SeeNV)
When `--run_seenv true` (or `--workflow visualize`) is enabled, open PNG plots under:
```text
<outdir>/infographics/<SampleID>/*.png
```
Each image contrasts the patient's exon-level read depth against your cohort's background distribution (detailed walkthrough: [docs/how-to-interpret-seenv-png.md](docs/how-to-interpret-seenv-png.md)).

### 4. Clickable Offline Genome Browser Reports (Stage 20 — IGV)
When `--run_igv true` (or `--workflow visualize`) is enabled, double-click:
```text
<outdir>/igv_reports/<SampleID>_igv_report.html
```
Each HTML file is **100% self-contained and offline** (no patient data ever leaves your computer and no desktop IGV installation is required; walkthrough: [docs/how-to-interpret-igv-html.md](docs/how-to-interpret-igv-html.md)).

---

## 6. Helpful Built-in Utilities

| Utility | Command | What It Does |
| :--- | :--- | :--- |
| **Reference Setup** | `./bin/setup_reference_bundle.sh -d ./references` | Stages standard GRCh38 reference assets in one command. |
| **Samplesheet Maker** | `python3 bin/make_samplesheet.py -i /path/to/bams -o samples.tsv` | Scans a folder, verifies `.bai`/`.crai` indexes, and builds a clean samplesheet. |
| **Sex Inferrer** | `python3 bin/make_sexinfo.py -s samples.tsv -o sexinfo.tsv` | Infers `M`/`F` chromosomal sex automatically from chrX/chrY depth. |
| **Pre-Flight Validator** | `python3 bin/validate_run.py -p params.json` | Checks reference files, BEDs, and write permissions before launch. |
| **Results Summariser** | `python3 bin/summarize_results.py -r /path/to/results` | Produces a human-readable clinical ACMG report. |

---

## 7. Frequently Asked Questions

* **Do I need to install CANOES, GATK, AnnotSV, CatBoost, or IGV manually?**  
  **No.** Every single one of the 160 pipeline processes runs inside version-pinned containers (`Apptainer`/`Singularity`/`Docker`/`Podman`).
* **Does the pipeline accept both `chr1` (UCSC) and `1` (Ensembl) chromosome names?**  
  **Yes.** Contig names are harmonised automatically across callers, BEDs, and annotation tables.
* **Can I run just ONE stage (e.g., only AnnotSV or only SeeNV/IGV) on an existing VCF?**  
  **Yes!** Every single stage from Stage 1 to Stage 20 has its own `--workflow <stage>` command — see [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md).
* **How long does a cohort take?**  
  10–20 exomes: ~1–2 hours; 90–100 exomes: ~4–6 hours on a SLURM HPC cluster. Re-running with `--prebuilt_caller_vcfs` to test another filter or merger takes ~30–45 minutes.
