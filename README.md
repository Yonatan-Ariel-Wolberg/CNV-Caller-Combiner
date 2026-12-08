<p align="center">
  <img src="CNV-CALLER-COMBINER.png" alt="CNV-Caller-Combiner Logo" width="520">
</p>

<h1 align="center">CNV-Caller-Combiner</h1>

<p align="center">
  <strong>Portable, Containerised Nextflow DSL2 Pipeline for Exome Germline CNV Discovery, CatBoost Prioritisation &amp; Clinical ACMG Interpretation</strong>
</p>

<p align="center">
  <a href="https://www.nextflow.io/"><img src="https://img.shields.io/badge/Nextflow-DSL2-23aa49.svg" alt="Nextflow"></a>
  <a href="https://apptainer.org/"><img src="https://img.shields.io/badge/Containers-100%25%20Containerised-blue.svg" alt="Containers"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-green.svg" alt="License"></a>
  <a href="BEGINNER_GUIDE.md"><img src="https://img.shields.io/badge/Guide-Beginner-orange.svg" alt="Beginner Guide"></a>
  <a href="docs/ARCHITECTURE_20_STAGES.md"><img src="https://img.shields.io/badge/Architecture-20%20Stages-purple.svg" alt="20-Stage Architecture"></a>
  <a href="docs/DEVELOPER_GUIDE.md"><img src="https://img.shields.io/badge/Guide-Developer-blueviolet.svg" alt="Developer Guide"></a>
  <a href="docs/FIPS_AND_PORTABILITY.md"><img src="https://img.shields.io/badge/Docs-FIPS%20%26%20Portability-teal.svg" alt="FIPS and Portability"></a>
</p>

**CNV-Caller-Combiner** is an end-to-end **2-Part, 8-Phase, 20-Stage** Nextflow DSL2 pipeline for whole-exome sequencing (WES) copy number variation (CNV) analysis. It integrates **six local CNV callers** (`CANOES`, `CLAMMS`, `CNVkit`, `ExomeDepth`, `GATK-gCNV`, `XHMM`), optional cloud **Illumina DRAGEN**, split-read breakpoint assembly (**SvABA**), adjusted Lander–Waterman quality normalisation, geometric consensus merging (**Truvari** / **SURVIVOR**), a chromosome-agnostic **CatBoost** classifier, adaptive Internal Allele Frequency (`IAF`) filtering, dual **AnnotSV + ClassifyCNV** ACMG/ClinGen scoring, and offline **SeeNV + IGV** clinical visualisation.

Every one of the **160 pipeline processes** runs inside version-pinned containers (`Apptainer`, `Singularity`, `Docker`, or rootless `Podman`) with portable RHEL/Rocky 9 FIPS-140-3 handling (`--fips_strategy`), air-gapped caching (`--offline_sif_dir`), and **100% Staged == Continuous parity** (run end-to-end OR run any single stage 1–20 independently).

---

## Choose Your Starting Point

| Who You Are | Start Here | What You Get |
| :--- | :--- | :--- |
| **Novice Bioinformatician / Clinician** | [BEGINNER_GUIDE.md](BEGINNER_GUIDE.md) | Zero-coding `./launch.sh` wizard, 10s test run, plain-English guide to `ACMG_4_5.tsv`, SeeNV PNGs & offline IGV HTMLs. |
| **Advanced Bioinformatician / HPC User** | [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md) & [docs/FIPS_AND_PORTABILITY.md](docs/FIPS_AND_PORTABILITY.md) | Complete 20-stage table, single-stage `--workflow` commands, `--prebuilt_caller_vcfs` reuse, SLURM/PBS/SGE/Cloud & FIPS profiles. |
| **Beginner Developer** | [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) *(Recipes 1–2)* | Safe `-resume`-friendly parameter/resource overrides, modular directory map, and 30-second test suite. |
| **Senior Scientist / Pipeline Engineer** | [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) *(Recipes 3–5)* & [subworkflows/](subworkflows/) | Copy-paste checklists for adding an 8th CNV caller, new CatBoost ML feature, or new clinical annotator/visualiser. |

---

## 3-Command Quickstart

Prerequisites: **Nextflow (>= 22.10, Java 17/21)** and **Docker**, **Podman**, **Apptainer**, or **Singularity**.

```bash
# 1. Clone and run the self-contained 10-second smoke test (zero external data needed!)
git clone https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner.git && cd CNV-Caller-Combiner
nextflow run main.nf -profile test,docker          # or: -profile test,apptainer (or -stub-run)

# 2. Launch interactively on your own BAMs / CRAMs (guided wizard)
./launch.sh

# 3. Or run end-to-end directly on an HPC SLURM cluster (Stages 1–20)
nextflow run main.nf -profile slurm,apptainer,medium,balanced \
  -params-file templates/params-portable.json --workflow local -resume
```

---

## 2-Part, 8-Phase, 20-Stage Architecture

```mermaid
flowchart LR
    subgraph PART1["PART 1: Analytical Validity (Stages 1–15)"]
        direction TB
        P1["<b>Phase 1 (Stages 1–3)</b><br/>1. Pangenome / GRCh38 BAM<br/>2. Cohort QC (Soft/On/Off)<br/>3. Target BED (Soft/Control/Mosdepth)"]
        P2["<b>Phase 2 (Stages 4–6)</b><br/>4. CNV (6 local+DRAGEN) & SV (SvABA)<br/>5. Quality Score Filtering<br/>6. Lander–Waterman Normalisation"]
        P3["<b>Phase 3 (Stages 7–9)</b><br/>7. Intra-Sample Merge (Truvari/SURVIVOR)<br/>8. Breakpoint Refinement (CNV+SV)<br/>9. Inter-Sample Cohort Merge"]
        P4["<b>Phase 4 (Stages 10–13)</b><br/>10. Feature Extraction<br/>11. Cohort Feature Database<br/>12–13. CatBoost Train & Validation"]
        P5["<b>Phase 5 (Stages 14–15)</b><br/>14. Quality Metrics & Funnel<br/>15. Truthset Benchmarks"]
        P1 --> P2 --> P3 --> P4
        P2 -.-> P5
        P3 -.-> P5
        P4 -.-> P5
    end

    subgraph PART2["PART 2: Clinical Utility (Stages 16–20)"]
        direction TB
        P6["<b>Phase 6 (Stage 16)</b><br/>16. Internal Allele Frequency (IAF)"]
        P7["<b>Phase 7 (Stages 17–18)</b><br/>17. AnnotSV Annotation & ACMG<br/>18. ClassifyCNV ACMG Scoring"]
        P8["<b>Phase 8 (Stages 19–20)</b><br/>19. SeeNV Static Infographics<br/>20. Offline IGV HTML Reports"]
        P6 --> P7 --> P8
    end

    P4 -->|"Pathway B (Default)"| P6
```

* **Modular code layout:** `main.nf` routes cleanly to `lib/WorkflowUtils.groovy` and six phase files in `subworkflows/phase1_preprocessing.nf` through `subworkflows/phase6_to_8_clinical.nf`.
* **Staged == Continuous:** Run all 20 stages automatically (`--workflow local`, `diagnostic`, `full`) OR execute any single stage independently (`--workflow qc`, `mosdepth_consensus`, `canoes`..`xhmm`, `filter`, `normalise`, `merge`, `refine`, `cohort_merge`, `feature_extraction`, `cohort_db`, `train`, `predict`, `evaluate`, `iaf`, `annotate`, `classifycnv`, `seenv`, `igv`, `visualize`). See [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md).

---

## Execution Profiles & Common Options

Compose profiles with `-profile <infra>,<engine>,<scale>,<filter>`:

* **Infrastructure:** `standard` (local) | `slurm` | `pbs` | `sge` | `wits` | `awsbatch` | `google_batch` | `azurebatch`
* **Containers:** `apptainer` *(default)* | `singularity` | `docker` | `podman`
* **Scale & Disk:** `test` | `small` | `medium` | `large` | `biobank` | `scratch` *(node-local `$TMPDIR`)* | `low_disk` *(symlinks)* | `debug`
* **Quality Filter Presets:** `balanced` *(default)* | `high_precision` | `max_sensitivity`
* **FIPS & Air-Gapped HPC:** `fips_auto` *(default)* | `fips_env` | `fips_bind` | `fips_off` | `--offline_sif_dir <dir>` (see [docs/FIPS_AND_PORTABILITY.md](docs/FIPS_AND_PORTABILITY.md))

### Useful Power-User Flags
```bash
# Run a subset of callers (or exclude one caller)
--callers canoes,cnvkit,exomedepth,gcnv    # or: --skip_xhmm true

# Reuse completed Stage 4 raw caller VCFs and re-run Stages 5–20 with a new filter/merger
--prebuilt_caller_vcfs /path/to/previous_outdir --merger survivor

# Clinical diagnostic mode using frozen GATK-gCNV & CatBoost models (zero truthset needed)
--workflow diagnostic --catboost_pretrained_model model.cbm --gcnv_pretrained_model_dir ./gcnv_models

# Enable Stage 19 SeeNV PNGs & Stage 20 offline IGV HTML reports
--run_seenv true --run_igv true
```

### Monitoring, Debugging & Clinical Reporting
```bash
python3 bin/monitor_run.py --outdir /path/to/results --watch 30   # Live per-phase dashboard
./debug_last_failed.sh                                            # Inspect last failed task (<1s)
python3 bin/summarize_results.py --results-dir /path/to/results   # Clinical ACMG summary report
```

---

## Machine Learning Truth-Label & Sexinfo Formats

### Truth-label TSV requirements
When training via `--workflow train`, provide a tab-separated file (`--truth_labels`) containing required columns `sample_id`, `chrom`, `start`, `end`, `cnv_type` (`DEL`/`DUP`), and `truth_label` (`1` = true CNV, `0` = false positive).

Example:
```tsv
sample_id	chrom	start	end	cnv_type	truth_label
SAMPLE_001	chr1	1000000	1050000	DEL	1
SAMPLE_001	chr2	2000000	2050000	DUP	0
```
In training evaluation, `truth_label = 1` denotes a verified true CNV while `truth_label = 0` denotes a false positive.

### Sexinfo file requirements
The sexinfo file must be a tab-delimited file containing at least the `sample_id` column and the sex column (`M` or `F`). The sexinfo file does not need to contain exactly the same set of IDs as `samplesheet.tsv`; extra IDs are ignored, but the sexinfo file must include all sample IDs present in the input samplesheet (auto-generated via `python3 bin/make_sexinfo.py -s samples.tsv -o sexinfo.tsv`).

### Custom Container Build Recipes (`containers/`)
All 160 pipeline processes use version-pinned containers listed in [containers/container_manifest.lock.json](containers/container_manifest.lock.json). Custom recipes can be rebuilt locally if needed:
```bash
docker build -f containers/Dockerfile.icav2       -t ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 .
docker build -f containers/Dockerfile.train       -t ywolberg/cnv-caller-combiner:catboost-train-1.0.0 .
docker build -f containers/Dockerfile.seenv       -t ywolberg/cnv-caller-combiner:seenv-visualizer-1.0.0 .
docker build -f containers/Dockerfile.classifycnv -t ywolberg/cnv-caller-combiner:classifycnv-1.1.1 .
```

---

## In-Depth Module Documentation

| Module | Stage | Description | Documentation |
| :--- | :---: | :--- | :--- |
| **Target-Aware QC** | 2 | Exome coverage breadth, bimodal cohort correlation & sex/ploidy inference | [docs/modules/target-aware-qc.md](docs/modules/target-aware-qc.md) |
| **CANOES** | 4 | Negative binomial HMM exome CNV caller with GC covariate adjustment | [docs/modules/canoes.md](docs/modules/canoes.md) |
| **CLAMMS** | 4 | Mappability- and GC-modelled exome caller with Picard insert-size metrics | [docs/modules/clamms.md](docs/modules/clamms.md) |
| **XHMM** | 4 | PCA/SVD matrix denoising and Viterbi HMM genotyper | [docs/modules/xhmm.md](docs/modules/xhmm.md) |
| **CNVkit** | 4 | On-target and 100 kb off-target antitarget depth caller with CBS segmentation | [docs/modules/cnvkit.md](docs/modules/cnvkit.md) |
| **GATK gCNV** | 4 | Hierarchical Bayesian MCMC/ADVI caller with ploidy priors & frozen model reuse | [docs/modules/gatk-gcnv.md](docs/modules/gatk-gcnv.md) |
| **ExomeDepth** | 4 | Discrete Beta-Binomial caller with dynamic sample-specific reference selection | [docs/modules/exomedepth.md](docs/modules/exomedepth.md) |
| **DRAGEN (ICAv2)** | 4 | Cloud-accelerated FPGA germline CNV and SV calling via ICAv2 | [docs/modules/dragen.md](docs/modules/dragen.md) |
| **SvABA** | 4 | Split-read and local *de novo* string-graph assembly for single-base breakends | [docs/modules/svaba.md](docs/modules/svaba.md) |
| **Normalisation** | 6 | Adjusted Lander–Waterman quality normalisation onto `[0, 1000]` | [docs/modules/normalise.md](docs/modules/normalise.md) |
| **Truvari** | 7, 9 | Reciprocal-overlap geometric structural variant collapse engine | [docs/modules/truvari.md](docs/modules/truvari.md) |
| **SURVIVOR** | 7, 9 | Distance-based multi-VCF union and intersection merging | [docs/modules/survivor.md](docs/modules/survivor.md) |
| **Breakpoint Refinement** | 8 | Size-adaptive split-read coordinate refinement (zero attrition) | [docs/modules/refinement.md](docs/modules/refinement.md) |
| **Feature Extraction** | 10 | Extracts biophysical, depth-ratio, concordance & MAPQ features | [docs/modules/feature-extraction.md](docs/modules/feature-extraction.md) |
| **ML Train & Predict** | 12–13 | CatBoost / XGBoost classifiers with patient-stratified `GroupKFold` CV | [docs/modules/train.md](docs/modules/train.md) |
| **Evaluation** | 14–15 | Dual-track probe/variant benchmarking, quality analytics & attrition funnel | [docs/modules/evaluate.md](docs/modules/evaluate.md) |
| **AnnotSV Annotation** | 17 | AnnotSV v3.5.10 auto-caching and 5-tier ACMG/ClinGen stratification | [docs/modules/annotsv.md](docs/modules/annotsv.md) |
| **ClassifyCNV** | 18 | Independent ClassifyCNV ACMG/ClinGen rubric cross-validation | [docs/modules/classifycnv.md](docs/modules/classifycnv.md) |

### Additional Guides
* [2-Part, 8-Phase, 20-Stage Architecture & Staged Commands](docs/ARCHITECTURE_20_STAGES.md)
* [Developer & Modification Guide (Recipes for Beginners & Senior Scientists)](docs/DEVELOPER_GUIDE.md)
* [Portable Multi-Tier FIPS-140-3 Strategy, Profiles & Air-Gapped Caching](docs/FIPS_AND_PORTABILITY.md)
* [How to Interpret SeeNV Infographics](docs/how-to-interpret-seenv-png.md) & [Offline IGV HTML Reports](docs/how-to-interpret-igv-html.md)
* [Directory READMEs](modules/README.md): [bin/](bin/README.md) | [modules/](modules/README.md) | [params/](params/README.md) | [scripts/](scripts/README.md) | [benchmarks/](benchmarks/README.md) | [tests/](tests/README.md)

### Known unhandled use-case errors (current gaps)
- `--workflow gcnv`: missing index or invalid intervals.
- `--workflow cnvkit`: invalid antitarget bed.
- `--workflow feature_extraction`: missing collapsed vcf.
- `--workflow train`: invalid label format.
- Any workflow: some workflow-specific secondary assets may exist but still be unreadable or invalid in ways not fully pre-validated.

---

## Acknowledgments & Citations

### Special Mentions & Foundational Workflows
* **Dr. Phelelani Mpangase** (University of the Witwatersrand / Sydney Brenner Institute for Molecular Bioscience): Whose open-source Nextflow exome CNV pipeline [`nf-exomecnv`](https://github.com/phelelani/nf-exomecnv) provided the architectural foundation and initial container recipes for core caller modules.
* **Regan Cannell** (Sydney Brenner Institute for Molecular Bioscience, University of the Witwatersrand): Whose [`ica-elwazi`](https://github.com/SBIMB/ica-elwazi/tree/main/nextflow_workflows) ICAv2 workflows informed the cloud DRAGEN wrapper in [`modules-icav2-dragen.nf`](modules/callers/modules-icav2-dragen.nf).

### Primary Tool Citations
If you use **CNV-Caller-Combiner** in published work, please cite this repository ([CITATION.cff](CITATION.cff)) alongside the constituent tools:

| Tool | Primary Citation |
| :--- | :--- |
| **Nextflow** | Di Tommaso P et al. (2017). *Nature Biotechnology* 35(4):316–319. doi:10.1038/nbt.3820 |
| **vg giraffe** | Sirén J et al. (2021). *Science* 374(6574):abg8871. doi:10.1126/science.abg8871 |
| **CANOES** | Backenroth D et al. (2014). *Nucleic Acids Research* 42(12):e97. doi:10.1093/nar/gku345 |
| **CLAMMS** | Packer JS et al. (2016). *Bioinformatics* 32(1):133–139. doi:10.1093/bioinformatics/btv562 |
| **XHMM** | Fromer M et al. (2012). *AJHG* 91(4):597–607. doi:10.1016/j.ajhg.2012.08.023 |
| **CNVkit** | Talevich E et al. (2016). *PLOS Computational Biology* 12(4):e1004873. doi:10.1371/journal.pcbi.1004873 |
| **GATK gCNV** | Babadi M et al. (2023). *Nature Genetics* 55:1589–1597. doi:10.1038/s41588-023-01449-0 |
| **ExomeDepth** | Plagnol V et al. (2012). *Bioinformatics* 28(21):2747–2754. doi:10.1093/bioinformatics/bts526 |
| **Illumina DRAGEN** | Behera S et al. (2025). *Nature Biotechnology* 43:1177–1191. doi:10.1038/s41587-024-02382-1 |
| **SvABA** | Wala JA et al. (2018). *Genome Research* 28(4):581–591. doi:10.1101/gr.226936.117 |
| **SURVIVOR** | Jeffares DC et al. (2017). *Nature Communications* 8:14061. doi:10.1038/ncomms14061 |
| **Truvari** | English AM et al. (2022). *Genome Biology* 23(1):258. doi:10.1186/s13059-022-02840-6 |
| **CatBoost** | Prokhorenkova L et al. (2018). *NeurIPS* 31:6638–6648. |
| **AnnotSV** | Geoffroy V et al. (2018). *Bioinformatics* 34(20):3572–3574. doi:10.1093/bioinformatics/bty304 |
| **ClassifyCNV** | Gurbich TA & Ilinsky VV (2020). *BMC Genomics* 21:849. doi:10.1186/s12864-020-07257-2 |
| **SeeNV** | Bradshaw G et al. (2023). *Journal of Molecular Diagnostics* 25(8):589–599. |
| **Mosdepth / Samtools / Bedtools** | Pedersen & Quinlan (2018) *Bioinformatics*; Danecek et al. (2021) *GigaScience*; Quinlan & Hall (2010) *Bioinformatics*. |
