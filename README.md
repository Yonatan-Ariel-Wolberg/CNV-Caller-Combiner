<p align="center">
  <img src="CNV-CALLER-COMBINER.png" alt="CNV-Caller-Combiner Logo" width="520">
</p>

<h1 align="center">CNV-Caller-Combiner</h1>

<p align="center">
  <strong>Portable, Containerised Nextflow DSL2 Pipeline for Exome Germline CNV Discovery, CatBoost Prioritisation &amp; Clinical ACMG Interpretation</strong>
</p>

<p align="center">
  <a href="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/ci.yml"><img src="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/ci.yml/badge.svg" alt="Continuous Integration"></a>
  <a href="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/tests.yml"><img src="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/tests.yml/badge.svg" alt="Run Tests"></a>
  <a href="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/codeql.yml"><img src="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/codeql.yml/badge.svg" alt="CodeQL"></a>
  <a href="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/docker-publish.yml"><img src="https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner/actions/workflows/docker-publish.yml/badge.svg" alt="Docker Publish"></a>
</p>

<p align="center">
  <a href="https://www.nextflow.io/"><img src="https://img.shields.io/badge/Nextflow-DSL2-23aa49.svg" alt="Nextflow"></a>
  <a href="https://apptainer.org/"><img src="https://img.shields.io/badge/Containers-28%20Pinned%20(27%20Local)-blue.svg" alt="Containers"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-green.svg" alt="License"></a>
  <a href="BEGINNER_GUIDE.md"><img src="https://img.shields.io/badge/Guide-Beginner-orange.svg" alt="Beginner Guide"></a>
  <a href="docs/ARCHITECTURE_20_STAGES.md"><img src="https://img.shields.io/badge/Architecture-20%20Stages-purple.svg" alt="20-Stage Architecture"></a>
  <a href="docs/DEVELOPER_GUIDE.md"><img src="https://img.shields.io/badge/Guide-Developer-blueviolet.svg" alt="Developer Guide"></a>
  <a href="docs/FIPS_AND_PORTABILITY.md"><img src="https://img.shields.io/badge/Docs-FIPS%20%26%20Portability-teal.svg" alt="FIPS and Portability"></a>
</p>

**CNV-Caller-Combiner** is an end-to-end Nextflow DSL2 pipeline for germline copy number variant (CNV) analysis from exome data. It follows a clear **2-Part, 8-Phase, 20-Stage** design.

You can run the whole workflow in one command, or run any single stage on its own. Both paths execute the same code and parameters, giving **100% Staged == Continuous parity**.

### What the Pipeline Does

**Alignment and QC.** Read inputs can be linear GRCh38 BAM, CRAM, or FASTQ files. You can also turn on **HPRC v2.1 pangenome alignment** via `vg giraffe`, which maps to the graph and writes linear GRCh38 BAMs. Target-aware cohort QC and consensus target BED checks run before calling.

**Multi-caller discovery.** Six local CNV callers run in parallel: `CANOES`, `CLAMMS`, `CNVkit`, `ExomeDepth`, `GATK-gCNV`, and `XHMM`. Optional `SvABA` split-read assembly refines breakpoints. Optional cloud **Illumina DRAGEN** can run alongside the local tools.

**Filtering, normalisation, and merging.** Each caller filters variants using its own quality metrics. Next, adjusted Lander–Waterman scaling places every caller on a shared `[0, 1000]` score scale. `Truvari` or `SURVIVOR` merges calls per sample, breakpoint refinement sharpens ends with zero call loss, and cohort merge builds one cohort VCF.

**Machine learning and rescue.** Feature extraction builds 46 standard features, or 50 when pangenome alignment is active. A chromosome-agnostic **CatBoost** model scores calls and cuts false positives. You can enable **Hybrid Clinical Megabase Rescue** to keep large multi-caller CNVs (`>= 1 Mb`, per-carrier `k >= 2`). You can also run native 8-arm pangenome ablations with `--workflow ablation`.

**Clinical filtering and scoring.** Stage 16 runs **pre-IAF `<1x` non-viable library quarantine** before cohort Internal Allele Frequency (`IAF <= 1%`) filtering. Phase 7 runs **AnnotSV v3.5.10** and **ClassifyCNV v1.1.1** in parallel for dual ACMG scoring. Opt-in frequency-agnostic scoring (`--workflow functional_scoring` and `phen2gene`) adds **StrVCTVRE v1.10**, **Collins pHaplo/pTriplo**, **EBI DDG2P**, and offline **Phen2Gene v1.2.3**.

**Offline review, containers, and telemetry.** Phase 8 generates static **SeeNV v1.0.0** PNG infographics and offline **IGV v1.16.0** HTML reports. The pipeline uses **28 version-pinned containers** locked by SHA-256 digest in [containers/container_manifest.lock.json](containers/container_manifest.lock.json). Exactly **27 of 28** run locally via Apptainer, Singularity, Docker, or Podman, with RHEL/Rocky 9 FIPS-140-3 handling (`--fips_strategy`) and air-gapped caching (`--offline_sif_dir`). Optional cloud Illumina DRAGEN (`icav2-cli-2.43.0`) is the sole cloud exception. Add `-profile denet` to collect per-task CPU, RAM, and I/O telemetry and auto-tune cluster resources.

---

## Choose Your Starting Point

| Who You Are | Start Here | What You Get |
| :--- | :--- | :--- |
| **New User / Clinician** | [BEGINNER_GUIDE.md](BEGINNER_GUIDE.md) | Guided `./launch.sh` wizard, 10-second test run, and a plain-English guide to `ACMG_4_5.tsv`, SeeNV PNGs, and offline IGV HTMLs. |
| **Bioinformatician / HPC User** | [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md) & [docs/FIPS_AND_PORTABILITY.md](docs/FIPS_AND_PORTABILITY.md) | Full 20-stage table, standalone `--workflow` commands, `--prebuilt_caller_vcfs` reuse, and SLURM/PBS/SGE/Cloud/FIPS profiles. |
| **New Developer** | [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) *(Recipes 1–2)* | Safe `-resume`-friendly overrides, directory map, and a 30-second verification test suite. |
| **Pipeline Engineer** | [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) *(Recipes 3–5)* & [subworkflows/](subworkflows/) | Step-by-step checklists to add a new CNV caller, CatBoost feature, clinical annotator, or visualiser. |

---

## 3-Command Quickstart

Install **Nextflow (>= 22.10, Java 17/21)** and one container tool: **Docker**, **Podman**, **Apptainer**, or **Singularity**.

```bash
# 1. Clone and run the 10-second smoke test (no external data needed)
git clone https://github.com/Yonatan-Ariel-Wolberg/CNV-Caller-Combiner.git && cd CNV-Caller-Combiner
nextflow run main.nf -profile test,docker          # or: -profile test,apptainer (or -stub-run)

# 2. Launch interactively on your own BAMs or CRAMs
./launch.sh

# 3. Or run end-to-end on an HPC SLURM cluster (Stages 1–20)
nextflow run main.nf -profile slurm,apptainer,medium,balanced \
  -params-file templates/params-portable.json --workflow local -resume
```

---

## 2-Part, 8-Phase, 20-Stage Architecture

```mermaid
flowchart LR
    subgraph PART1["PART 1: Analytical Validity (Stages 1–15)"]
        direction TB
        P1["<b>Phase 1 (Stages 1–3)</b><br/>1. HPRC v2.1 Pangenome / GRCh38 BAM<br/>2. Cohort QC (Soft/On/Off)<br/>3. Target BED (Soft/Control/Mosdepth)"]
        P2["<b>Phase 2 (Stages 4–6)</b><br/>4. CNV (6 local + DRAGEN) &amp; SV (SvABA)<br/>5. Quality Score Filtering<br/>6. Lander–Waterman Normalisation"]
        P3["<b>Phase 3 (Stages 7–9)</b><br/>7. Intra-Sample Merge (Truvari/SURVIVOR)<br/>8. Breakpoint Refinement (CNV + SV)<br/>9. Inter-Sample Cohort Merge"]
        P4["<b>Phase 4 (Stages 10–13)</b><br/>10. Feature Extraction (46 / 50 features)<br/>11. Cohort Feature DB (DuckDB/SQLite)<br/>12–13. CatBoost + Hybrid Mb Rescue / Ablation"]
        P5["<b>Phase 5 (Stages 14–15)</b><br/>14. Quality Metrics &amp; Attrition Funnel<br/>15. Dual-Track Truthset Benchmarks"]
        P1 --> P2 --> P3 --> P4
        P2 -.-> P5
        P3 -.-> P5
        P4 -.-> P5
    end

    subgraph PART2["PART 2: Clinical Utility (Stages 16–20)"]
        direction TB
        P6["<b>Phase 6 (Stage 16)</b><br/>16. Pre-IAF &lt;1x Quarantine + Cohort IAF &lt;=1%"]
        P7["<b>Phase 7 (Stages 17–18)</b><br/>17. AnnotSV v3.5.10 (ACMG)<br/>18. ClassifyCNV v1.1.1 (ACMG)<br/>+ Opt-in StrVCTVRE / Collins / DDG2P / Phen2Gene"]
        P8["<b>Phase 8 (Stages 19–20)</b><br/>19. SeeNV v1.0.0 PNG Infographics<br/>20. Offline IGV v1.16.0 HTML Reports"]
        P6 --> P7 --> P8
    end

    P4 -->|"Pathway CatBoost (Default)"| P6
```

`main.nf` routes commands through `lib/WorkflowUtils.groovy` to six phase files under `subworkflows/`. You can run all 20 stages together (`--workflow local`, `diagnostic`, or `full`), or call any standalone stage directly (`qc`, `mosdepth_consensus`, individual callers, `filter`, `normalise`, `merge`, `refine`, `cohort_merge`, `feature_extraction`, `cohort_db`, `train`, `predict`, `ablation`, `evaluate`, `iaf`, `annotate`, `classifycnv`, `functional_scoring`, `phen2gene`, `seenv`, `igv`, or `visualize`). See [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md) and [docs/OVERALL_PIPELINE_WORKFLOW.md](docs/OVERALL_PIPELINE_WORKFLOW.md) for exact commands.

> **Companion PhD thesis mapping:** The companion PhD thesis groups this 2-Part, 8-Phase, 20-Stage runtime layout into a consolidated **2-Part, 7-Phase, 17-Stage** taxonomy (combining Stages 1–3, grouping Stages 4–5, and pairing evaluation and clinical annotation steps).

---

## Execution Profiles & Common Options

Combine profiles with `-profile <infra>,<engine>,<scale>,<filter>`:

| Category | Available Profiles | Notes |
| :--- | :--- | :--- |
| **Infrastructure** | `standard`, `slurm`, `pbs`, `sge`, `wits`, `awsbatch`, `google_batch`, `azurebatch` | `standard` runs locally. |
| **Containers** | `apptainer`, `singularity`, `docker`, `podman` | `apptainer` is the default engine. |
| **Scale & Disk** | `test`, `small`, `medium`, `large`, `biobank`, `scratch`, `low_disk`, `debug` | `scratch` uses `$TMPDIR`; `low_disk` uses symlinks. |
| **Telemetry** | `denet` | Logs per-task CPU, RAM, and I/O traces. |
| **Filter Presets** | `balanced`, `high_precision`, `max_sensitivity` | `balanced` is the default preset. |
| **FIPS & Offline** | `fips_auto`, `fips_env`, `fips_bind`, `fips_off` | Pair with `--offline_sif_dir <dir>` on air-gapped clusters ([guide](docs/FIPS_AND_PORTABILITY.md)). |

### Useful Power-User Flags

```bash
# Run a chosen subset of callers (or skip one caller)
--callers canoes,cnvkit,exomedepth,gcnv    # or: --skip_xhmm true

# Reuse completed Stage 4 raw VCFs with a new filter or merger (Stages 5–20)
--prebuilt_caller_vcfs /path/to/previous_outdir --merger survivor

# Clinical diagnostic mode using frozen GATK-gCNV & CatBoost models + Hybrid Mb Rescue
--workflow diagnostic --catboost_pretrained_model model.cbm \
  --gcnv_pretrained_model_dir ./gcnv_models --catboost_clinical_mb_rescue true

# Opt-in frequency-agnostic scoring, HPO prioritisation, or 8-arm pangenome ablation
--workflow functional_scoring --annotated_tsv cohort.annotsv.tsv --enable_functional_scoring true
--workflow phen2gene --annotated_tsv cohort.annotsv.tsv --hpo_manifest proband_hpo.tsv
--workflow ablation --ablation_pangenome_features_dir ./pg_feats --ablation_truth_bed truth.bed

# Enable Stage 19 SeeNV PNGs, Stage 20 offline IGV HTMLs, and denet process telemetry
-profile slurm,apptainer,medium,balanced,denet --run_seenv true --run_igv true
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
When training with `--workflow train`, pass a tab-separated file via `--truth_labels`. Include six columns: `sample_id`, `chrom`, `start`, `end`, `cnv_type` (`DEL` or `DUP`), and `truth_label` (`1` for a true CNV, `0` for a false positive).

```tsv
sample_id	chrom	start	end	cnv_type	truth_label
SAMPLE_001	chr1	1000000	1050000	DEL	1
SAMPLE_001	chr2	2000000	2050000	DUP	0
```

### Sexinfo file requirements
Provide a tab-separated file containing `sample_id` and sex (`M` or `F`). Extra sample IDs are ignored, but every sample in `samplesheet.tsv` must be listed. Build one automatically with `python3 bin/make_sexinfo.py -s samples.tsv -o sexinfo.tsv`.

### Container Manifest & Custom Build Recipes (`containers/`)
Every step runs inside one of **28 version-pinned containers** tracked by SHA-256 digest in [containers/container_manifest.lock.json](containers/container_manifest.lock.json). Exactly **27 of 28** run strictly locally. Only `icav2-cli-2.43.0` talks to the Illumina cloud for optional DRAGEN runs. You can rebuild custom images locally with Docker or Apptainer:

```bash
docker build -f containers/Dockerfile.icav2       -t ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 .
docker build -f containers/Dockerfile.train       -t ywolberg/cnv-caller-combiner:catboost-train-1.0.0 .
docker build -f containers/Dockerfile.seenv       -t ywolberg/cnv-caller-combiner:seenv-visualizer-1.0.0 .
docker build -f containers/Dockerfile.classifycnv -t ywolberg/cnv-caller-combiner:classifycnv-1.1.1 .
docker build -f containers/Dockerfile.strvctvre   -t ywolberg/cnv-caller-combiner:strvctvre-1.10 .
docker build -f containers/Dockerfile.phen2gene   -t ywolberg/cnv-caller-combiner:phen2gene-1.2.3 .
# Or build Apptainer/Singularity SIF images directly on HPC (--fakeroot):
apptainer build --fakeroot ywolberg-cnv-caller-combiner-classifycnv-1.1.1.img containers/classifycnv.def
apptainer build --fakeroot ywolberg-cnv-caller-combiner-strvctvre-1.10.img    containers/strvctvre.def
apptainer build --fakeroot ywolberg-cnv-caller-combiner-phen2gene-1.2.3.img   containers/phen2gene.def
```

---

## In-Depth Module Documentation

| Module | Stage | Description | Documentation |
| :--- | :---: | :--- | :--- |
| **Target-Aware QC** | 2 | Exome coverage breadth, cohort depth correlation, and sex/ploidy inference | [docs/modules/target-aware-qc.md](docs/modules/target-aware-qc.md) |
| **CANOES** | 4 | Negative Binomial HMM exome CNV caller with GC and length covariates | [docs/modules/canoes.md](docs/modules/canoes.md) |
| **CLAMMS** | 4 | Mappability- and GC-modelled caller with Picard insert-size metrics | [docs/modules/clamms.md](docs/modules/clamms.md) |
| **XHMM** | 4 | PCA/SVD matrix denoising and Viterbi HMM CNV caller | [docs/modules/xhmm.md](docs/modules/xhmm.md) |
| **CNVkit** | 4 | On-target and off-target read-depth caller with CBS segmentation | [docs/modules/cnvkit.md](docs/modules/cnvkit.md) |
| **GATK gCNV** | 4 | Hierarchical Bayesian caller with ploidy priors and frozen model reuse | [docs/modules/gatk-gcnv.md](docs/modules/gatk-gcnv.md) |
| **ExomeDepth** | 4 | Beta-Binomial caller with dynamic sample-specific reference panels | [docs/modules/exomedepth.md](docs/modules/exomedepth.md) |
| **DRAGEN (ICAv2)** | 4 | Optional cloud FPGA germline CNV and SV calling via ICAv2 | [docs/modules/dragen.md](docs/modules/dragen.md) |
| **SvABA** | 4 | Split-read and local *de novo* assembly for base-level breakends | [docs/modules/svaba.md](docs/modules/svaba.md) |
| **Normalisation** | 6 | Adjusted Lander–Waterman quality normalisation onto `[0, 1000]` | [docs/modules/normalise.md](docs/modules/normalise.md) |
| **Truvari** | 7, 9 | Reciprocal-overlap structural variant collapse engine | [docs/modules/truvari.md](docs/modules/truvari.md) |
| **SURVIVOR** | 7, 9 | Distance-based multi-VCF union and intersection merging | [docs/modules/survivor.md](docs/modules/survivor.md) |
| **Breakpoint Refinement** | 8 | Size-adaptive split-read breakpoint refinement (zero attrition) | [docs/modules/refinement.md](docs/modules/refinement.md) |
| **Feature Extraction** | 10 | Extracts 46 standard (50 pangenome) biophysical, depth, and vote features | [docs/modules/feature-extraction.md](docs/modules/feature-extraction.md) |
| **ML Train & Predict** | 12–13 | CatBoost classifier with `GroupKFold` CV and Hybrid Mb Rescue | [docs/modules/train.md](docs/modules/train.md) |
| **Evaluation** | 14–15 | Dual-track probe/variant benchmarking, quality stats, and attrition funnel | [docs/modules/evaluate.md](docs/modules/evaluate.md) |
| **AnnotSV Annotation** | 17 | AnnotSV v3.5.10 auto-caching and 5-tier ACMG/ClinGen scoring | [docs/modules/annotsv.md](docs/modules/annotsv.md) |
| **ClassifyCNV** | 18 | Independent ClassifyCNV v1.1.1 ACMG/ClinGen scoring | [docs/modules/classifycnv.md](docs/modules/classifycnv.md) |

### Additional Guides

| Guide | Purpose |
| :--- | :--- |
| [docs/OVERALL_PIPELINE_WORKFLOW.md](docs/OVERALL_PIPELINE_WORKFLOW.md) | End-to-end Mermaid workflow diagram and plain-English walkthrough |
| [docs/ARCHITECTURE_20_STAGES.md](docs/ARCHITECTURE_20_STAGES.md) | Complete 20-stage reference table and standalone commands |
| [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) | Five copy-paste developer recipes and verification suite |
| [docs/FIPS_AND_PORTABILITY.md](docs/FIPS_AND_PORTABILITY.md) | Portable FIPS-140-3 handling, cluster profiles, and air-gapped caching |
| [docs/how-to-interpret-seenv-png.md](docs/how-to-interpret-seenv-png.md) & [docs/how-to-interpret-igv-html.md](docs/how-to-interpret-igv-html.md) | Plain-English clinical guides for SeeNV PNGs and offline IGV HTML reports |
| Directory READMEs | [bin/](bin/README.md) \| [modules/](modules/README.md) \| [params/](params/README.md) \| [scripts/](scripts/README.md) \| [benchmarks/](benchmarks/README.md) \| [tests/](tests/README.md) |

### Known unhandled use-case errors (current gaps)
- `--workflow gcnv`: missing index or invalid intervals.
- `--workflow cnvkit`: invalid antitarget bed.
- `--workflow feature_extraction`: missing collapsed vcf.
- `--workflow train`: invalid label format.
- Any workflow: some workflow-specific secondary assets may exist but still be unreadable or invalid in ways not fully pre-validated.

---

## Acknowledgments & Citations

### Special Mentions & Foundational Workflows
**Dr. Phelelani Mpangase** (Wits / SBIMB) created the open-source [`nf-exomecnv`](https://github.com/phelelani/nf-exomecnv) pipeline. It gave this project its early Nextflow structure and base caller container recipes.

**Regan Cannell** (Wits / SBIMB) authored the [`ica-elwazi`](https://github.com/SBIMB/ica-elwazi/tree/main/nextflow_workflows) workflows. His work guided the optional cloud DRAGEN wrapper in [`modules-icav2-dragen.nf`](modules/callers/modules-icav2-dragen.nf).

### Primary Tool Citations
If you use **CNV-Caller-Combiner** in published work, please cite this repository ([CITATION.cff](CITATION.cff)) along with the tools it runs:

| Tool | Primary Citation |
| :--- | :--- |
| **Nextflow** | Di Tommaso P et al. (2017). *Nature Biotechnology* 35(4):316–319. doi:10.1038/nbt.3820 |
| **vg giraffe** | Sirén J et al. (2021). *Science* 374(6574):abg8871. doi:10.1126/science.abg8871 |
| **CANOES** | Backenroth D et al. (2014). *Nucleic Acids Research* 42(12):e97. doi:10.1093/nar/gku345 |
| **CLAMMS** | Packer JS et al. (2016). *Bioinformatics* 32(1):133–135. doi:10.1093/bioinformatics/btv547 |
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
| **StrVCTVRE** | Sharo AG et al. (2022). *AJHG* 109(2):195–209. doi:10.1016/j.ajhg.2021.12.007 |
| **Collins Dosage Map** | Collins RL et al. (2022). *Cell* 185(16):3041–3055. doi:10.1016/j.cell.2022.06.036 |
| **Phen2Gene** | Zhao M et al. (2020). *NAR Genomics and Bioinformatics* 2(2):lqaa032. doi:10.1093/nargab/lqaa032 |
| **SeeNV** | Bradshaw G et al. (2023). *Journal of Molecular Diagnostics* 25(8):589–599. |
| **Mosdepth / Samtools / Bedtools** | Pedersen & Quinlan (2018) *Bioinformatics*; Danecek et al. (2021) *GigaScience*; Quinlan & Hall (2010) *Bioinformatics*. |
