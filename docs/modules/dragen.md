# Illumina DRAGEN (Dynamic Read Analysis for GENomics) via ICAv2

## 1. Methodology & Algorithm
**Illumina DRAGEN** is a high-throughput, hardware-accelerated bioinformatics pipeline platform offering high-accuracy variant discovery. In the **CNV-Caller-Combiner** pipeline, DRAGEN is integrated through an automated cloud execution wrapper using the **Illumina Connected Analytics version 2 (ICAv2)** CLI and API:
* **Target-Aware Read-Depth Model**: Normalizes coverage per targeted region against GC content, regional mappability, and cohort reference baselines.
* **Integrated Structural Variant (SV) Detection**: Concurrently leverages paired-end insert size distributions and split-read mapping evidence to detect deletions, duplications, and complex rearrangements.
* **Cloud API Orchestration**: Automatically stages local BAM/CRAM files into secure cloud project storage, launches DRAGEN Germline Enrichment pipelines on FPGA hardware, monitors job completion status, and streams back final VCF outputs.

---

## 2. Nextflow Implementation & Processes
The DRAGEN ICAv2 module is encapsulated in `modules/callers/modules-icav2-dragen.nf` and includes the following atomic processes:

| Process | Container / Label | Function |
| :--- | :--- | :--- |
| `ICAV2_UPLOAD_INPUTS` | `icav2_cli` | Verifies and uploads alignment files (`.bam`/`.cram`) and index files (`.bai`/`.crai`) into the designated ICAv2 cloud storage project. |
| `ICAV2_LAUNCH_DRAGEN` | `icav2_cli` | Submits the DRAGEN Germline Enrichment analysis workflow with targeted intervals and reference specifications. |
| `ICAV2_POLL_STATUS` | `icav2_cli` | Monitors the asynchronous cloud execution until completion (`SUCCEEDED`, `FAILED`, or `ABORTED`). |
| `ICAV2_DOWNLOAD_RESULTS` | `icav2_cli` | Streams back output VCF files (`.cnv.vcf.gz`, `.sv.vcf.gz`), metrics, and coverage summaries from cloud storage to local results folders. |
| `FORMAT_DRAGEN_VCF` | `python` | Standardizes DRAGEN CNV format attributes, ensuring compatibility with downstream SURVIVOR and Truvari mergers. |

---

## 3. Inputs, Credentials and Reference Requirements
* **Alignments**: Coordinate-sorted, indexed BAM or CRAM files.
* **Target Intervals**: Target BED file defining captured exons.
* **Credentials Directory (`params.icav2_creds_dir`)**: Host path containing valid ICAv2 CLI configuration and tokens (default: `~/.icav2`).
* **Cloud Project**: Pre-configured ICAv2 project identifier (`params.projectId`) and pipeline UUID (`params.pipelineId`).

---

## 4. Key Parameters & Credential Architecture

### A. Credential Mount (`icav2_creds_dir`)
To preserve portability across rootless HPC environments and maintain strict least-privilege standards, Nextflow mounts the host's credentials folder into the container directly at the user's home path (`~/.icav2`) without forcing root escalation:
- **Host Parameter**: `params.icav2_creds_dir` (defaults to `~/.icav2` or `${System.getProperty('user.home')}/.icav2`).
- **Container Destination**: `${params.icav2_creds_dir}` (mounted seamlessly to the executing user's `$HOME/.icav2`).
- **Process Binding**: Handled dynamically in `nextflow.config` under `withLabel: 'icav2_dragen'`:
  ```groovy
  containerOptions = "--cleanenv${bindMountFlags(params.bind_paths)}${params.runOptions ? ' ' + params.runOptions : ''} -B ${params.get('icav2_creds_dir', System.getProperty('user.home') + '/.icav2')}"
  ```

### B. What is Stored in `icav2_creds_dir`
1. `config.yaml`: Contains the server endpoint URL (`https://ica.illumina.com`), CLI output formatting (`table`, `json`), and preferences.
2. `.session.ica.yaml`: Contains the authenticated session JWT, tenant info, and refresh tokens.

### C. Related Parameters
| Parameter | Default | Description |
| :--- | :--- | :--- |
| `params.icav2_container` | `docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0` | Container image running the Illumina `icav2` CLI. |
| `params.icav2_creds_dir` | `~/.icav2` | Host directory containing ICA credentials. |
| `params.maxUploadForks` | `4` | Concurrency limit for parallel sample uploads to ICAv2. |
| `params.uploadRetries` | `5` | Maximum retry attempts for cloud transfers. |
| `params.projectId` | (Required) | ICAv2 target project UUID. |
| `params.pipelineId` | (Required) | ICAv2 pipeline UUID for DRAGEN Germline Enrichment. |
| `params.localDownloadPath`| (Optional) | Local destination directory for raw DRAGEN output archives. |

---

## 5. Initializing `icav2_creds_dir`

### Method 1: Using the Utility Workflow
`icav2_container` and `icav2_creds_dir` are automatically read from `nextflow.config`:
```bash
nextflow run workflows/utilities/icav2_config_set.nf \
  --server_url "https://ica.illumina.com" \
  --x_api_key "$ICA_ACCESS_TOKEN"
```
*(Optionally pass `--icav2_creds_dir "/custom/path"` or `--icav2_container "docker://..."` only if you need to override the repository defaults).*

### Method 2: Manual / Interactive Setup
```bash
apptainer exec -B ~/.icav2:/root/.icav2 \
  docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 \
  icav2 config set
```

Verify your active configuration:
```bash
apptainer exec -B ~/.icav2:/root/.icav2 \
  docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 \
  icav2 config get
```

---

## 6. Output Files
* `out_DRAGEN/raw/<SAMPLE_ID>.dragen.raw.vcf.gz`: Raw output CNV VCF downloaded from ICAv2.
* `out_DRAGEN/filtered/<SAMPLE_ID>.dragen.filtered.vcf.gz`: Quality-filtered and normalized callset.
