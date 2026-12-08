# Illumina DRAGEN (Dynamic Read Analysis for GENomics) via ICAv2

## Methodology
**Illumina DRAGEN** provides hardware-accelerated (FPGA) germline enrichment CNV and structural variant discovery. Within **CNV-Caller-Combiner**, DRAGEN is orchestrated asynchronously via the **Illumina Connected Analytics v2 (ICAv2)** CLI:
* **Target-Aware Read-Depth CNV Model**: Applies tangent-space normalisation against a Panel of Normals (PoN), GC bias correction, and HMM segmentation over captured targets.
* **Concurrent SV Discovery**: Jointly evaluates paired-end and split-read evidence for nucleotide-resolution breakpoints.
* **Hybrid Local–Cloud Bridge**: Uploads verified local alignments to ICAv2 storage, submits DRAGEN Germline Enrichment analyses, polls execution status asynchronously, streams final CNV/SV VCFs back to local Nextflow channels, and optionally cleans up cloud staging data.

---

## Processes in this module
Implemented in `modules/callers/modules-icav2-dragen.nf` (subworkflow `DRAGEN`):

| Process | Label | Function |
| :--- | :--- | :--- |
| `UPLOAD_CRAM_FILES` | `icav2_dragen` | Uploads verified alignment files (`.bam`/`.cram` + index) into the ICAv2 project (concurrency gated by `params.maxUploadForks`). |
| `GET_STATIC_FILES` | `icav2_dragen` | Resolves static reference, target BED, and PoN file IDs stored inside the ICAv2 project. |
| `CHECK_FILE_STATUS` | `icav2_dragen` | Confirms uploaded files have reached `AVAILABLE` status before launching analyses. |
| `START_ANALYSIS_BATCH` | `icav2_dragen` | Launches DRAGEN Germline Enrichment analyses on ICAv2 FPGA instances. |
| `CHECK_ANALYSIS_STATUS` | `icav2_dragen` | Polls ICAv2 job execution asynchronously until terminal state (`SUCCEEDED` / `FAILED` / `ABORTED`). |
| `DOWNLOAD_ANALYSIS_OUTPUT` | `icav2_dragen` | Downloads finished DRAGEN `.cnv.vcf.gz`, `.sv.vcf.gz`, and metrics bundles to local storage. |
| `DELETE_DATA` | `icav2_dragen` | Optionally prunes temporary uploaded alignments from ICAv2 cloud storage after download. |
| `ADD_DRAGEN_TOOL_ANNOTATION` | `bcftools` | Stamps caller provenance headers and sorts/indexes DRAGEN VCFs for consensus merging. |

---

## Required parameters
* `workflow`: `dragen` (or `full_with_dragen` for hybrid local + cloud runs)
* `--samplesheet`: Tab-delimited cohort samplesheet.
* `--projectId`: ICAv2 target project UUID.
* `--pipelineId`: ICAv2 pipeline UUID for DRAGEN Germline Enrichment.
* `--icav2_creds_dir`: Host directory holding ICAv2 credentials (`config.yaml` and `.session.ica.yaml`; default: `~/.icav2`).
* `--outdir`: Local output directory.

### Credential Mount & Container Portability
`nextflow.config` (`withLabel: 'icav2_dragen'`) binds `params.icav2_creds_dir` dynamically across both Apptainer/Singularity (`-B`) and Docker/Podman (`-v ...:ro`) alongside portable FIPS environment flags (`buildFipsContainerOptions()`):
* `params.icav2_container`: `docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0` (resolvable offline via `--offline_sif_dir`).
* `params.maxUploadForks`: Parallel upload limit (default: `4`).
* `params.uploadRetries`: Retry ceiling for transient network/API errors (default: `5`).
* Quality filter parameters: `--dragen_qual_min` (`balanced=30`), `--dragen_min_bc` (`balanced=2`), `--dragen_min_size` (`balanced=5000`).

### Initializing `icav2_creds_dir`
```bash
# Option 1: Utility workflow
nextflow run workflows/utilities/icav2_config_set.nf \
  --server_url "https://ica.illumina.com" \
  --x_api_key "$ICA_ACCESS_TOKEN"

# Option 2: Direct CLI setup
apptainer exec -B ~/.icav2:/root/.icav2 \
  docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 \
  icav2 config set
```

---

## Output Files
* `out_DRAGEN/<SAMPLE_ID>.dragen.cnv.vcf.gz` (+ `.tbi`): Annotated DRAGEN CNV callsets.
* `out_DRAGEN/<SAMPLE_ID>.dragen.sv.vcf.gz` (+ `.tbi`): DRAGEN structural variant breakends.
