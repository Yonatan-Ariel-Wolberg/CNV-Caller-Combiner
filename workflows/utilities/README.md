# Workflow Utilities (`workflows/utilities/`)

This directory contains specialized auxiliary Nextflow workflows and utility pipelines used for cohort preprocessing, mosdepth coverage calculations, score-separated evaluations, and cloud platform setups.

## Included Workflows

- `ddduk-90-control-filter-merge-freq.nf`: Filters and merges allele frequencies across control cohort panels.
- `ddduk-90-mosdepth-filter-merge-freq.nf`: Computes target coverage with mosdepth, applies threshold filters, and computes frequencies.
- `evaluate_score_separated.nf`: Evaluates caller and combiner performance stratified by score bands and thresholds.
- `icav2_config_set.nf`: Generates and verifies Illumina Connected Analytics (ICAv2) configuration and project tokens into a host credentials directory.

---

## ICAv2 Credentials Directory (`icav2_creds_dir`)

The `icav2_creds_dir` parameter specifies the host filesystem directory where Illumina Connected Analytics CLI authentication tokens and session configurations are persisted and read.

### Default Configuration
- **Parameter**: `params.icav2_creds_dir` (default in `nextflow.config`: `~/.icav2`, or `${System.getProperty('user.home')}/.icav2`).
- **Container Target**: The directory is mounted into the ICAv2 CLI container directly at `${params.icav2_creds_dir}` (or user's `$HOME/.icav2`).

### Files in `icav2_creds_dir`
When configured, this directory holds two essential YAML files:
1. `config.yaml`: Platform base URL endpoint (e.g., `https://ica.illumina.com`), output format (`table`, `json`), and CLI visual preferences.
2. `.session.ica.yaml`: Current session JSON Web Token (JWT), tenant information, and active project credentials.

### How to Configure `icav2_creds_dir`

#### Method A: Using `icav2_config_set.nf` (Automated)
```bash
nextflow run workflows/utilities/icav2_config_set.nf \
  --server_url "https://ica.illumina.com" \
  --x_api_key "$X_API_KEY"
```
*(Note: `--icav2_container` and `--icav2_creds_dir` are automatically inherited from `nextflow.config`, but can be overridden if needed).*

#### Method B: Interactive Configuration via Apptainer/Singularity
```bash
apptainer exec -B ~/.icav2 \
  docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 \
  icav2 config set
```
Follow the interactive prompts:
- **Server Base URL**: `https://ica.illumina.com`
- **X-API-Key**: `<your-api-key>`

#### Method C: Verification
Verify that credentials are valid and active:
```bash
apptainer exec -B ~/.icav2 \
  docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0 \
  icav2 config get
```

---

*(Backward compatibility symlinks are maintained at repository root).*
