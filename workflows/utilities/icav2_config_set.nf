#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * =====================================================================================
 * WORKFLOW: icav2_config_set.nf (Illumina Connected Analytics v2 CLI Configuration)
 * =====================================================================================
 * Purpose:
 *   Configures the Illumina Connected Analytics v2 (`icav2`) CLI inside an Apptainer
 *   container and persists the resulting configuration in a host-mounted credentials
 *   directory so both host and containerised DRAGEN jobs share the same setup.
 *
 * Required inputs:
 *   --server_url        ICA server URL (for example, https://ica.illumina.com)
 *   --x_api_key         ICA API key (or via ICA_ACCESS_TOKEN / X_API_KEY / ICAV2_API_KEY)
 *
 * Optional inputs:
 *   --colormode         CLI colour mode (default: none)
 *   --table_format      CLI output table format (default: table)
 *   --icav2_container   Path to ICAv2 CLI .sif image or remote container URI
 *   --icav2_creds_dir   Host credentials directory (default: ~/.icav2)
 * =====================================================================================
 */

params.help = false

// Resolve defaults from environment variables or standard container/credentials locations
params.server_url      = System.getenv('ICA_BASE_URL') ?: null
params.x_api_key       = System.getenv('ICA_ACCESS_TOKEN') ?: System.getenv('X_API_KEY') ?: System.getenv('ICAV2_API_KEY') ?: null
params.colormode       = 'none'
params.table_format    = 'table'
params.icav2_container = params.icav2_container ?: 'docker://ywolberg/cnv-caller-combiner:icav2-cli-2.43.0'
params.icav2_creds_dir = params.icav2_creds_dir ?: (System.getProperty('user.home') + '/.icav2')

// Entry-point workflow: validates required ICAv2 parameters and container path before running setup
workflow {
    def effective_container = params.icav2_container

    // Ensure required connection parameters and container reference are present
    if (!params.server_url) {
        throw new IllegalArgumentException('Missing required parameter: --server_url')
    }
    if (!params.x_api_key) {
        throw new IllegalArgumentException('Missing required parameter: --x_api_key')
    }
    if (!effective_container) {
        throw new IllegalArgumentException('Missing required parameter: --icav2_container')
    }

    // For local container paths (non-remote URIs), verify the .sif image exists on disk
    if (!effective_container.startsWith('docker://') && !effective_container.startsWith('shub://') && !effective_container.startsWith('oras://')) {
        def container_file = file(effective_container)
        if (!container_file.exists()) {
            throw new IllegalArgumentException("ICAv2 container does not exist: ${effective_container}")
        }
        if (!container_file.name.toLowerCase().endsWith('.sif')) {
            throw new IllegalArgumentException("ICAv2 container must be a .sif file or remote container URI: ${effective_container}")
        }
    }

    // Launch the non-interactive ICAv2 configuration process with singleton value channels
    ICAV2_CONFIG_SET(
        Channel.value(params.server_url),
        Channel.value(params.x_api_key),
        Channel.value(params.colormode),
        Channel.value(params.table_format),
        Channel.value(effective_container),
        Channel.value(params.icav2_creds_dir)
    )
}

/**
 * Runs `icav2 config set` non-interactively inside the Apptainer CLI container,
 * binding the host credentials directory so authentication persists after exit.
 */
process ICAV2_CONFIG_SET {
    cpus 1
    errorStrategy 'terminate'
    maxRetries 1

    input:
    val server_url
    val x_api_key
    val colormode
    val table_format
    val icav2_container
    val icav2_creds_dir

    script:
    """
    set -euo pipefail
    # Disable shell command tracing so the API key is never echoed into Nextflow logs
    set +x

        # Verify Apptainer is available on this compute node before invoking the CLI container
        if ! command -v apptainer >/dev/null 2>&1; then
            echo "apptainer not found in PATH." >&2
            echo "On this cluster, run this workflow from a worker shell (e.g. srun --pty bash)." >&2
            exit 127
        fi
    # Ensure the host credentials directory exists before bind-mounting it
    mkdir -p "${icav2_creds_dir}"

    # Pipe the four interactive prompts (server URL, API key, colour mode, table format) into icav2 config set
    printf '%s\n%s\n%s\n%s\n' \
      '${server_url}' \
      '${x_api_key}' \
      '${colormode}' \
      '${table_format}' | \
      apptainer exec -B "${icav2_creds_dir}" "${icav2_container}" icav2 config set

    # Confirm the written configuration by reading it back from the bound directory
    echo
    echo "ICAv2 config stored in: ${icav2_creds_dir}"
    apptainer exec -B "${icav2_creds_dir}" "${icav2_container}" icav2 config get
    """

    stub:
    """
    set -euo pipefail
    # Create the credentials directory without invoking Apptainer during dry-run stub checks
    mkdir -p "${icav2_creds_dir}"
    echo "Stub run: would run '${icav2_container}' and configure ICAv2 in ${icav2_creds_dir}"
    """
}