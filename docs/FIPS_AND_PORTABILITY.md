# FIPS Compatibility, Portability, Reproducibility & Resource Engineering Guide

## 1. Root Cause of the RHEL 9 / Rocky Linux 9 FIPS Container Failure

On FIPS-140-3 enabled enterprise Linux HPC nodes (e.g., RHEL 9, Rocky Linux 9, AlmaLinux 9), the host kernel exposes `/proc/sys/crypto/fips_enabled = 1` inside unprivileged Apptainer and Singularity containers. Standard Debian/Ubuntu/Conda bioinformatics images (such as `mosdepth`, `annotsv`, `gatk`, `picard`, `qualimap`, and Go/OpenSSL-linked biocontainers) do **not** ship a Red Hat FIPS-validated OpenSSL or NSS PKCS#11 module. When a containerized binary reads `/proc/sys/crypto/fips_enabled == 1`, it aborts immediately with:

- `FIPS mode is enabled, but the required OpenSSL backend is unavailable` (OpenSSL / Go-FIPS binaries)
- `java.security.ProviderException` / `KeyStoreException` (OpenJDK SunPKCS11-FIPS initialization)

### Why Hardcoding `/home/<user>/fips_zero:/proc/sys/crypto/fips_enabled` Fails Portability
Previously, parameter JSON files embedded a personal host path (`"/home/ywolberg/fips_zero:/proc/sys/crypto/fips_enabled"`) inside `params.bind_paths`. That workaround had four defects:
1. **Non-portable**: crashed immediately for any other user or external cluster where `/home/ywolberg/fips_zero` does not exist.
2. **Incompatible with Docker / Podman / macOS / Cloud**: bind-mounting over `/proc/sys/crypto/fips_enabled` fails under Docker OCI runtimes and non-FIPS kernels.
3. **Silent profile clobbering**: the `wits` profile previously overwrote `apptainer.runOptions`, erasing `--cleanenv` (leaking host Python/R/Java environments into containers) as well as user `bind_paths`.
4. **Mount duplication warnings**: unmanaged bind lists emitted duplicate mount warnings in SLURM logs.

---

## 2. Portable Multi-Tier FIPS Strategy (`--fips_strategy`)

`CNV-Caller-Combiner` replaces personal host bind hacks with a centralized, zero-configuration, four-mode strategy controlled by `params.fips_strategy` (or composable `-profile fips_auto|fips_env|fips_bind|fips_off`):

| Mode | Container-Scoped Env Flags | Procfs Read-Only Mount (`assets/fips_disabled:ro`) | Recommended Environment |
| :--- | :--- | :--- | :--- |
| **`auto`** *(default)* | Always injected (`JAVA_TOOL_OPTIONS=-Dcom.redhat.fips=false`, `OPENSSL_FORCE_FIPS_MODE=0`, `GOFIPS=0`, `GODEBUG=fips140=off`) | Mounted **only** under Apptainer/Singularity when `/proc/sys/crypto/fips_enabled` exists and equals `1` on the launch host | General Linux, non-FIPS HPC, uniform FIPS HPC, Docker, Podman, Cloud |
| **`env`** | Always injected inside container only (host Apptainer/Nextflow untouched) | Never mounted | Docker, Podman, AWS Batch, GCP Batch, Azure Batch, macOS, strict rootless |
| **`bind`** | Always injected | Always mounted read-only (`-B ${projectDir}/assets/fips_disabled:/proc/sys/crypto/fips_enabled:ro`) under Apptainer/Singularity | Heterogeneous SLURM clusters where login/head nodes report `fips_enabled=0` while compute nodes run `fips_enabled=1` |
| **`off`** | None | None | Strict FIPS-enforcing environments using FIPS-certified container images |

Key guarantees:
- **Zero personal paths**: the read-only `0` stub lives inside the version-controlled repository at `assets/fips_disabled`.
- **Host runtime safety**: FIPS environment flags are injected **inside containers only** (`--env` / `-e`), never mutating the host Apptainer/Nextflow process (critical on Rocky Linux 9.9 where host `/usr/bin/apptainer` expects host FIPS coherence).
- **Automatic legacy sanitization & mount deduplication**: `buildContainerRunOptions()` in `nextflow.config` automatically strips legacy `*:*/proc/sys/crypto/fips_enabled*` entries from old JSON files, deduplicates bind paths, and **always preserves `--cleanenv`** across every Apptainer/Singularity profile including `wits`.

---

## 3. Reproducibility, Portability & Air-Gapped Execution

- **Deterministic Container Environment**: Every container executes with `--cleanenv`, `LC_ALL=C`, `PYTHONHASHSEED=0`, and `MPLCONFIGDIR=/tmp/mplconfig`, preventing host environment pollution, locale-dependent `sort` drift, and read-only `$HOME` crashes.
- **Strict Isolation Modifier (`-profile strict`)**: Enables `--no-home` (`params.contain_home = true`) and `process.cache = 'deep'`.
- **Immutable Container Inventory & Offline Staging**: All 23 pipeline containers are cataloged in `containers/container_manifest.lock.json`. Use `./bin/lock_containers.sh --inspect-digests` to pin SHA-256 digests and `./bin/lock_containers.sh --pull-offline /path/to/sif_cache` followed by `--offline_sif_dir /path/to/sif_cache` for air-gapped clinical hospital clusters.
- **Universal Execution Profiles** (`conf/executors.config`): Supports `standard`, `docker`, `podman`, `apptainer`, `singularity`, generic `slurm`, `pbs`, `sge`, `awsbatch`, `google_batch`, `azurebatch`, `wits`, `wits_gpu`, `biobank`, and `test`.
- **Portable `nextflow_schema.json`**: Formal parameter schema compatible with nf-core tooling and Seqera Platform.

---

## 4. Scalability, Efficiency & Resource-Savviness (`conf/resources.config`)

- **Resource Ceiling Guard (`check_max`)**: All `cpus`, `memory`, and `time` directives are clamped against `--max_cpus` (default `32`), `--max_memory` (default `128.GB`), and `--max_time` (default `72.h`).
- **Dynamic Retry Escalation**: Memory and walltime automatically scale with `task.attempt` on transient/OOM/timeout exit codes (`[104, 125, 130, 134, 137, 139, 140, 143, 247, 255]`), while deterministic input/code errors (`exit 1/2/127`) fail fast instead of burning 5× cluster hours.
- **Backfill-Friendly Right-Sizing**:
  - Lightweight GATK interval/header utilities (`PREPROCESS_INTERVALS`, `ANNOTATE_INTERVALS`, `SCATTER_INTERVALS`, `GENERATE_PLOIDY_PRIORS`, `CALC_GC_*`): reduced from `4 CPUs / 24 GB / 72 h` to `1 CPU / 6 GB*attempt / 2 h*attempt` (**−75% CPU & RAM reservation**).
  - `COLLECT_READ_COUNTS`: reduced from `4 CPUs / 24 GB / 72 h` to `2 CPUs / 8 GB*attempt / 4 h*attempt` (**−67% RAM** across cohorts).
  - `RUN_MOSDEPTH`: reduced from `24 GB` to `4 GB*attempt / 2 h*attempt` (**−83% RAM reservation**).
  - `Picard` single-threaded metrics: reduced from `4 CPUs / 16 GB` to `1 CPU / 6 GB*attempt` (**−75% CPU-hours**).
  - `CNVKIT:COVERAGE`: fixed 2× thread oversubscription (`2 CPUs` → `4 CPUs` matching two parallel `-p 2` workers); `CREATE_POOLED_REFERENCE` escalates smoothly from `16 GB*attempt` instead of unconditionally reserving `64 GB`.
- **Opt-In Node-Local Scratch (`-profile scratch` / `--use_scratch true`)**: Routes heavy I/O processes (BWA-MEM alignment, CRAM↔BAM conversion, SvABA assembly, GATK-gCNV ADVI shards) to node-local SSD/NVMe `$TMPDIR`, cutting shared BeeGFS/Lustre I/O pressure.
- **Zero-Copy Benchmark Publishing (`-profile low_disk` / `--publish_dir_mode symlink`)**: Eliminates duplicate file copies when benchmarking multi-suite factorial grids.
