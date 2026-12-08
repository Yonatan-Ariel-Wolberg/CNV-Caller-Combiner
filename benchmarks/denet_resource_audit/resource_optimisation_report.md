# Denet + Nextflow Resource Optimisation Report

- **Processes audited**: `86`
- **Crash / oversubscription hazards**: `6`
- **Over-allocated processes (SLURM backfill savings)**: `24`
- **I/O-bound candidates (`-profile scratch` / smaller batches)**: `3`

## Priority Findings

| Process | Source | N | Peak RSS | Cur → Rec Mem | Max CPU | Cur → Rec CPU | Max Time | Cur → Rec Time | Diagnostics |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `GEN_EXOMEDEPTH_COUNTS` | denet+trace | 4 | 3.7 GB | 6.0G → **6G** | 91.2% | 1 → **1** | 560.2m | 6.0h → **24h** | `TIME_TIMEOUT_RISK;IO_BOUND_USE_SCRATCH_OR_SMALLER_BATCH` |
| `EXTRACT_FEATURES` | trace | 110 | 17.5 GB | 4.0G → **24G** | 99.7% | 1 → **1** | 20.3m | 4.0h → **1h** | `MEM_UNDERALLOCATED_OOM_RISK` |
| `GENERATE_WINDOWS` | trace | 3 | 3.8 GB | 4.0G → **6G** | 123.1% | 2 → **1** | 4.2m | 4.0h → **1h** | `MEM_UNDERALLOCATED_OOM_RISK;CPU_OVERALLOCATED` |
| `GET_PICARD_QC_METRICS` | denet+trace | 481 | 2.2 GB | 6.0G → **4G** | 185.8% | 1 → **2** | 128.2m | 4.0h → **4h** | `CPU_OVERSUBSCRIBED_PIN_OMP` |
| `GERMLINE_CNV_CALLER_COHORT` | denet+trace | 108 | 2.0 GB | 24.0G → **3G** | 1427.0% | 8 → **8** | 84.0m | 24.0h → **3h** | `MEM_OVERALLOCATED;CPU_OVERSUBSCRIBED_PIN_OMP` |
| `GEN_READ_COUNTS` | trace | 88 | 1.4 GB | 2.0G → **2G** | 72.0% | 1 → **1** | 142.7m | 2.0h → **4h** | `TIME_TIMEOUT_RISK;IO_BOUND_USE_SCRATCH_OR_SMALLER_BATCH` |
| `SAMTOOLS_DOC` | denet+trace | 448 | 0.12 GB | 4.0G → **2G** | 99.4% | 2 → **1** | 66.7m | 4.0h → **2h** | `CPU_OVERALLOCATED;IO_BOUND_USE_SCRATCH_OR_SMALLER_BATCH` |
| `POSTPROCESS_CALLS` | trace | 210 | 2.7 GB | 12.0G → **6G** | 97.1% | 2 → **1** | 22.1m | 6.0h → **1h** | `MEM_OVERALLOCATED;CPU_OVERALLOCATED` |
| `DETERMINE_PLOIDY_COHORT` | trace | 3 | 2.0 GB | 24.0G → **3G** | 209.6% | 4 → **4** | 8.8m | 8.0h → **1h** | `MEM_OVERALLOCATED` |
| `FILTER_INTERVALS` | trace | 3 | 1.6 GB | 24.0G → **3G** | 75.7% | 4 → **1** | 1.3m | 8.0h → **1h** | `MEM_OVERALLOCATED;CPU_OVERALLOCATED` |
| `CREATE_POOLED_REFERENCE` | trace | 3 | 1.5 GB | 16.0G → **3G** | 93.0% | 2 → **1** | 13.3m | 6.0h → **1h** | `MEM_OVERALLOCATED;CPU_OVERALLOCATED` |
| `RUN_EXOMEDEPTH` | trace | 110 | 1.2 GB | 6.0G → **2G** | 176.6% | 2 → **2** | 3.7m | 4.0h → **1h** | `MEM_OVERALLOCATED` |
| `COVERAGE` | denet+trace | 512 | 1.04 GB | 8.0G → **2G** | 333.3% | 4 → **4** | 113.9m | 4.0h → **4h** | `MEM_OVERALLOCATED` |
| `GATK_DOC` | denet+trace | 454 | 1.0 GB | 12.0G → **2G** | 115.0% | 2 → **1** | 215.4m | 8.0h → **6h** | `MEM_OVERALLOCATED;CPU_OVERALLOCATED` |
| `ANNOTATE_INTERVALS` | trace | 3 | 0.93 GB | 6.0G → **2G** | 144.7% | 1 → **1** | 0.4m | 2.0h → **1h** | `MEM_OVERALLOCATED` |
| `CALC_GC_XHMM` | trace | 3 | 0.91 GB | 6.0G → **2G** | 125.5% | 1 → **1** | 1.1m | 2.0h → **1h** | `MEM_OVERALLOCATED` |
| `PREPROCESS_INTERVALS` | trace | 3 | 0.91 GB | 6.0G → **2G** | 130.4% | 1 → **1** | 1.0m | 2.0h → **1h** | `MEM_OVERALLOCATED` |
| `SCATTER_INTERVALS` | trace | 3 | 0.89 GB | 6.0G → **2G** | 133.6% | 1 → **1** | 0.4m | 2.0h → **1h** | `MEM_OVERALLOCATED` |
| `CALL_CNV` | trace | 210 | 0.85 GB | 6.0G → **2G** | 108.3% | 2 → **1** | 5.5m | 4.0h → **1h** | `MEM_OVERALLOCATED;CPU_OVERALLOCATED` |
| `CALC_GC_CANOES` | trace | 69 | 0.62 GB | 6.0G → **2G** | 170.0% | 1 → **1** | 1.9m | 2.0h → **1h** | `MEM_OVERALLOCATED` |
| `GET_PICARD_MEAN_INSERT_SIZE` | trace | 491 | 0.54 GB | 6.0G → **2G** | 102.7% | 1 → **1** | 33.0m | 4.0h → **1h** | `MEM_OVERALLOCATED` |
| `CREATE_PCA_DATA` | trace | 3 | 0.03 GB | 4.0G → **2G** | 103.0% | 2 → **1** | 2.7m | 4.0h → **1h** | `CPU_OVERALLOCATED` |
| `TRAIN_MODELS` | trace | 210 | 0.01 GB | 4.0G → **2G** | 89.0% | 2 → **1** | 1.1m | 4.0h → **1h** | `CPU_OVERALLOCATED` |
| `ENFORCE_SEX_METADATA` | trace | 3 | 0.01 GB | 6.0G → **2G** | 14.6% | 1 → **1** | 0.2m | 2.0h → **1h** | `MEM_OVERALLOCATED` |
| `CALL_CNVS` | trace | 210 | 0.01 GB | 4.0G → **2G** | 82.9% | 2 → **1** | 0.0m | 4.0h → **1h** | `CPU_OVERALLOCATED` |
| `COMBINE_CLAMMS_CNVS` | trace | 3 | 0.01 GB | 4.0G → **2G** | 8.0% | 2 → **1** | 0.0m | 4.0h → **1h** | `CPU_OVERALLOCATED` |
| `CONVERT_CLAMMS_TO_VCF` | trace | 3 | 0.01 GB | 4.0G → **2G** | 28.0% | 2 → **1** | 0.0m | 4.0h → **1h** | `CPU_OVERALLOCATED` |
| `NORMALIZE_DOC` | trace | 200 | 0.01 GB | 4.0G → **2G** | 75.2% | 2 → **1** | 0.0m | 4.0h → **1h** | `CPU_OVERALLOCATED` |

## Applying Recommendations

Test or override directly on your next run without modifying repository files:
```bash
nextflow run main.nf -profile wits,medium,balanced,denet -c <outdir>/telemetry/denet/resources.recommended.config -resume
```
