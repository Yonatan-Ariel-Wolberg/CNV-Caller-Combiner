#!/usr/bin/env Rscript

# =============================================================================
# Detailed documentation: run_canoes.R
# Purpose: This pipeline orchestrator script runs the CANOES (Copy Number
#   Variation Detection in Clinical Exome Sequence Data) caller. It parses
#   exome target GC content, read counts, and sample IDs, checks and installs
#   required R dependencies, dynamically sets up parallel processing using
#   multiple CPU cores, invokes the core calling/genotyping functions,
#   and outputs formatted candidate CNV predictions.
#
# Arguments (Positional):
#   - args[1]: Path to GC content file (e.g. `gc.txt`)
#   - args[2]: Path to read counts matrix (e.g. `canoes_reads_new.txt`)
#   - args[3]: Path to sample names file (one sample per line)
#   - args[4]: (Optional) Number of CPU cores for parallelization. Default is 1.
#   - args[5]: (Optional) Certified reference sample list (`NO_REF_SAMPLES_FILE` or path).
#   - args[6]: (Optional) Max calls per chromosome before shunting to CNVs_fail.csv (default: 50; <=0 disables).
#
# Outputs:
#   - <CHR>_CNVs_pass.csv: High-confidence CNV calls (few overall sample calls).
#   - <CHR>_CNVs_fail.csv: Low-confidence/outlier sample CNV calls.
#   - <CHR>_xcnvs.RData: Serialized R session image for post-processing/debugging.
#   - <CHR>_CNV_plots/: Folder containing visual coverage plots of CNV calls.
#   - <CHR>_CNV_genotype/: Folder containing genotype quality scores per sample.
# =============================================================================

## LOAD THE REQUIRED PACKAGES - INSTALL IF MISSING!
# Packages are checked and automatically installed from CRAN if missing.
# --- Shared CNV-Caller-Combiner R diagnostics & stack-traceback handler ---
local({
    cmd_args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", cmd_args, value = TRUE)
    script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
    lib_path <- file.path(script_dir, "lib", "r_error_handling.R")
    if (file.exists(lib_path)) {
        source(lib_path, local = FALSE)
        cnv_init_r_diagnostics("run_canoes.R")
    }
})
# --------------------------------------------------------------------------

if(!require(nnls)){
    install.packages("nnls", dependencies=TRUE)
    library("nnls")
}
if(!require(Hmisc)){
    install.packages("Hmisc", dependencies=TRUE)
    library("Hmisc")
}
if(!require(mgcv)){
    install.packages("mgcv", dependencies=TRUE)
    library("mgcv")
}
if(!require(plyr)){
    install.packages("plyr", dependencies=TRUE)
    library("plyr")
}

## -----------------------------------------------------------------------------
## SINGLE RESPONSIBILITY PRINCIPLE (SRP) & FUNCTIONAL OBJECTIVE:
## This script has exactly one responsibility: executing Negative Binomial HMM
## exome CNV calling on a multi-sample cohort for a single chromosome partition,
## modeling GC-content covariates, and gating out technical noise outliers.
## -----------------------------------------------------------------------------

## STEP 1: PARSE USER COMMAND-LINE ARGUMENTS
# Extract input files passed from the Nextflow caller wrapper
args = commandArgs(trailingOnly=TRUE)
in.gc <- args[1]        # Path to target interval GC content file (e.g., chr1_gc.txt)
in.reads <- args[2]     # Path to multicov read depth matrix (e.g., chr1_canoes_reads_new.txt)
in.samples <- args[3]   # Path to newline-delimited sample names list
num_cores <- if (length(args) >= 4) as.integer(args[4]) else 1  # CPU threads allocated by SLURM
if (length(args) >= 5 && nchar(args[5]) > 0 && args[5] != "NO_REF_SAMPLES_FILE" && file.exists(args[5])) {
    Sys.setenv(CANOES_REFERENCE_SAMPLES = normalizePath(args[5]))
    cat(paste0("[CANOES Two-Tier] Enforcing certified reference pool from CLI argument: ", args[5], "\n"))
}
max_calls_per_chr <- if (length(args) >= 6 && nchar(args[6]) > 0) suppressWarnings(as.integer(args[6])) else 50L
if (is.na(max_calls_per_chr)) {
    stop(paste0("[CANOES ERROR] Invalid max_calls_per_chr argument '", args[6], "'; expected integer."))
}

## STEP 2: LOAD GENOMIC COVERAGE AND TARGET COVARIATE DATA
# Extract chromosome identifier from the reads filename by stripping the suffix
chr <- gsub("_canoes_reads_new.txt", "", basename(in.reads))

# Read the per-target GC percentage covariate (used to normalize hybridization bias)
gc_df <- read.table(in.gc, sep="\t", header=FALSE, comment.char="", stringsAsFactors=FALSE)
gc <- gc_df$V2

# Read raw target depth counts (rows = target intervals, columns = chromosome, start, end, samples)
canoes.reads <- read.table(in.reads, sep="\t", header=FALSE, comment.char="", stringsAsFactors=FALSE)

## STEP 3: FORMAT SAMPLE HEADERS AND SEQUENTIAL TARGET INDICES
# Scan sample names and assign explicit column headers to ensure correct matrix alignment
sample.names <- trimws(scan(in.samples, what="", sep="\n", quiet=TRUE))
sample.names <- sample.names[nchar(sample.names) > 0]

if (nrow(canoes.reads) != length(gc)) {
    stop(sprintf("[CANOES] Target row count mismatch for %s: reads has %d rows, GC has %d rows",
                 chr, nrow(canoes.reads), length(gc)))
}
if (ncol(canoes.reads) != 3 + length(sample.names)) {
    stop(sprintf("[CANOES] Column count mismatch for %s: reads has %d columns, expected 3 + %d samples (%d)",
                 chr, ncol(canoes.reads), length(sample.names), 3 + length(sample.names)))
}
names(canoes.reads) <- c("chromosome", "start", "end", sample.names)

# Generate a continuous 1-based target index vector for HMM state tracking across the chromosome
target <- seq_len(nrow(canoes.reads))

# Bind target indices and GC covariates to the front of the read counts matrix
canoes.reads <- cbind(target, gc, canoes.reads)

## STEP 4: SOURCE CORE CANOES ALGORITHMIC ENGINE
# Dynamically locate CANOES.R in the same directory as this wrapper script
args0 <- commandArgs(FALSE)
script_path <- sub("--file=", "", args0[grep("--file=", args0)])
script_dir  <- if (length(script_path) > 0) dirname(normalizePath(script_path)) else "."
source(file.path(script_dir, "CANOES.R"))

library(parallel)

# Pre-allocate output lists for parallel worker results
xcnv.pass <- vector('list', length(sample.names))  # High-confidence CNV candidates
xcnv.fail <- vector('list', length(sample.names))  # Noisy/outlier library calls

## STEP 5: ASYNCHRONOUS PARALLEL CNV DISCOVERY ACROSS SAMPLES
# Parallelize sample calling across allocated CPU cores using mclapply.
# BIOPHYSICAL GATING PRINCIPLE:
# In clinical exome cohorts, true germline CNVs are rare events. If an individual sample
# generates >= 50 calls on a single chromosome, it indicates severe technical noise
# (e.g., capture batch effects or high GC fluctuation). The script gates these calls
# into a separate 'fail' container to prevent polluting downstream clinical consensus.
cat("\n[CANOES] Initiating Negative Binomial HMM CNV calling across", length(sample.names), "samples using", num_cores, "cores...\n")
results <- mclapply(1:length(sample.names), function(i) {
    sname <- sample.names[i]
    res <- list(pass = NULL, fail = NULL)
    tryCatch(
    {
        # Execute the core HMM Viterbi decoding for the target sample
        pass_calls <- CallCNVs(sname, canoes.reads)
        
        # Apply sample-level noise threshold gating (>= max_calls_per_chr calls on one chromosome = noisy library; <=0 disables)
        if (!is.null(pass_calls) && max_calls_per_chr > 0L && nrow(pass_calls) >= max_calls_per_chr) {
            message(sprintf("[CANOES GATE] Shunting %d calls on %s for sample %s to CNVs_fail.csv (threshold >= %d; inspect for fragmented aneuploidy).",
                            nrow(pass_calls), chr, sname, max_calls_per_chr))
            res$fail <- pass_calls
        } else {
            res$pass <- pass_calls
        }
    },
    error = function(e) {
        message(paste('[CANOES ERROR] Processing failed for sample:', sname))
        print(e)
    },
    warning = function(w) {
        message(paste('[CANOES WARNING] Warning in sample:', sname))
        print(w)
    }
    )
    return(res)
}, mc.cores = num_cores)

# Populate pass and fail lists from worker thread responses
for (i in 1:length(sample.names)){
    xcnv.pass[[i]] <- results[[i]]$pass
    xcnv.fail[[i]] <- results[[i]]$fail
}
cat("[CANOES] Completed CNV calling phase.\n")

## STEP 6: AGGREGATE RESULTS, EMIT CSV CANDIDATES, AND SERIALIZE SESSION
# Combine individual sample results into unified cohort-level data frames with guaranteed canonical column order
empty_cnvs <- data.frame(
    SAMPLE=character(0), CNV=character(0), INTERVAL=character(0),
    KB=numeric(0), CHR=character(0), MID_BP=numeric(0),
    TARGETS=character(0), NUM_TARG=numeric(0),
    MLCN=numeric(0), Q_SOME=numeric(0), stringsAsFactors=FALSE
)
canonical_cols <- names(empty_cnvs)
xcnv.pass.nonnull <- Filter(function(x) !is.null(x) && is.data.frame(x) && nrow(x) > 0, xcnv.pass)
xcnv.fail.nonnull <- Filter(function(x) !is.null(x) && is.data.frame(x) && nrow(x) > 0, xcnv.fail)
xcnvs.pass <- if (length(xcnv.pass.nonnull) > 0) do.call('rbind', xcnv.pass.nonnull)[, canonical_cols, drop=FALSE] else empty_cnvs
xcnvs.fail <- if (length(xcnv.fail.nonnull) > 0) do.call('rbind', xcnv.fail.nonnull)[, canonical_cols, drop=FALSE] else empty_cnvs

# Write tab-delimited candidate CNV tables for downstream VCF conversion
write.table(xcnvs.pass, file=paste0(chr, "_CNVs_pass.csv"), sep = "\t", row.names=FALSE, col.names = TRUE, quote=FALSE)
write.table(xcnvs.fail, file=paste0(chr, "_CNVs_fail.csv"), sep = "\t", row.names=FALSE, col.names = TRUE, quote=FALSE)

# Save R workspace image for forensic auditability and rapid debugging
save.image(file=paste0(chr, "_xcnvs.RData"))

## CREATE DIRECTORIES TO PUT GENOTYPE INFO AND PLOTS
dir_plots <- paste0(chr, "_CNV_plots")
dir_geno <- paste0(chr, "_CNV_genotype")
dir.create(dir_plots, showWarnings = FALSE)
dir.create(dir_geno, showWarnings = FALSE)

unique_samples <- unique(xcnvs.pass$SAMPLE)
if (length(unique_samples) > 0) {
    cat("\nI am now genotyping and plotting CNVs in parallel\n")
    mclapply(unique_samples, function(the.sample) {
        ## GENOTYPE ALL THE CNV CALLS MADE ABOVE PER SAMPLE
        # Calculate detailed quality metrics for the predicted intervals.
        the.name <- paste0(the.sample, "_", chr, "_genotype")
        gen_df <- GenotypeCNVs(xcnvs.pass, the.sample, canoes.reads)
        write.table(gen_df, file=paste0(dir_geno, "/", the.name, ".csv"), sep = "\t", row.names=FALSE, col.names=TRUE, quote=FALSE)
        
        ## PLOT ALL THE CNV CALLS PER SAMPLE    
        # Generate diagnostic coverages vs reference distribution plots.
        pdf(paste0(dir_plots, "/", the.sample, "_", chr, "_CNVs_plot.pdf"))
        the.sample.cnvs <- xcnvs.pass[xcnvs.pass$SAMPLE==the.sample,]
        if (the.sample %in% the.sample.cnvs$SAMPLE){
            for (i in 1:nrow(the.sample.cnvs)){
                PlotCNV(canoes.reads, the.sample.cnvs[i, "SAMPLE"], the.sample.cnvs[i, "TARGETS"])        
            }
        }
        dev.off()
    }, mc.cores = num_cores)
    cat("-- Done genotyping and plotting\n")
}
