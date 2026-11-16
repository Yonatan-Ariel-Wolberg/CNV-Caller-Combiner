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

## STEP 2: LOAD GENOMIC COVERAGE AND TARGET COVARIATE DATA
# Extract chromosome identifier from the reads filename by stripping the suffix
chr <- gsub("_canoes_reads_new.txt", "", in.reads)

# Read the per-target GC percentage covariate (used to normalize hybridization bias)
gc <- read.table(in.gc)$V2

# Read raw target depth counts (rows = target intervals, columns = chromosome, start, end, samples)
canoes.reads <- read.table(in.reads)

## STEP 3: FORMAT SAMPLE HEADERS AND SEQUENTIAL TARGET INDICES
# Scan sample names and assign explicit column headers to ensure correct matrix alignment
sample.names <- scan(in.samples, what="", sep="\n")
names(canoes.reads) <- c("chromosome", "start", "end", sample.names)

# Generate a continuous 1-based target index vector for HMM state tracking across the chromosome
target <- seq(1, nrow(canoes.reads))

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
        
        # Apply sample-level noise threshold gating (>= 50 calls on one chromosome = noisy library)
        if (!is.null(pass_calls) && nrow(pass_calls) >= 50) {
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
# Combine individual sample results into unified cohort-level data frames
xcnvs.pass <- do.call('rbind', xcnv.pass)
xcnvs.fail <- do.call('rbind', xcnv.fail)

# Write tab-delimited candidate CNV tables for downstream VCF conversion
write.table(xcnvs.pass, file=paste0(chr, "_CNVs_pass.csv"), sep = "\t", row.names=FALSE, col.names = TRUE, quote=FALSE)
write.table(xcnvs.fail, file=paste0(chr, "_CNVs_fail.csv"), sep = "\t", row.names=FALSE, col.names = TRUE, quote=FALSE)

# Save R workspace image for forensic auditability and rapid debugging
save.image(file=paste0(chr, "_xcnvs.RData"))

## CREATE DIRECTORIES TO PUT GENOTYPE INFO AND PLOTS
dir_plots <- paste0(chr, "_CNV_plots")
dir_geno <- paste0(chr, "_CNV_genotype")
dir.create(dir_plots)
dir.create(dir_geno)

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
