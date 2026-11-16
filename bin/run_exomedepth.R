#!/usr/bin/env Rscript

# =============================================================================
# Detailed documentation: run_exomedepth.R
# Purpose: This script executes the ExomeDepth CNV calling algorithm on a single
#   target sample using a pre-computed cohort read-count matrix. It leverages
#   beta-binomial modeling and automated reference sample selection.
#
# Arguments (Positional):
#   - args[1]: Path to count matrix TSV/TXT (header: chromosome start end name <sample1> <sample2> ...)
#   - args[2]: Target sample ID (must correspond to a column name in the matrix)
#   - args[3]: Path to output CSV file
#   - args[4]: (Optional) Minimum correlation threshold for reference selection. Default: 0.97
#   - args[5]: (Optional) Transition probability for the HMM. Default: 1e-4
#
# Outputs:
#   - <output_csv>: CSV file containing called CNVs (start.p, end.p, type, nexons,
#     start, end, chromosome, id, BF, reads.expected, reads.observed, reads.ratio, sample)
# =============================================================================

suppressPackageStartupMessages({
    if (!requireNamespace("ExomeDepth", quietly = TRUE)) {
        stop("ExomeDepth package is not installed in the R environment.")
    }
    library(ExomeDepth)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    cat("Usage: run_exomedepth.R <count_matrix.txt> <sample_id> <output_csv> [min_correlation] [transition_prob]\n")
    quit(status = 1)
}

count_matrix_file <- args[1]
sample_id         <- args[2]
output_csv        <- args[3]
min_corr          <- if (length(args) >= 4) as.numeric(args[4]) else 0.97
trans_prob        <- if (length(args) >= 5) as.numeric(args[5]) else 1e-4
ref_samples_file  <- if (length(args) >= 6 && nchar(args[6]) > 0) args[6] else Sys.getenv("EXOMEDEPTH_REFERENCE_SAMPLES", unset="")

## -----------------------------------------------------------------------------
## SINGLE RESPONSIBILITY PRINCIPLE (SRP) & FUNCTIONAL OBJECTIVE:
## This script has exactly one responsibility: executing ExomeDepth Beta-Binomial
## CNV calling for a single target sample, dynamically assembling an optimal
## aggregate reference panel from the cohort to minimize technical batch noise.
## -----------------------------------------------------------------------------

## STEP 1: LOAD COHORT READ-COUNT MATRIX
cat(paste0("[ExomeDepth] Loading cohort read-count matrix from: ", count_matrix_file, "\n"))
counts <- read.table(count_matrix_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

# Verify required genomic coordinate metadata columns exist
meta_cols <- c("chromosome", "start", "end", "name")
missing_meta <- setdiff(meta_cols, colnames(counts))
if (length(missing_meta) > 0) {
    stop(paste("[ExomeDepth ERROR] Count matrix is missing required metadata columns:", paste(missing_meta, collapse = ", ")))
}

# Verify the requested test sample ID exists in matrix columns
if (!(sample_id %in% colnames(counts))) {
    stop(paste("[ExomeDepth ERROR] Target sample '", sample_id, "' was not found in count matrix columns!"))
}

# Identify potential reference samples (all cohort samples excluding the test sample)
sample_cols <- setdiff(colnames(counts), meta_cols)
ref_sample_cols <- setdiff(sample_cols, sample_id)

if (nchar(ref_samples_file) > 0 && file.exists(ref_samples_file)) {
    certified_refs <- trimws(readLines(ref_samples_file))
    certified_refs <- certified_refs[certified_refs != ""]
    cat(paste0("[ExomeDepth Two-Tier] Restricting reference candidate pool to certified samples from: ", ref_samples_file, " (count: ", length(certified_refs), ")\n"))
    constrained_refs <- intersect(ref_sample_cols, certified_refs)
    if (length(constrained_refs) >= 2) {
        ref_sample_cols <- constrained_refs
        cat(paste0("[ExomeDepth Two-Tier] Successfully constrained reference candidate pool to ", length(ref_sample_cols), " certified samples.\n"))
    } else {
        cat("[ExomeDepth WARNING] Fewer than 2 certified reference samples found in matrix! Retaining full cohort pool.\n")
    }
}

if (length(ref_sample_cols) < 2) {
    stop(paste0("[ExomeDepth ERROR] ExomeDepth requires at least 2 reference samples in cohort. Found: ", length(ref_sample_cols)))
}

## STEP 2: EXTRACT TEST COUNTS AND REFERENCE POOL MATRIX
test_counts <- counts[[sample_id]]
ref_matrix  <- as.matrix(counts[, ref_sample_cols, drop = FALSE])

# Compute interval lengths in kilobases (used for length-dependent dispersion correction)
bin_lengths <- (counts$end - counts$start + 1) / 1000.0

## STEP 3: DYNAMIC REFERENCE PANEL SELECTION (Step-Wise Forward Selection)
# Rather than using a fixed, static control cohort, ExomeDepth iteratively selects
# the subset of reference samples that maximizes the aggregate Pearson correlation (r >= 0.97)
# with the test sample, effectively neutralizing run-specific batch and enrichment biases.
cat(paste0("[ExomeDepth] Selecting optimal reference panel for sample '", sample_id, "' from ", length(ref_sample_cols), " candidates...\n"))

ref_choice <- NULL
tryCatch({
    selected_ref <- select.reference.set(
        test.counts = test_counts,
        reference.counts = ref_matrix,
        bin.length = bin_lengths,
        n.bins.reduced = min(10000, nrow(counts))
    )
    ref_choice <- selected_ref$reference.choice
}, error = function(e) {
    cat(paste0("[ExomeDepth WARNING] select.reference.set encountered an error: ", e$message, "\n"))
})

# Robust fallback: if forward stepwise selection fails, select top 5 correlated libraries
if (is.null(ref_choice) || length(ref_choice) == 0) {
    cat("[ExomeDepth WARNING] Fallback triggered: Selecting top correlated reference samples using Pearson correlation.\n")
    corrs <- apply(ref_matrix, 2, function(x) cor(test_counts, x))
    top_n <- min(5, length(ref_sample_cols))
    ref_choice <- names(sort(corrs, decreasing = TRUE))[1:top_n]
}

cat(paste0("[ExomeDepth] Selected ", length(ref_choice), " optimal reference samples: ", paste(ref_choice, collapse = ", "), "\n"))

## STEP 4: AGGREGATE REFERENCE COUNTS ACROSS SELECTED SAMPLES
# Sum read counts across selected reference samples to build an aggregate synthetic baseline
ref_aggregated <- apply(
    X = ref_matrix[, ref_choice, drop = FALSE],
    MARGIN = 1,
    FUN = sum
)

## STEP 5: INITIALIZE BETA-BINOMIAL MODEL AND FIT DISPERSION
# ExomeDepth models read depth using a Beta-Binomial distribution to capture
# overdispersion across exons that Poisson models cannot accommodate.
cat("[ExomeDepth] Initializing Beta-Binomial statistical model...\n")
ed_obj <- new(
    'ExomeDepth',
    test = test_counts,
    reference = ref_aggregated,
    formula = 'cbind(test, reference) ~ 1'
)

## STEP 6: HMM VITERBI DECODING AND BAYES FACTOR ESTIMATION
# The Hidden Markov Model decodes copy number state transitions across targets.
# Each call receives a Bayes Factor (BF = log10(P(Data|CNV) / P(Data|Normal))) reflecting confidence.
cat("[ExomeDepth] Executing CallCNVs across target intervals via Viterbi decoding...\n")
cnvs <- CallCNVs(
    x = ed_obj,
    transition.probability = trans_prob,
    chromosome = counts$chromosome,
    start = counts$start,
    end = counts$end,
    name = counts$name
)

# Format and write results
if (!is.null(cnvs@CNV.calls) && nrow(cnvs@CNV.calls) > 0) {
    res <- cnvs@CNV.calls
    res$sample <- sample_id
    write.csv(res, file = output_csv, row.names = FALSE, quote = FALSE)
    cat(paste0("[INFO] Successfully called ", nrow(res), " CNVs for sample: ", sample_id, "\n"))
} else {
    empty_df <- data.frame(
        start.p = integer(),
        end.p = integer(),
        type = character(),
        nexons = integer(),
        start = integer(),
        end = integer(),
        chromosome = character(),
        id = character(),
        BF = numeric(),
        reads.expected = numeric(),
        reads.observed = numeric(),
        reads.ratio = numeric(),
        sample = character(),
        stringsAsFactors = FALSE
    )
    write.csv(empty_df, file = output_csv, row.names = FALSE, quote = FALSE)
    cat(paste0("[INFO] Zero CNVs identified for sample: ", sample_id, "\n"))
}
