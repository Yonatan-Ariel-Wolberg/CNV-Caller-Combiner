#!/usr/bin/env Rscript

# =============================================================================
# Detailed documentation: run_exomedepth.R
# Purpose: This script executes the ExomeDepth CNV calling algorithm on a single
#   target sample using a pre-computed cohort read-count matrix. It leverages
#   beta-binomial modeling, automated reference sample selection, correlation
#   gating (min_corr), and sex-stratified calling for chrX/chrY.
#
# Arguments (Positional):
#   - args[1]: Path to count matrix TSV/TXT (header: chromosome start end name <sample1> <sample2> ...)
#   - args[2]: Target sample ID (must correspond to a column name in the matrix)
#   - args[3]: Path to output CSV file
#   - args[4]: (Optional) Minimum correlation threshold for reference selection. Default: 0.97
#   - args[5]: (Optional) Transition probability for the HMM. Default: 1e-4
#   - args[6]: (Optional) Certified reference sample list file (or NO_REF_SAMPLES_FILE)
#   - args[7]: (Optional) Sex metadata file (SampleID<TAB>M|F) for chrX/chrY stratification
#
# Outputs:
#   - <output_csv>: CSV file containing called CNVs (start.p, end.p, type, nexons,
#     start, end, chromosome, id, BF, reads.expected, reads.observed, reads.ratio, sample)
# =============================================================================

# --- Shared CNV-Caller-Combiner R diagnostics & stack-traceback handler ---
local({
    cmd_args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", cmd_args, value = TRUE)
    script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
    lib_path <- file.path(script_dir, "lib", "r_error_handling.R")
    if (file.exists(lib_path)) {
        source(lib_path, local = FALSE)
        cnv_init_r_diagnostics("run_exomedepth.R")
    }
})
# --------------------------------------------------------------------------

suppressPackageStartupMessages({
    if (!requireNamespace("ExomeDepth", quietly = TRUE)) {
        stop("ExomeDepth package is not installed in the R environment.")
    }
    library(ExomeDepth)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    cat("Usage: run_exomedepth.R <count_matrix.txt> <sample_id> <output_csv> [min_correlation] [transition_prob] [ref_samples_file] [sexinfo_file]\n")
    quit(status = 1)
}

count_matrix_file <- args[1]
sample_id         <- args[2]
output_csv        <- args[3]
min_corr          <- if (length(args) >= 4 && nchar(args[4]) > 0) as.numeric(args[4]) else 0.97
trans_prob        <- if (length(args) >= 5 && nchar(args[5]) > 0) as.numeric(args[5]) else 1e-4
ref_samples_file  <- if (length(args) >= 6 && nchar(args[6]) > 0 && args[6] != "NO_REF_SAMPLES_FILE") args[6] else Sys.getenv("EXOMEDEPTH_REFERENCE_SAMPLES", unset = "")
sexinfo_file      <- if (length(args) >= 7 && nchar(args[7]) > 0 && args[7] != "NO_SEXINFO_FILE") args[7] else Sys.getenv("EXOMEDEPTH_SEXINFO", unset = "")

if (!is.finite(min_corr)) min_corr <- 0.97
if (!is.finite(trans_prob) || trans_prob <= 0) trans_prob <- 1e-4

## Helper: Parse sex metadata file into named vector mapping SampleID -> "M" | "F" | "U"
load_sexinfo <- function(path) {
    sex_map <- character(0)
    if (nchar(path) == 0 || !file.exists(path)) {
        return(sex_map)
    }
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (length(lines) > 0) {
        lines[1] <- sub("^\ufeff", "", lines[1])
    }
    for (ln in lines) {
        ln <- trimws(gsub("\r$", "", ln))
        if (nchar(ln) == 0 || startsWith(ln, "#")) next
        parts <- strsplit(ln, "[ \t]+")[[1]]
        if (length(parts) < 2) next
        sid <- parts[1]
        if (tolower(sid) %in% c("sample", "sample_id", "sampleid", "id", "iid")) next
        raw_sex <- toupper(trimws(parts[2]))
        norm_sex <- if (raw_sex %in% c("M", "MALE", "1", "XY")) {
            "M"
        } else if (raw_sex %in% c("F", "FEMALE", "2", "XX")) {
            "F"
        } else {
            "U"
        }
        sex_map[sid] <- norm_sex
    }
    return(sex_map)
}

## Helper: Run ExomeDepth on one chromosome partition (autosomes, chrX, or chrY)
run_ed_partition <- function(part_counts, part_refs, label_str, sample_id, min_corr, trans_prob) {
    if (nrow(part_counts) < 2) {
        cat(paste0("[ExomeDepth INFO] (", label_str, ") Fewer than 2 target intervals; skipping partition.\n"))
        return(NULL)
    }
    if (length(part_refs) < 2) {
        cat(paste0("[ExomeDepth WARNING] (", label_str, ") Fewer than 2 eligible reference samples (", length(part_refs), "); skipping partition.\n"))
        return(NULL)
    }

    test_counts <- as.numeric(part_counts[[sample_id]])
    ref_matrix  <- as.matrix(part_counts[, part_refs, drop = FALSE])
    storage.mode(ref_matrix) <- "numeric"

    if (sum(test_counts, na.rm = TRUE) <= 0) {
        cat(paste0("[ExomeDepth WARNING] (", label_str, ") Test sample has zero total reads; skipping partition.\n"))
        return(NULL)
    }

    # 0-based half-open BED target length in kb (no +1 bias)
    bin_lengths <- pmax(1.0, as.numeric(part_counts$end) - as.numeric(part_counts$start)) / 1000.0

    cat(paste0("[ExomeDepth] (", label_str, ") Selecting optimal reference panel for '", sample_id,
               "' from ", length(part_refs), " candidates (", nrow(part_counts), " targets)...\n"))

    ref_choice <- NULL
    tryCatch({
        selected_ref <- select.reference.set(
            test.counts = test_counts,
            reference.counts = ref_matrix,
            bin.length = bin_lengths,
            n.bins.reduced = min(10000, nrow(part_counts))
        )
        ref_choice <- selected_ref$reference.choice
    }, error = function(e) {
        cat(paste0("[ExomeDepth WARNING] (", label_str, ") select.reference.set failed: ", e$message, "\n"))
    })

    # Safe fallback: filter out NA/NaN correlations (constant/zero ref columns) before slicing
    if (is.null(ref_choice) || length(ref_choice) == 0) {
        cat(paste0("[ExomeDepth WARNING] (", label_str, ") Fallback triggered: Selecting top correlated reference samples.\n"))
        corrs <- suppressWarnings(apply(ref_matrix, 2, function(x) cor(test_counts, x)))
        names(corrs) <- colnames(ref_matrix)
        valid_corrs <- corrs[is.finite(corrs)]
        if (length(valid_corrs) == 0) {
            cat(paste0("[ExomeDepth WARNING] (", label_str, ") No reference samples yielded finite correlation; skipping partition.\n"))
            return(NULL)
        }
        top_n <- min(5, length(valid_corrs))
        ref_choice <- names(sort(valid_corrs, decreasing = TRUE))[seq_len(top_n)]
    }

    ref_choice <- intersect(ref_choice, colnames(ref_matrix))
    if (length(ref_choice) == 0) {
        cat(paste0("[ExomeDepth WARNING] (", label_str, ") Reference selection returned empty valid set; skipping partition.\n"))
        return(NULL)
    }

    cat(paste0("[ExomeDepth] (", label_str, ") Selected ", length(ref_choice),
               " reference sample(s): ", paste(ref_choice, collapse = ", "), "\n"))

    ref_aggregated <- rowSums(ref_matrix[, ref_choice, drop = FALSE], na.rm = TRUE)

    # Enforce min_corr threshold against the aggregate reference profile
    agg_corr <- suppressWarnings(cor(test_counts, ref_aggregated))
    cat(paste0("[ExomeDepth] (", label_str, ") Aggregate test-vs-reference Pearson r = ",
               ifelse(is.finite(agg_corr), sprintf("%.4f", agg_corr), "NA"),
               " (min_corr = ", sprintf("%.4f", min_corr), ")\n"))
    if (!is.finite(agg_corr) || agg_corr < min_corr) {
        cat(paste0("[ExomeDepth WARNING] (", label_str, ") Aggregate correlation below min_corr (",
                   sprintf("%.4f", min_corr), "); suppressing unreliable CNV calls for this partition.\n"))
        return(NULL)
    }

    ed_obj <- new(
        'ExomeDepth',
        test = test_counts,
        reference = ref_aggregated,
        formula = 'cbind(test, reference) ~ 1'
    )

    cnvs <- CallCNVs(
        x = ed_obj,
        transition.probability = trans_prob,
        chromosome = part_counts$chromosome,
        start = part_counts$start,
        end = part_counts$end,
        name = part_counts$name
    )

    if (!is.null(cnvs@CNV.calls) && nrow(cnvs@CNV.calls) > 0) {
        res <- cnvs@CNV.calls
        res$sample <- sample_id
        cat(paste0("[ExomeDepth] (", label_str, ") Called ", nrow(res), " CNVs for sample '", sample_id, "'.\n"))
        return(res)
    }
    cat(paste0("[ExomeDepth] (", label_str, ") Zero CNVs called for sample '", sample_id, "'.\n"))
    return(NULL)
}

## STEP 1: LOAD COHORT READ-COUNT MATRIX
cat(paste0("[ExomeDepth] Loading cohort read-count matrix from: ", count_matrix_file, "\n"))
counts <- read.table(
    count_matrix_file,
    header = TRUE,
    sep = "\t",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    fileEncoding = "UTF-8-BOM"
)

meta_cols <- c("chromosome", "start", "end", "name")
missing_meta <- setdiff(meta_cols, colnames(counts))
if (length(missing_meta) > 0) {
    stop(paste("[ExomeDepth ERROR] Count matrix is missing required metadata columns:", paste(missing_meta, collapse = ", ")))
}

if (!(sample_id %in% colnames(counts))) {
    stop(paste("[ExomeDepth ERROR] Target sample '", sample_id, "' was not found in count matrix columns!"))
}

sample_cols <- setdiff(colnames(counts), meta_cols)
ref_sample_cols <- setdiff(sample_cols, sample_id)

if (nchar(ref_samples_file) > 0 && file.exists(ref_samples_file)) {
    certified_refs <- readLines(ref_samples_file, warn = FALSE, encoding = "UTF-8")
    if (length(certified_refs) > 0) {
        certified_refs[1] <- sub("^\ufeff", "", certified_refs[1])
    }
    certified_refs <- trimws(certified_refs)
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

## STEP 2: PARTITION AUTOSOMES VS SEX CHROMOSOMES (Plagnol et al. sex-stratified calling)
sex_map <- load_sexinfo(sexinfo_file)
sample_sex <- if (sample_id %in% names(sex_map)) unname(sex_map[sample_id]) else "U"

norm_chr <- toupper(sub("^chr", "", as.character(counts$chromosome), ignore.case = TRUE))
is_chrX <- norm_chr == "X"
is_chrY <- norm_chr == "Y"
is_mito <- norm_chr %in% c("M", "MT")
is_autosome <- !(is_chrX | is_chrY | is_mito)

all_calls <- list()

# 2A: Autosomal partition (all eligible references)
if (any(is_autosome)) {
    auto_res <- run_ed_partition(
        counts[is_autosome, , drop = FALSE],
        ref_sample_cols,
        "autosomes",
        sample_id,
        min_corr,
        trans_prob
    )
    if (!is.null(auto_res)) all_calls[[length(all_calls) + 1]] <- auto_res
}

# 2B: chrX partition (strictly same-sex reference pool required)
if (any(is_chrX)) {
    if (sample_sex %in% c("M", "F")) {
        same_sex_refs <- ref_sample_cols[ref_sample_cols %in% names(sex_map) & unname(sex_map[ref_sample_cols]) == sample_sex]
        if (length(same_sex_refs) >= 2) {
            x_res <- run_ed_partition(
                counts[is_chrX, , drop = FALSE],
                same_sex_refs,
                paste0("chrX_", sample_sex),
                sample_id,
                min_corr,
                trans_prob
            )
            if (!is.null(x_res)) all_calls[[length(all_calls) + 1]] <- x_res
        } else {
            cat(paste0("[ExomeDepth WARNING] Skipping chrX for sample '", sample_id,
                       "' (sex=", sample_sex, "): found only ", length(same_sex_refs),
                       " same-sex reference(s); >= 2 required to prevent ploidy-mismatch false positives.\n"))
        }
    } else {
        cat(paste0("[ExomeDepth WARNING] Skipping chrX for sample '", sample_id,
                   "': sample sex is unknown/unprovided (provide --sexinfo for sex-stratified chrX calling).\n"))
    }
}

# 2C: chrY partition (males only, strictly male reference pool)
if (any(is_chrY)) {
    if (sample_sex == "M") {
        male_refs <- ref_sample_cols[ref_sample_cols %in% names(sex_map) & unname(sex_map[ref_sample_cols]) == "M"]
        if (length(male_refs) >= 2) {
            y_res <- run_ed_partition(
                counts[is_chrY, , drop = FALSE],
                male_refs,
                "chrY_M",
                sample_id,
                min_corr,
                trans_prob
            )
            if (!is.null(y_res)) all_calls[[length(all_calls) + 1]] <- y_res
        } else {
            cat(paste0("[ExomeDepth WARNING] Skipping chrY for male sample '", sample_id,
                       "': found only ", length(male_refs), " male reference(s); >= 2 required.\n"))
        }
    } else {
        cat(paste0("[ExomeDepth INFO] Skipping chrY for sample '", sample_id, "' (sex=", sample_sex, ").\n"))
    }
}

## STEP 3: WRITE COMBINED CSV OUTPUT
if (length(all_calls) > 0) {
    res <- do.call(rbind, all_calls)
    write.csv(res, file = output_csv, row.names = FALSE, quote = FALSE)
    cat(paste0("[INFO] Successfully wrote ", nrow(res), " total ExomeDepth CNVs for sample: ", sample_id, "\n"))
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
