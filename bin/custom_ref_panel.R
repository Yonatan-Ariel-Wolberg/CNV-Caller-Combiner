#!/usr/bin/env Rscript

# =============================================================================
# Detailed documentation: custom_ref_panel.R
# Purpose: Calculates per-sample custom reference panels for CLAMMS using both
#   SVD PCA coordinates and Picard technical QC metrics via K-Nearest Neighbors
#   (KNN), with optional certified reference pool gating and robust sex parsing.
#
# Arguments (Positional):
#   - args[1]: Path to PCA coordinates file (`pca.coordinates.txt`)
#   - args[2]: Path to Picard QC metrics file (`qcs_metrics`)
#   - args[3]: Path to Sex information file (`sex_info.txt`)
#   - args[4]: (Optional) Certified reference sample list (`NO_REF_SAMPLES_FILE` or path)
#   - args[5]: (Optional) Number of KNN nearest-neighbour reference samples (default: 20)
#
# Outputs:
#   - pca.pdf: Diagnostic scatter plot of PC1 vs PC2 (or PC1 if N < 2 PCs).
#   - <SAMPLE>.<K>nns.txt: List of K-nearest neighbor sample IDs per sample.
#   - <SAMPLE>.ref.panel.files.txt: Tab-separated coverage path and sex for KNNs.
#   - distance_distribution.pdf: ECDF plot of cluster centroid distances.
# =============================================================================

# --- Shared CNV-Caller-Combiner R diagnostics & stack-traceback handler ---
local({
    cmd_args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", cmd_args, value = TRUE)
    script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
    lib_path <- file.path(script_dir, "lib", "r_error_handling.R")
    if (file.exists(lib_path)) {
        source(lib_path, local = FALSE)
        cnv_init_r_diagnostics("custom_ref_panel.R")
    }
})
# --------------------------------------------------------------------------

# Load visualisation and fast kd-tree K-Nearest Neighbours libraries without startup noise
suppressPackageStartupMessages({
    library(ggplot2)
    library(FNN)
})

# Parse positional command-line arguments and validate the requested neighbour count (K)
args <- commandArgs(trailingOnly = TRUE)
in.pca <- args[1]
in.qcs <- args[2]
in.sex <- args[3]
# Optional certified control list enables two-tier reference-query gating; falls back to env var
in.ref.samples <- if (length(args) >= 4 && nchar(args[4]) > 0 && args[4] != "NO_REF_SAMPLES_FILE") args[4] else Sys.getenv("CLAMMS_REFERENCE_SAMPLES", unset = "")
knn.k.raw <- if (length(args) >= 5 && nchar(args[5]) > 0) suppressWarnings(as.integer(args[5])) else 20L
if (is.na(knn.k.raw) || knn.k.raw < 1L) {
    stop(paste0("[CLAMMS ERROR] Invalid KNN neighbour count '", args[5], "'; must be a positive integer >= 1."))
}
knn.k <- knn.k.raw

# STEP 1: Load SVD principal components dynamically (handles 1 to 4+ PCs for small cohorts)
# Unlike ExomeDepth or CANOES, which rank reference controls by pairwise read-depth correlation,
# CLAMMS builds per-sample reference panels by finding K nearest neighbours in combined
# SVD coverage-PCA and technical sequencing-QC space so controls share capture and batch profiles.
pca.data <- read.table(
    in.pca,
    sep = "\t",
    header = FALSE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = ""
)
if (ncol(pca.data) < 2) {
    stop(paste0("[CLAMMS ERROR] PCA file '", in.pca, "' must have at least 2 columns (SAMPLE + >=1 PC)."))
}
n.pcs <- ncol(pca.data) - 1
colnames(pca.data) <- c("SAMPLE", paste0("PC", seq_len(n.pcs)))
pca.data$SAMPLE <- trimws(as.character(pca.data$SAMPLE))
# Coerce every principal component column to finite numeric values, zeroing non-finite entries
for (j in 2:ncol(pca.data)) {
    pca.data[, j] <- suppressWarnings(as.numeric(pca.data[, j]))
    pca.data[!is.finite(pca.data[, j]), j] <- 0.0
}

# Generate diagnostic PCA scatter plot (falls back to a 1D strip plot if only PC1 is available)
pdf("pca.pdf")
if (n.pcs >= 2) {
    print(ggplot(pca.data, aes(x = PC1, y = PC2)) + geom_point())
} else {
    plot.df <- data.frame(PC1 = pca.data$PC1, Zero = 0)
    print(ggplot(plot.df, aes(x = PC1, y = Zero)) + geom_point() + ylab(""))
}
dev.off()

# STEP 2: Read Picard hybrid-selection and insert-size QC metrics to augment the KNN space
feature.data <- pca.data
qcs.data <- tryCatch({
    read.table(
        in.qcs,
        header = TRUE,
        sep = "\t",
        stringsAsFactors = FALSE,
        check.names = FALSE,
        comment.char = "",
        na.strings = c("", "NA", "NaN", "?")
    )
}, error = function(e) {
    warning(paste0("[CLAMMS WARNING] Unable to parse Picard QC file '", in.qcs, "': ", e$message))
    NULL
})

# Align QC rows to the PCA sample order and retain only informative, non-constant metrics
if (!is.null(qcs.data) && nrow(qcs.data) > 0 && "SAMPLE" %in% colnames(qcs.data)) {
    qcs.data$SAMPLE <- trimws(as.character(qcs.data$SAMPLE))
    matched.idx <- match(feature.data$SAMPLE, qcs.data$SAMPLE)
    qc.cols <- setdiff(colnames(qcs.data), "SAMPLE")
    added.qcs <- character(0)

    for (qc.name in qc.cols) {
        vals <- suppressWarnings(as.numeric(qcs.data[[qc.name]][matched.idx]))
        finite.vals <- vals[is.finite(vals)]
        # Include a QC metric only when at least two samples show non-zero spread; impute NAs by median
        if (length(finite.vals) >= 2 && (max(finite.vals) > min(finite.vals))) {
            med.val <- median(finite.vals)
            vals[!is.finite(vals)] <- med.val
            feature.data[[qc.name]] <- vals
            added.qcs <- c(added.qcs, qc.name)
        }
    }
    if (length(added.qcs) > 0) {
        cat(paste0("[CLAMMS] Integrated ", length(added.qcs), " Picard QC metric(s) into KNN space: ",
                   paste(added.qcs, collapse = ", "), "\n"))
    } else {
        cat("[CLAMMS] No variable Picard QC metrics available; KNN using SVD PCs only.\n")
    }
}

# STEP 3: Min-max normalise every PCA and QC feature to [0, 1] so Euclidean KNN distances
# give equal weight to each dimension regardless of raw scale (e.g. insert size vs GC dropout)
the.data.scaled <- feature.data
for (i in 2:ncol(the.data.scaled)) {
    col.vals <- as.numeric(the.data.scaled[, i])
    col.vals[!is.finite(col.vals)] <- 0.0
    mini <- min(col.vals)
    maxi <- max(col.vals)
    # Guard against zero-variance columns by assigning a constant zero vector
    if (maxi > mini) {
        the.data.scaled[, i] <- (col.vals - mini) / (maxi - mini)
    } else {
        the.data.scaled[, i] <- 0.0
    }
}

# STEP 4: Optional asymmetric certified reference pool gating (Two-Tier Reference-Query Mode)
# Restricts candidate neighbours to vetted control samples so noisy probands cannot pollute panels
ref.mask <- rep(TRUE, nrow(the.data.scaled))
if (nchar(in.ref.samples) > 0 && file.exists(in.ref.samples)) {
    cert.samples <- trimws(readLines(in.ref.samples, warn = FALSE))
    cert.samples <- cert.samples[cert.samples != ""]
    matched.mask <- the.data.scaled$SAMPLE %in% cert.samples
    # Require at least two matched controls before restricting the pool; otherwise use full cohort
    if (sum(matched.mask) >= 2) {
        ref.mask <- matched.mask
        cat(paste0("[CLAMMS Two-Tier] Restricting KNN reference pool to ", sum(ref.mask),
                   " certified controls from: ", in.ref.samples, "\n"))
    } else {
        warning(paste0("[CLAMMS WARNING] Fewer than 2 certified samples matched in PCA table; falling back to full cohort (",
                       nrow(the.data.scaled), " samples)."))
    }
}

# STEP 5: Parse sample biological sex metadata (tolerates headers, CRLF, and PLINK/XY encodings)
# Returns a normalised two-column data frame (SAMPLE, SEX in {M, F, U}) for CLAMMS ploidy modelling
parse_sex_file <- function(path) {
    sids <- character(0)
    sexes <- character(0)
    if (file.exists(path)) {
        lines <- readLines(path, warn = FALSE)
        for (ln in lines) {
            # Strip trailing CR/whitespace and skip blank or comment lines
            ln <- trimws(gsub("\r$", "", ln))
            if (nchar(ln) == 0 || startsWith(ln, "#")) next
            parts <- strsplit(ln, "[ \t]+")[[1]]
            if (length(parts) < 2) next
            sid <- parts[1]
            # Ignore common header labels in the first column
            if (tolower(sid) %in% c("sample", "sample_id", "sampleid", "id", "iid")) next
            raw_sex <- toupper(trimws(parts[2]))
            # Standardise male/female/unknown sex codes to CLAMMS M/F/U tokens
            norm_sex <- if (raw_sex %in% c("M", "MALE", "1", "XY")) {
                "M"
            } else if (raw_sex %in% c("F", "FEMALE", "2", "XX")) {
                "F"
            } else {
                "U"
            }
            sids <- c(sids, sid)
            sexes <- c(sexes, norm_sex)
        }
    }
    data.frame(SAMPLE = sids, SEX = sexes, stringsAsFactors = FALSE)
}
sex.data <- parse_sex_file(in.sex)

# STEP 6: Select K-nearest reference controls for each sample (strictly excluding self)
# Mirrors the leave-one-out reference-panel principle used by ExomeDepth and CANOES,
# while using kd-tree Euclidean proximity in normalised PCA+QC space for CLAMMS mixture fitting
feat.cols <- seq(2, ncol(the.data.scaled))
cluster.dists <- numeric(nrow(the.data.scaled))

for (i in seq_len(nrow(the.data.scaled))) {
    sample.i <- the.data.scaled$SAMPLE[i]
    # Prefer certified controls excluding the query sample; relax to cohort peers if none remain
    cand.idx <- which(ref.mask & (the.data.scaled$SAMPLE != sample.i))
    if (length(cand.idx) == 0) {
        cand.idx <- which(the.data.scaled$SAMPLE != sample.i)
    }
    if (length(cand.idx) == 0) {
        # Singleton cohort edge case: fall back to self so downstream CLAMMS inputs remain valid
        nn.global.idx <- c(i)
    } else {
        # Cap K to available candidate controls and query FNN kd-tree for nearest neighbours
        k.i <- max(1, min(knn.k, length(cand.idx)))
        ref.mat <- as.matrix(the.data.scaled[cand.idx, feat.cols, drop = FALSE])
        qry.mat <- as.matrix(the.data.scaled[i, feat.cols, drop = FALSE])
        knn.res <- get.knnx(data = ref.mat, query = qry.mat, k = k.i, algorithm = "kd_tree")
        nn.global.idx <- cand.idx[as.integer(knn.res$nn.index[1, ])]
    }

    nn.sampleids <- the.data.scaled$SAMPLE[nn.global.idx]
    k.actual <- length(nn.sampleids)

    # Write plain list of selected neighbour sample IDs for audit provenance
    fname.nns <- paste0(sample.i, ".", k.actual, "nns.txt")
    write.table(nn.sampleids, fname.nns, quote = FALSE, row.names = FALSE, col.names = FALSE)

    # Emit CLAMMS reference panel manifest mapping each control's normalised coverage BED to its sex
    nn.paths <- paste0(nn.sampleids, ".norm.cov.bed")
    nn.sex <- sex.data$SEX[match(nn.sampleids, sex.data$SAMPLE)]
    ref.panel.df <- data.frame(PATH = nn.paths, SEX = nn.sex, stringsAsFactors = FALSE)
    if (any(is.na(ref.panel.df$SEX))) {
        warning(paste("Some nearest neighbors for sample", sample.i, "were not found in sexinfo. Defaulting missing sex codes to U."))
        ref.panel.df$SEX[is.na(ref.panel.df$SEX)] <- "U"
    }
    fname.panel <- paste0(sample.i, ".ref.panel.files.txt")
    write.table(ref.panel.df, fname.panel, quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)

    # Compute Euclidean distance from the sample to its chosen reference panel centroid for QC
    center <- colMeans(the.data.scaled[nn.global.idx, feat.cols, drop = FALSE])
    cluster.dists[i] <- as.numeric(dist(rbind(as.numeric(the.data.scaled[i, feat.cols]), as.numeric(center))))
}

the.data.scaled$DistanceToClusterMean <- cluster.dists

# Plot empirical cumulative distribution of panel-centroid distances to flag outlier samples
pdf("distance_distribution.pdf")
plot(ecdf(the.data.scaled$DistanceToClusterMean))
dev.off()
