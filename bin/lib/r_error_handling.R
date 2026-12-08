# ==============================================================================
# Purpose:
#   Shared R diagnostic logging, strict error-handling, input validation, and
#   stack-traceback library for CNV-Caller-Combiner R caller scripts
#   (run_canoes.R, run_exomedepth.R, custom_ref_panel.R).
# Usage:
#   source(file.path(dirname(script_path), "lib", "r_error_handling.R"))
#   cnv_init_r_diagnostics("run_exomedepth.R")
# Environment Variables:
#   CNV_DEBUG : Set to "1"/"true" for full R call stacks and session/memory info.
# Author/Context: CNV-Caller-Combiner Shared Diagnostics Library
# ==============================================================================

cnv_is_r_debug <- function() {
    tolower(trimws(Sys.getenv("CNV_DEBUG", unset = "0"))) %in% c("1", "true", "yes", "on", "debug")
}

cnv_r_log <- function(level, script_name, msg) {
    ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")
    cat(sprintf("%s [%s] [%s] %s\n", ts, level, script_name, msg), file = stderr())
}

cnv_init_r_diagnostics <- function(script_name = "Rscript") {
    options(warn = 1, show.error.messages = TRUE, error = function() {
        err_msg <- geterrmessage()
        cat("========================================================================\n", file = stderr())
        cnv_r_log("ERROR", script_name, sprintf("R execution failed: %s", trimws(err_msg)))
        cnv_r_log("ERROR", script_name, sprintf("R version: %s | Working dir: %s", R.version.string, getwd()))
        calls <- sys.calls()
        if (length(calls) > 1) {
            cat("  R Call Stack:\n", file = stderr())
            max_frames <- min(length(calls) - 1L, 12L)
            for (i in seq_len(max_frames)) {
                frame_txt <- paste(deparse(calls[[i]], width.cutoff = 120L), collapse = " ")
                cat(sprintf("    #%d: %s\n", i, substr(frame_txt, 1L, 200L)), file = stderr())
            }
        }
        if (cnv_is_r_debug()) {
            cat("  Memory Usage (gc):\n", file = stderr())
            capture.output(print(gc()), file = stderr())
        }
        cat("  Hint: Re-run with CNV_DEBUG=1 or -profile debug for full diagnostics.\n", file = stderr())
        cat("========================================================================\n", file = stderr())
        quit(save = "no", status = 1L)
    })

    if (cnv_is_r_debug()) {
        cnv_r_log("DEBUG", script_name, sprintf("CNV_DEBUG=1 active | %s | cwd=%s", R.version.string, getwd()))
    }
}

cnv_require_file <- function(path, label = "Input file", script_name = "Rscript") {
    if (is.null(path) || is.na(path) || !nzchar(trimws(path))) {
        cnv_r_log("ERROR", script_name, sprintf("Missing required %s argument (empty path).", label))
        quit(save = "no", status = 66L)
    }
    if (!file.exists(path)) {
        cnv_r_log("ERROR", script_name, sprintf("%s does not exist: %s", label, path))
        quit(save = "no", status = 66L)
    }
    if (file.info(path)$size == 0) {
        cnv_r_log("ERROR", script_name, sprintf("%s is empty (0 bytes): %s", label, path))
        quit(save = "no", status = 65L)
    }
    invisible(path)
}

cnv_run_safely <- function(expr, context = "operation", script_name = "Rscript") {
    tryCatch(
        expr,
        error = function(e) {
            cnv_r_log("ERROR", script_name, sprintf("Failed during %s: %s", context, conditionMessage(e)))
            stop(e)
        }
    )
}
