#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER — DETECTOR BENCHMARKING
#
# Compares detection algorithms against long-read ground truth.
#
# Workflow:
#   1. Load long-read truth labels (from dogcatcher_longread_truth.R)
#   2. Load short-read window profiles (from dogcatcher.R --export_windows)
#   3. For each detector: run on short-read profiles, compare to truth
#   4. Report: sensitivity, specificity, precision, F1, per-gene concordance
#
# Usage:
#   Rscript dogcatcher_benchmark.R \
#     --truth truth_labels/HepG2_PacBio_truth_windows.tsv.gz \
#     --profiles dogcatcher_out/HepG2_Illumina_window_profiles.tsv.gz \
#     --output_dir benchmark_results/ \
#     --sample_name HepG2
#
# ══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

# ══════════════════════════════════════════════════════════════════════════════

option_list <- list(
  make_option("--truth", type = "character", default = NULL,
              help = "Truth window labels from dogcatcher_longread_truth.R"),
  make_option("--profiles", type = "character", default = NULL,
              help = "Short-read window profiles from dogcatcher.R --export_windows"),
  make_option(c("-o", "--output_dir"), type = "character", default = "benchmark_results",
              help = "Output directory [default: benchmark_results]"),
  make_option(c("-s", "--sample_name"), type = "character", default = "benchmark",
              help = "Sample name for output files"),
  make_option(c("-w", "--window_size"), type = "integer", default = 100,
              help = "Window size [default: 100]"),
  make_option(c("-c", "--coverage_pct"), type = "numeric", default = 0.9,
              help = "Coverage threshold for detectors that use it [default: 0.9]")
)

# ══════════════════════════════════════════════════════════════════════════════
# DETECTOR FUNCTIONS — loaded from dogcatcher2_detectors.R (single source of truth)
# ══════════════════════════════════════════════════════════════════════════════
.script_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
}, error = function(e) getwd())

.det_file <- file.path(.script_dir, "dogcatcher2_detectors.R")
if (file.exists(.det_file)) {
  source(.det_file, local = TRUE)
  cat("Loaded detectors from dogcatcher2_detectors.R:",
      paste(names(DETECTOR_REGISTRY), collapse = ", "), "\n")
} else {
  stop("Cannot find dogcatcher2_detectors.R at: ", .det_file,
       "\nRun this script from the DogcatcheR directory")
}

# ══════════════════════════════════════════════════════════════════════════════
# BENCHMARK LOGIC
# ══════════════════════════════════════════════════════════════════════════════

run_benchmark <- function(truth_file, profiles_file, output_dir, sample_name,
                           window_size = 100, coverage_pct = 0.9) {

  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("DOGCATCHER — DETECTOR BENCHMARK\n")
  cat("════════════════════════════════════════════════════════════════════════════\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # ── Load data ──
  cat("Loading truth labels...\n")
  truth <- fread(truth_file)
  cat("  ", nrow(truth), "truth windows, ",
      sum(truth$is_dog), " positive, ",
      sum(!truth$is_dog), " negative\n")

  cat("Loading short-read profiles...\n")
  profiles <- fread(profiles_file)
  cat("  ", nrow(profiles), "profile windows across ",
      length(unique(profiles$gene_name)), " genes\n")

  # ── Match genes between truth and profiles ──
  truth_genes <- unique(truth$gene_name)
  profile_genes <- unique(profiles$gene_name)
  common_genes <- intersect(truth_genes, profile_genes)
  cat("\n  Genes in truth:", length(truth_genes), "\n")
  cat("  Genes in profiles:", length(profile_genes), "\n")
  cat("  Common genes:", length(common_genes), "\n")

  # ── Run each detector ──
  all_results <- list()

  for (det_name in names(DETECTOR_REGISTRY)) {
    cat("\n── Running detector:", det_name, "──\n")
    det_fn <- DETECTOR_REGISTRY[[det_name]]

    # Check if required package is available
    skip <- FALSE
    if (det_name == "changepoint" && !requireNamespace("changepoint", quietly = TRUE)) {
      cat("  SKIPPED (install 'changepoint' package)\n")
      skip <- TRUE
    }
    if (det_name == "hmm" && !requireNamespace("depmixS4", quietly = TRUE)) {
      cat("  SKIPPED (install 'depmixS4' package)\n")
      skip <- TRUE
    }
    if (skip) next

    gene_results <- list()

    for (gname in common_genes) {
      # Get short-read profile for this gene
      gene_profile <- profiles[gene_name == gname & type == "DOG"]
      if (nrow(gene_profile) == 0) next

      # Get truth for this gene
      gene_truth <- truth[gene_name == gname]
      if (nrow(gene_truth) == 0) next

      # True DoG length = last window where is_dog == TRUE
      true_dog_windows <- gene_truth[is_dog == TRUE]
      true_length <- if (nrow(true_dog_windows) > 0) {
        max(true_dog_windows$window_idx) * window_size
      } else {
        0
      }

      # Run detector on short-read profile
      det_result <- tryCatch(
        det_fn(gene_profile, window_size, coverage_pct),
        error = function(e) list(length = NA_real_, confidence = NA_real_, method = det_name)
      )
      pred_length <- det_result$length

      gene_results[[length(gene_results) + 1]] <- data.table(
        gene_name = gname,
        detector = det_name,
        true_length = true_length,
        pred_length = pred_length,
        true_is_dog = true_length > 0,
        pred_is_dog = pred_length > 0,
        length_error = pred_length - true_length,
        length_ratio = if (true_length > 0) pred_length / true_length else NA_real_
      )
    }

    if (length(gene_results) > 0) {
      det_dt <- rbindlist(gene_results)
      all_results[[det_name]] <- det_dt

      # ── Compute metrics ──
      tp <- sum(det_dt$true_is_dog & det_dt$pred_is_dog)
      fp <- sum(!det_dt$true_is_dog & det_dt$pred_is_dog)
      fn <- sum(det_dt$true_is_dog & !det_dt$pred_is_dog)
      tn <- sum(!det_dt$true_is_dog & !det_dt$pred_is_dog)

      sensitivity <- if (tp + fn > 0) tp / (tp + fn) else NA
      specificity <- if (tn + fp > 0) tn / (tn + fp) else NA
      precision <- if (tp + fp > 0) tp / (tp + fp) else NA
      f1 <- if (!is.na(precision) && !is.na(sensitivity) && (precision + sensitivity) > 0) {
        2 * precision * sensitivity / (precision + sensitivity)
      } else NA

      # Length accuracy (for true positives)
      tp_dt <- det_dt[true_is_dog == TRUE & pred_is_dog == TRUE]
      length_cor <- if (nrow(tp_dt) > 2) cor(tp_dt$true_length, tp_dt$pred_length) else NA
      median_length_ratio <- if (nrow(tp_dt) > 0) median(tp_dt$length_ratio, na.rm = TRUE) else NA

      cat("  TP:", tp, " FP:", fp, " FN:", fn, " TN:", tn, "\n")
      cat("  Sensitivity:", round(sensitivity, 3), "\n")
      cat("  Specificity:", round(specificity, 3), "\n")
      cat("  Precision:  ", round(precision, 3), "\n")
      cat("  F1:         ", round(f1, 3), "\n")
      cat("  Length cor: ", round(length_cor, 3), "\n")
      cat("  Med length ratio:", round(median_length_ratio, 3), "\n")
    }
  }

  # ── Save combined results ──
  if (length(all_results) > 0) {
    combined <- rbindlist(all_results)
    out_file <- file.path(output_dir, paste0(sample_name, "_benchmark_per_gene.tsv.gz"))
    fwrite(combined, out_file, sep = "\t", quote = FALSE, compress = "gzip")
    cat("\nSaved per-gene results:", out_file, "\n")

    # Summary table
    summary_dt <- combined[, {
      tp <- sum(true_is_dog & pred_is_dog)
      fp <- sum(!true_is_dog & pred_is_dog)
      fn <- sum(true_is_dog & !pred_is_dog)
      tn <- sum(!true_is_dog & !pred_is_dog)
      sens <- if (tp + fn > 0) tp / (tp + fn) else NA_real_
      spec <- if (tn + fp > 0) tn / (tn + fp) else NA_real_
      prec <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
      f1 <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0) {
        2 * prec * sens / (prec + sens)
      } else NA_real_
      tp_dt <- .SD[true_is_dog == TRUE & pred_is_dog == TRUE]
      lcor <- if (nrow(tp_dt) > 2) cor(tp_dt$true_length, tp_dt$pred_length) else NA_real_

      list(TP = tp, FP = fp, FN = fn, TN = tn,
           sensitivity = round(sens, 4), specificity = round(spec, 4),
           precision = round(prec, 4), F1 = round(f1, 4),
           length_correlation = round(lcor, 4),
           n_genes = .N)
    }, by = detector]

    summary_file <- file.path(output_dir, paste0(sample_name, "_benchmark_summary.tsv"))
    fwrite(summary_dt, summary_file, sep = "\t", quote = FALSE)
    cat("Saved summary:", summary_file, "\n")

    cat("\n════════════════════════════════════════════════════════════════════════════\n")
    cat("BENCHMARK SUMMARY\n")
    cat("════════════════════════════════════════════════════════════════════════════\n")
    print(summary_dt)
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# CLI EXECUTION
# ══════════════════════════════════════════════════════════════════════════════
if (!interactive()) {
  opt <- parse_args(OptionParser(option_list = option_list))
  if (is.null(opt$truth)) stop("--truth is required")
  if (is.null(opt$profiles)) stop("--profiles is required")

  run_benchmark(
    truth_file = opt$truth,
    profiles_file = opt$profiles,
    output_dir = opt$output_dir,
    sample_name = opt$sample_name,
    window_size = opt$window_size,
    coverage_pct = opt$coverage_pct
  )
}
