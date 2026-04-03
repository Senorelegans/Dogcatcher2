#!/usr/bin/env Rscript
# Benchmark all Illumina detector runs against PacBio long-read truth
# Outputs a table: detector × window_size × rep with precision/recall/F1/boundary metrics

suppressPackageStartupMessages({
  library(data.table)
})

# ── Load truth ──────────────────────────────────────────────────────────
truth <- fread("~/data/sgnex_results/truth_v2/HepG2_PacBio/HepG2_PacBio_truth_dogs.tsv.gz")
truth <- truth[n_reads_readthrough >= 2 & max_extension >= 4000]
truth[, gid := sub("[.][0-9]+$", "", gene_id)]
cat("PacBio truth genes (>=4kb, >=2 reads):", nrow(truth), "\n\n")

# ── Scan all result dirs ────────────────────────────────────────────────
bench_dir <- "~/data/sgnex_results/illumina_bench"
result_dirs <- list.dirs(bench_dir, recursive = FALSE)

results <- list()

for (d in result_dirs) {
  csv <- list.files(d, pattern = "_results\\.csv$", full.names = TRUE)
  if (length(csv) == 0) next

  dname <- basename(d)
  parts <- strsplit(dname, "_w")[[1]]
  rep <- parts[1]
  rest <- strsplit(parts[2], "_", fixed = FALSE)[[1]]
  win <- as.integer(rest[1])
  det <- paste(rest[-1], collapse = "_")

  det_data <- fread(csv[1])
  dogs <- det_data[type == "DOG" & length >= 4000]

  if (nrow(dogs) > 0) {
    dogs[, gid := sub("[.][0-9]+$", "", gene_id)]
    det_genes <- dogs[, .(pred_length = max(length)), by = gid]
  } else {
    det_genes <- data.table(gid = character(0), pred_length = numeric(0))
  }

  # Merge with truth
  tp <- sum(det_genes$gid %in% truth$gid)
  fp <- sum(!det_genes$gid %in% truth$gid)
  fn <- sum(!truth$gid %in% det_genes$gid)

  sens <- if (tp + fn > 0) tp / (tp + fn) else NA
  prec <- if (tp + fp > 0) tp / (tp + fp) else NA
  f1 <- if (!is.na(sens) && !is.na(prec) && (sens + prec) > 0) 2 * sens * prec / (sens + prec) else NA

  # Length accuracy for TPs
  tp_genes <- merge(det_genes, truth[, .(gid, truth_max = max_extension, truth_med = median_extension)], by = "gid")
  if (nrow(tp_genes) > 2) {
    cor_max <- cor(tp_genes$pred_length, tp_genes$truth_max)
    cor_med <- cor(tp_genes$pred_length, tp_genes$truth_med)
    ratio_med <- median(tp_genes$pred_length / tp_genes$truth_med)
    mae_med <- median(abs(tp_genes$pred_length - tp_genes$truth_med))
  } else {
    cor_max <- NA; cor_med <- NA; ratio_med <- NA; mae_med <- NA
  }

  results[[dname]] <- data.table(
    rep = rep, window_size = win, detector = det,
    n_dogs = nrow(dogs), TP = tp, FP = fp, FN = fn,
    recall = round(sens, 4), precision = round(prec, 4), F1 = round(f1, 4),
    cor_vs_max = round(cor_max, 4), cor_vs_median = round(cor_med, 4),
    ratio_vs_median = round(ratio_med, 4), mae_vs_median_bp = round(mae_med)
  )
}

dt <- rbindlist(results)
dt <- dt[order(-F1)]

cat("════════════════════════════════════════════════════════════════════════════\n")
cat("FULL RESULTS (sorted by F1)\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
print(dt, nrows = 50)

# ── Summary: average across reps ────────────────────────────────────────
cat("\n\n════════════════════════════════════════════════════════════════════════════\n")
cat("AVERAGED ACROSS REPS\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
avg <- dt[, .(
  mean_dogs = round(mean(n_dogs)),
  mean_recall = round(mean(recall, na.rm=TRUE), 4),
  mean_precision = round(mean(precision, na.rm=TRUE), 4),
  mean_F1 = round(mean(F1, na.rm=TRUE), 4),
  mean_cor_median = round(mean(cor_vs_median, na.rm=TRUE), 4),
  mean_ratio_median = round(mean(ratio_vs_median, na.rm=TRUE), 4),
  mean_mae_median = round(mean(mae_vs_median_bp, na.rm=TRUE))
), by = .(detector, window_size)]
avg <- avg[order(-mean_F1)]
print(avg)

fwrite(dt, "~/data/sgnex_results/benchmark_illumina_full.tsv", sep = "\t")
fwrite(avg, "~/data/sgnex_results/benchmark_illumina_avg.tsv", sep = "\t")
cat("\nSaved to ~/data/sgnex_results/benchmark_illumina_*.tsv\n")
