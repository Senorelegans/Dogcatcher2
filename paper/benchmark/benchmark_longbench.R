#!/usr/bin/env Rscript
# LongBench Benchmark — polyA filtered, PacBio/ONT/Consensus truth
library(data.table)
library(GenomicRanges)
library(rtracklayer)

BASE <- path.expand("~/data/longbench_results/dogcatcher_v3")
TRUTH_BASE <- path.expand("~/data/longbench_results/dogcatcher")  # truth files in original dir
ARTDECO_BASE <- path.expand("~/data/longbench_results/artdeco")
POLYA_URL <- "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.polyAs.gff3.gz"
cells <- c("H146", "H1975", "H526")

# ── Load polyA sites ─────────────────────────────────────────────────────
cat("Loading GENCODE polyA sites...\n")
polya_tmp <- tempfile(fileext = ".gff3.gz")
download.file(POLYA_URL, polya_tmp, quiet = TRUE)
polya <- import(polya_tmp)
cat("  Loaded", length(polya), "polyA sites\n\n")

# ── Helper functions ─────────────────────────────────────────────────────
filter_truth_polya <- function(truth, polya) {
  if (nrow(truth) == 0) return(truth)
  dog_gr <- GRanges(
    seqnames = truth$chr,
    ranges = IRanges(
      start = ifelse(truth$strand == "+", truth$tes, truth$tes - truth$max_extension),
      end = ifelse(truth$strand == "+", truth$tes + truth$max_extension, truth$tes)
    ),
    strand = truth$strand
  )
  olaps <- suppressWarnings(overlapsAny(dog_gr, polya))
  truth[!olaps]
}

compute_metrics <- function(det_dt, truth_dt) {
  # det_dt and truth_dt are data.tables with columns: gid, length
  det_gids <- unique(det_dt$gid)
  truth_gids <- unique(truth_dt$gid)

  tp_gids <- intersect(det_gids, truth_gids)
  fp <- length(setdiff(det_gids, truth_gids))
  fn <- length(setdiff(truth_gids, det_gids))
  tp <- length(tp_gids)

  rec <- if (tp + fn > 0) tp / (tp + fn) else NA
  prec <- if (tp + fp > 0) tp / (tp + fp) else NA
  f1 <- if (!is.na(rec) && !is.na(prec) && (rec + prec) > 0) 2 * rec * prec / (rec + prec) else NA

  # Boundary F1: weight each TP by how close the called length is to truth p75
  boundary_f1 <- NA
  ratio_median <- NA
  ratio_p75 <- NA
  ratio_max <- NA
  if (tp > 0) {
    det_best <- det_dt[, .(det_length = max(length)), by = gid]
    truth_best <- truth_dt[, .(
      truth_med = median_extension[1],
      truth_max = max_extension[1],
      truth_p75 = if (!is.null(extensions_all)) {
        vals <- as.integer(strsplit(extensions_all[1], ",")[[1]])
        as.integer(quantile(vals, 0.75))
      } else max_extension[1]
    ), by = gid]
    merged <- merge(det_best[gid %in% tp_gids], truth_best[gid %in% tp_gids], by = "gid")

    if (nrow(merged) > 0) {
      # Boundary score based on p75 (best match from our analysis)
      merged[, boundary_score := pmax(0, 1 - abs(det_length - truth_p75) / truth_p75)]
      weighted_tp <- sum(merged$boundary_score)

      b_prec <- if (weighted_tp + fp > 0) weighted_tp / (weighted_tp + fp) else NA
      b_rec <- if (weighted_tp + fn > 0) weighted_tp / (weighted_tp + fn) else NA
      boundary_f1 <- if (!is.na(b_prec) && !is.na(b_rec) && (b_prec + b_rec) > 0) {
        2 * b_prec * b_rec / (b_prec + b_rec)
      } else NA

      ratio_median <- median(merged$det_length / merged$truth_med)
      ratio_p75 <- median(merged$det_length / merged$truth_p75)
      ratio_max <- median(merged$det_length / merged$truth_max)
    }
  }

  list(TP = tp, FP = fp, FN = fn, recall = rec, precision = prec,
       F1 = f1, boundary_F1 = boundary_f1,
       ratio_median = ratio_median, ratio_p75 = ratio_p75, ratio_max = ratio_max)
}

load_dogs <- function(csv_path, min_length = 4000, polya_gr = NULL) {
  d <- fread(csv_path)
  dogs <- d[type == "DOG" & length >= min_length]
  if (nrow(dogs) == 0) return(data.table(gid = character(0), length = numeric(0)))
  dogs[, gid := sub("[.][0-9]+$", "", gene_id)]
  if (!is.null(polya_gr) && nrow(dogs) > 0) {
    dog_gr <- GRanges(seqnames = dogs$chr, ranges = IRanges(start = dogs$start, end = dogs$end), strand = dogs$strand)
    olaps <- suppressWarnings(overlapsAny(dog_gr, polya_gr))
    dogs <- dogs[!olaps]
  }
  dogs[, .(gid, length)]
}

# ── Load truth: PacBio + ONT separately per cell line ────────────────────
cat("Loading long-read truth...\n")
truth_by_platform <- list()

for (cl in cells) {
  for (plat in c("pacbio", "ont")) {
    tdir <- file.path(TRUTH_BASE, "longread_truth", paste0(cl, "_", plat))
    tfiles <- list.files(tdir, pattern = "_truth_all.tsv.gz$", full.names = TRUE)
    if (length(tfiles) > 0) {
      tr <- fread(tfiles[1])
      tr[, `:=`(cell_line = cl, platform = plat, gid = sub("[.][0-9]+$", "", gene_id))]
      tr <- tr[n_reads_readthrough >= 2 & max_extension >= 4000]
      tr <- filter_truth_polya(tr, polya)
      truth_by_platform[[paste0(cl, "_", plat)]] <- tr
      cat("  ", cl, plat, ":", nrow(tr), "DoGs (polyA filtered)\n")
    }
  }
}

# Build per-cell-line truth sets (as data.tables with gid + median_extension)
cat("\nPer cell line truth:\n")
truth_sets <- list()
for (cl in cells) {
  pb <- truth_by_platform[[paste0(cl, "_pacbio")]]
  ont <- truth_by_platform[[paste0(cl, "_ont")]]

  empty_truth <- data.table(gid = character(0), max_extension = numeric(0), median_extension = numeric(0), extensions_all = character(0))
  pb_dt <- if (!is.null(pb)) pb[, .(gid, max_extension, median_extension, extensions_all)] else empty_truth
  ont_dt <- if (!is.null(ont)) ont[, .(gid, max_extension, median_extension, extensions_all)] else empty_truth

  consensus_gids <- intersect(pb_dt$gid, ont_dt$gid)
  # For consensus, use PacBio lengths (higher quality)
  consensus_dt <- pb_dt[gid %in% consensus_gids]

  truth_sets[[cl]] <- list(
    pacbio = pb_dt,
    ont = ont_dt,
    consensus = consensus_dt
  )

  cat(sprintf("  %s: PacBio=%d, ONT=%d, Consensus=%d DoGs\n",
      cl, nrow(pb_dt), nrow(ont_dt), nrow(consensus_dt)))
}

# ══════════════════════════════════════════════════════════════════════════
# BENCHMARK FUNCTION — runs against all 3 truth sets
# ══════════════════════════════════════════════════════════════════════════
run_benchmark <- function(method_name, det_dts_by_cell) {
  rows <- list()
  for (cl in cells) {
    det_dt <- det_dts_by_cell[[cl]]
    if (is.null(det_dt) || nrow(det_dt) == 0) {
      det_dt <- data.table(gid = character(0), length = numeric(0))
    }

    for (truth_type in c("pacbio", "ont", "consensus")) {
      truth_dt <- truth_sets[[cl]][[truth_type]]
      m <- compute_metrics(det_dt, truth_dt)
      rows[[length(rows) + 1]] <- data.table(
        method = method_name, cell_line = cl, truth = truth_type,
        n_dogs = length(unique(det_dt$gid)), n_truth = nrow(truth_dt),
        TP = m$TP, FP = m$FP, FN = m$FN,
        recall = round(m$recall, 3), precision = round(m$precision, 3), F1 = round(m$F1, 3),
        boundary_F1 = round(m$boundary_F1, 3),
        ratio_median = round(m$ratio_median, 2), ratio_p75 = round(m$ratio_p75, 2), ratio_max = round(m$ratio_max, 2)
      )
    }
  }
  rbindlist(rows)
}

# ══════════════════════════════════════════════════════════════════════════
all_results <- list()

# ── Bulk Illumina detectors ──────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════════════════\n")
cat("BULK ILLUMINA DETECTORS\n")
cat("════════════════════════════════════════════════════════════════\n\n")

detectors <- c("sliding_window", "changepoint", "hmm", "segmented", "bayesian_changepoint")
for (det in detectors) {
  det_dts <- list()
  for (cl in cells) {
    det_dir <- file.path(BASE, "bulk", paste0(cl, "_", det))
    csvs <- list.files(det_dir, pattern = "_results.csv$", full.names = TRUE)
    if (length(csvs) > 0) det_dts[[cl]] <- load_dogs(csvs[1], polya_gr = polya)
    else det_dts[[cl]] <- data.table(gid = character(0), length = numeric(0))
  }
  all_results[[paste0("bulk_", det)]] <- run_benchmark(paste0("bulk_", det), det_dts)
}

# ── ARTDeco ──────────────────────────────────────────────────────────────
cat("ARTDeco\n")
art_dts <- list()
for (cl in cells) {
  beds <- list.files(file.path(ARTDECO_BASE, cl, "dogs"), pattern = "Illumina.*bed$", full.names = TRUE)
  if (length(beds) > 0) {
    bed <- fread(beds[1], header = FALSE, col.names = c("chr", "start", "end", "gene_id", "score", "strand"))
    bed[, gid := sub("[.][0-9]+$", "", gene_id)]
    bed[, length := end - start]
    if (nrow(bed) > 0) {
      art_gr <- GRanges(seqnames = bed$chr, ranges = IRanges(start = bed$start, end = bed$end), strand = bed$strand)
      olaps <- suppressWarnings(overlapsAny(art_gr, polya))
      bed <- bed[!olaps]
    }
    art_dts[[cl]] <- bed[, .(gid, length)]
  } else {
    art_dts[[cl]] <- data.table(gid = character(0), length = numeric(0))
  }
}
all_results[["ARTDeco_bulk"]] <- run_benchmark("ARTDeco_bulk", art_dts)

# ── snRNA / scRNA pseudobulk ────────────────────────────────────────────
cat("snRNA + scRNA pseudobulk\n")
for (assay in c("snRNA", "scRNA")) {
  det_dts <- list()
  for (cl in cells) {
    assay_dir <- file.path(BASE, assay, cl)
    csvs <- list.files(assay_dir, pattern = "_results.csv$", full.names = TRUE)
    if (length(csvs) > 0) det_dts[[cl]] <- load_dogs(csvs[1], polya_gr = polya)
    else det_dts[[cl]] <- data.table(gid = character(0), length = numeric(0))
  }
  label <- paste0("bayesian_cp_", assay, "_pseudobulk")
  all_results[[label]] <- run_benchmark(label, det_dts)
}

# ══════════════════════════════════════════════════════════════════════════
# RESULTS
# ══════════════════════════════════════════════════════════════════════════
dt <- rbindlist(all_results)

# Average across cell lines, show per truth type
avg <- dt[, .(
  n_dogs = round(mean(n_dogs)),
  n_truth = round(mean(n_truth)),
  recall = round(mean(recall, na.rm = TRUE), 3),
  precision = round(mean(precision, na.rm = TRUE), 3),
  F1 = round(mean(F1, na.rm = TRUE), 3),
  boundary_F1 = round(mean(boundary_F1, na.rm = TRUE), 3),
  ratio_median = round(mean(ratio_median, na.rm = TRUE), 2),
  ratio_p75 = round(mean(ratio_p75, na.rm = TRUE), 2),
  ratio_max = round(mean(ratio_max, na.rm = TRUE), 2)
), by = .(method, truth)][order(truth, -F1)]

for (tt in c("pacbio", "ont", "consensus")) {
  cat("\n════════════════════════════════════════════════════════════════\n")
  cat("vs", toupper(tt), "truth (polyA filtered, averaged across cell lines)\n")
  cat("════════════════════════════════════════════════════════════════\n\n")
  print(avg[truth == tt, .(method, n_dogs, recall, precision, F1, boundary_F1, ratio_median, ratio_p75, ratio_max)])
}

# Save
fwrite(dt, "~/data/longbench_results/benchmark_all_per_cellline.tsv", sep = "\t")
fwrite(avg, "~/data/longbench_results/benchmark_averaged.tsv", sep = "\t")
cat("\nSaved to ~/data/longbench_results/\n")
