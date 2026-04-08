#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER — LONG-READ GROUND TRUTH LABELER
#
# Takes long-read alignments (PacBio IsoSeq / ONT) and produces per-window
# ground truth labels for benchmarking short-read DoG detection algorithms.
#
# A long read that maps past an annotated TES is UNAMBIGUOUS readthrough.
# This script:
#   1. Identifies long reads extending past gene 3' ends (= true DoGs)
#   2. Measures the true readthrough length per gene
#   3. Labels each downstream window as DoG (TRUE) or not (FALSE)
#   4. Outputs in the same window format as --export_windows from dogcatcher.R
#      so that short-read predictions can be directly compared
#
# Designed for:
#   - SG-NEx: matched PacBio IsoSeq + ONT + Illumina from same RNA extractions
#   - LongBench: matched long-read + short-read sc/bulk from lung cancer lines
#   - PacBio Kinnex scRNA: single-cell long reads (pseudo-bulk by cell type)
#
# Usage:
#   Rscript dogcatcher_longread_truth.R \
#     --bam longread_aligned.bam \
#     --gtf annotation.gtf \
#     --output_dir truth_labels/ \
#     --sample_name HepG2_PacBio \
#     --window_size 100 \
#     --min_extension 200 \
#     --min_reads 2
#
# Output:
#   {sample}_truth_dogs.tsv.gz     — per-gene DoG truth (gene, length, n_reads, ...)
#   {sample}_truth_windows.tsv.gz  — per-window labels matching dogcatcher profile format
#   {sample}_truth_dogs.bed        — BED for IGV visualization
#
# Dependencies: GenomicRanges, GenomicAlignments, Rsamtools, rtracklayer, data.table
# ══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicAlignments)
  library(Rsamtools)
  library(rtracklayer)
  library(data.table)
  library(optparse)
  library(parallel)
})

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════
option_list <- list(
  make_option(c("-b", "--bam"), type = "character", default = NULL,
              help = "Long-read BAM file (PacBio IsoSeq or ONT, aligned with minimap2)"),
  make_option(c("-g", "--gtf"), type = "character", default = NULL,
              help = "Gene annotation GTF file (same as used for dogcatcher.R)"),
  make_option(c("-o", "--output_dir"), type = "character", default = "truth_labels",
              help = "Output directory [default: truth_labels]"),
  make_option(c("-s", "--sample_name"), type = "character", default = NULL,
              help = "Sample name for output files"),
  make_option(c("-t", "--threads"), type = "integer", default = 4,
              help = "Number of threads [default: 4]"),
  make_option(c("-w", "--window_size"), type = "integer", default = 100,
              help = "Window size in bp — MUST match dogcatcher.R setting [default: 100]"),
  make_option(c("--min_extension"), type = "integer", default = 200,
              help = "Minimum extension past TES to call a read as readthrough [default: 200]"),
  make_option(c("--min_reads"), type = "integer", default = 2,
              help = "Minimum reads extending past TES to call a gene as DoG [default: 2]"),
  make_option(c("--max_intergenic"), type = "integer", default = 100000,
              help = "Maximum downstream distance to label [default: 100000]"),
  make_option(c("--platform"), type = "character", default = "auto",
              help = "Sequencing platform: pacbio, ont, auto [default: auto]")
)

# ══════════════════════════════════════════════════════════════════════════════
# LOAD AND PREPARE GENE ANNOTATION
# ══════════════════════════════════════════════════════════════════════════════
load_genes <- function(gtf_file) {
  #' Load gene annotations and extract 3' boundaries per strand
  #' Reuses the same flattening logic as dogcatcher.R

  cat("Loading gene annotations...\n")
  gtf <- rtracklayer::import(gtf_file)

  # Keep only gene-level entries
  genes <- gtf[gtf$type == "gene"]

  # Filter standard chromosomes
  std_chr <- paste0("chr", c(1:22, "X", "Y"))
  if (!any(grepl("^chr", seqnames(genes)))) {
    std_chr <- c(1:22, "X", "Y")
  }
  genes <- genes[as.character(seqnames(genes)) %in% std_chr]

  cat("  Loaded", length(genes), "genes on standard chromosomes\n")
  return(genes)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIND READS EXTENDING PAST GENE 3' ENDS
# ══════════════════════════════════════════════════════════════════════════════
find_readthrough_reads <- function(bam_file, genes, min_extension = 200,
                                    platform = "auto") {
  #' For each gene, find long reads that extend past the annotated TES
  #'
  #' A read is "readthrough" if:
  #'   - It overlaps the gene body (at least partially)
  #'   - Its alignment extends >= min_extension bp past the gene's 3' end
  #'   - It is on the same strand as the gene
  #'
  #' @param bam_file Path to long-read BAM
  #' @param genes GRanges of genes
  #' @param min_extension Minimum bp past TES
  #' @param platform "pacbio", "ont", or "auto"
  #' @return data.table with gene-level readthrough summary

  cat("Scanning long-read alignments for readthrough...\n")

  # Read all alignments
  param <- ScanBamParam(
    flag = scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE),
    what = c("qname", "mapq")
  )
  ga <- readGAlignments(bam_file, param = param, use.names = TRUE)
  cat("  Loaded", length(ga), "primary alignments\n")

  # Filter by mapping quality
  if (length(ga) == 0) {
    cat("  No alignments found in BAM\n")
    return(list(summary = data.table(), reads = list()))
  }

  if (platform == "auto") {
    # Detect platform from read length distribution
    rl <- qwidth(ga)
    median_rl <- median(rl, na.rm = TRUE)
    platform <- if (!is.na(median_rl) && median_rl > 5000) "pacbio" else "ont"
    cat("  Auto-detected platform:", platform, "(median read length:", median_rl, "bp)\n")
  }

  mapq_threshold <- if (platform == "pacbio") 20 else 5
  ga <- ga[mcols(ga)$mapq >= mapq_threshold]
  cat("  After MAPQ >=", mapq_threshold, "filter:", length(ga), "alignments\n")

  # ── Vectorized overlap: one findOverlaps call for all genes ──────────────
  n_genes <- length(genes)
  cat("  Checking", n_genes, "genes for readthrough reads (vectorized)...\n")

  # Pre-extract vectors for speed
  ga_strand <- as.character(strand(ga))
  ga_start <- start(ga)
  ga_end <- end(ga)
  gene_strand_vec <- as.character(strand(genes))
  gene_start_vec <- start(genes)
  gene_end_vec <- end(genes)
  gene_name_vec <- if (!is.null(genes$gene_name)) genes$gene_name else genes$gene_id
  gene_id_vec <- genes$gene_id

  # Single bulk overlap query — replaces 62K subsetByOverlaps calls
  cat("  Computing gene-read overlaps...\n")
  olaps <- findOverlaps(genes, ga)
  gene_hits <- queryHits(olaps)
  read_hits <- subjectHits(olaps)

  # Filter to same-strand overlaps
  same_strand <- gene_strand_vec[gene_hits] == ga_strand[read_hits]
  gene_hits <- gene_hits[same_strand]
  read_hits <- read_hits[same_strand]

  cat("  Found", length(gene_hits), "same-strand gene-read overlaps\n")

  # ── 5' origin check: read must originate from within the gene body ────
  # For + strand: read's 5' end = ga_start, must be within [gene_start, gene_end]
  # For - strand: read's 5' end = ga_end, must be within [gene_start, gene_end]
  read_5prime <- ifelse(ga_strand[read_hits] == "+",
                         ga_start[read_hits],
                         ga_end[read_hits])
  origin_in_gene <- read_5prime >= gene_start_vec[gene_hits] &
                    read_5prime <= gene_end_vec[gene_hits]

  n_before <- length(gene_hits)
  gene_hits <- gene_hits[origin_in_gene]
  read_hits <- read_hits[origin_in_gene]
  cat("  After 5' origin filter:", length(gene_hits), "overlaps",
      "(removed", n_before - length(gene_hits), "reads not originating from gene)\n")

  # Compute TES per gene
  tes_vec <- ifelse(gene_strand_vec == "+", gene_end_vec, gene_start_vec)

  # Compute extensions vectorized
  extensions <- ifelse(
    gene_strand_vec[gene_hits] == "+",
    ga_end[read_hits] - tes_vec[gene_hits],
    tes_vec[gene_hits] - ga_start[read_hits]
  )

  # Filter to readthrough reads (extension >= min_extension)
  rt_mask <- extensions >= min_extension
  rt_gene_hits <- gene_hits[rt_mask]
  rt_read_hits <- read_hits[rt_mask]
  rt_extensions <- extensions[rt_mask]

  cat("  Found", length(rt_extensions), "readthrough read-gene pairs\n")

  # Also need total reads per gene (for rt_fraction)
  total_per_gene <- tabulate(gene_hits, nbins = n_genes)

  # Split by gene and build results
  if (length(rt_gene_hits) > 0) {
    # Use data.table for fast group-by
    rt_dt <- data.table(
      gene_idx = rt_gene_hits,
      read_idx = rt_read_hits,
      extension = rt_extensions
    )

    # Compute read endpoints for window labeling
    rt_dt[, endpoint := ifelse(
      gene_strand_vec[gene_idx] == "+",
      ga_end[read_idx],
      ga_start[read_idx]
    )]

    # Summarize per gene
    gene_summary <- rt_dt[, .(
      n_reads_readthrough = .N,
      max_extension = max(extension),
      median_extension = as.integer(median(extension)),
      mean_extension = round(mean(extension), 1),
      extensions_all = paste(sort(extension), collapse = ",")
    ), by = gene_idx]

    gene_summary[, `:=`(
      gene_id = gene_id_vec[gene_idx],
      gene_name = gene_name_vec[gene_idx],
      chr = as.character(seqnames(genes))[gene_idx],
      strand = gene_strand_vec[gene_idx],
      tes = tes_vec[gene_idx],
      gene_start = gene_start_vec[gene_idx],
      gene_end = gene_end_vec[gene_idx],
      n_reads_total = total_per_gene[gene_idx],
      rt_fraction = .N / total_per_gene[gene_idx]
    ), by = gene_idx]

    # Fix rt_fraction (was computed wrong in the chain)
    gene_summary[, rt_fraction := n_reads_readthrough / n_reads_total]

    results_dt <- gene_summary[, .(gene_id, gene_name, chr, strand, tes,
                                    gene_start, gene_end, n_reads_total,
                                    n_reads_readthrough, rt_fraction,
                                    max_extension, median_extension,
                                    mean_extension, extensions_all)]

    # Build rt_reads_list for window labeling
    rt_reads_list <- list()
    for (gi in unique(rt_dt$gene_idx)) {
      gname <- gene_name_vec[gi]
      sub <- rt_dt[gene_idx == gi]
      rt_reads_list[[gname]] <- list(
        tes = tes_vec[gi],
        strand = gene_strand_vec[gi],
        chr = as.character(seqnames(genes))[gi],
        endpoints = sub$endpoint,
        gene_id = gene_id_vec[gi],
        gene_name = gname
      )
    }
  } else {
    results_dt <- data.table()
    rt_reads_list <- list()
  }

  cat("  Found", nrow(results_dt), "genes with readthrough reads\n")
  if (nrow(results_dt) > 0) {
    cat("  Median extension:", median(results_dt$median_extension), "bp\n")
    cat("  Max extension:", max(results_dt$max_extension), "bp\n")
  }

  return(list(summary = results_dt, reads = rt_reads_list))
}

# ══════════════════════════════════════════════════════════════════════════════
# GENERATE PER-WINDOW TRUTH LABELS
# ══════════════════════════════════════════════════════════════════════════════
label_windows <- function(rt_data, genes, window_size = 100,
                           min_reads = 2, max_intergenic = 100000) {
  #' Convert readthrough read data into per-window truth labels
  #'
  #' For each gene, creates the same window grid as extract_coverage_profile()
  #' in dogcatcher.R. Labels each window based on how many long reads cover it.
  #'
  #' Output columns match dogcatcher --export_windows format + truth labels:
  #'   gene_id, gene_name, chr, strand, type, boundary, direction,
  #'   window_idx, start_pos, end_pos,
  #'   is_dog (TRUE/FALSE), n_reads_covering, frac_reads_covering
  #'
  #' @param rt_data Output from find_readthrough_reads()
  #' @param genes GRanges of all genes
  #' @param window_size Must match dogcatcher.R window_size
  #' @param min_reads Minimum reads to label a window as DoG
  #' @param max_intergenic Maximum distance to label
  #' @return data.table of per-window labels

  cat("Generating per-window truth labels...\n")

  summary_dt <- rt_data$summary
  reads_list <- rt_data$reads

  if (nrow(summary_dt) == 0) {
    cat("  No readthrough genes — returning empty labels\n")
    return(data.table())
  }

  # For genes WITH readthrough: label based on read coverage
  # For genes WITHOUT readthrough: label all windows as FALSE (negative examples)

  all_windows <- list()

  # Process genes WITH readthrough
  for (gname in names(reads_list)) {
    rd <- reads_list[[gname]]
    tes <- rd$tes
    gene_strand <- rd$strand
    gene_chr <- rd$chr
    n_rt_reads <- length(rd$endpoints)

    # Filter by min_reads
    is_dog_gene <- n_rt_reads >= min_reads

    # Determine direction based on strand
    if (gene_strand == "+") {
      direction <- "downstream"
    } else {
      direction <- "upstream"
    }

    # Create window grid (same as extract_coverage_profile)
    n_windows <- floor(max_intergenic / window_size)

    for (w in seq_len(n_windows)) {
      if (direction == "downstream") {
        w_start <- tes + (w - 1) * window_size
        w_end <- tes + w * window_size
      } else {
        w_end <- tes - (w - 1) * window_size
        w_start <- tes - w * window_size
      }

      # Count how many readthrough reads cover this window
      if (gene_strand == "+") {
        # Read extends from somewhere in gene to endpoint
        # Window is covered if endpoint >= w_end
        n_covering <- sum(rd$endpoints >= w_end)
      } else {
        # Read extends from endpoint to somewhere in gene
        # Window is covered if endpoint <= w_start
        n_covering <- sum(rd$endpoints <= w_start)
      }

      frac_covering <- n_covering / n_rt_reads

      all_windows[[length(all_windows) + 1]] <- list(
        gene_id = rd$gene_id,
        gene_name = rd$gene_name,
        chr = gene_chr,
        strand = gene_strand,
        type = "DOG",
        boundary = tes,
        direction = direction,
        window_idx = w,
        start_pos = w_start,
        end_pos = w_end,
        is_dog = is_dog_gene && (n_covering >= min_reads),
        n_reads_covering = n_covering,
        frac_reads_covering = round(frac_covering, 4),
        n_reads_total_rt = n_rt_reads
      )
    }
  }

  # Also generate negative examples: genes with NO readthrough
  all_gene_names <- if (!is.null(genes$gene_name)) genes$gene_name else genes$gene_id
  negative_genes <- setdiff(all_gene_names, names(reads_list))

  # Sample a manageable number of negatives (match positives ~1:1 for balanced training)
  n_neg <- min(length(negative_genes), nrow(summary_dt) * 2)
  if (n_neg > 0) {
    set.seed(42)
    neg_sample <- sample(negative_genes, n_neg)

    for (gname in neg_sample) {
      gene <- genes[genes$gene_name == gname | genes$gene_id == gname]
      if (length(gene) == 0) next
      gene <- gene[1]  # Take first if duplicates

      gene_strand <- as.character(strand(gene))
      gene_chr <- as.character(seqnames(gene))

      if (gene_strand == "+") {
        tes <- end(gene)
        direction <- "downstream"
      } else {
        tes <- start(gene)
        direction <- "upstream"
      }

      # Only generate a few windows for negatives (they're all FALSE)
      n_neg_windows <- min(20, floor(max_intergenic / window_size))

      for (w in seq_len(n_neg_windows)) {
        if (direction == "downstream") {
          w_start <- tes + (w - 1) * window_size
          w_end <- tes + w * window_size
        } else {
          w_end <- tes - (w - 1) * window_size
          w_start <- tes - w * window_size
        }

        all_windows[[length(all_windows) + 1]] <- list(
          gene_id = gene$gene_id,
          gene_name = gname,
          chr = gene_chr,
          strand = gene_strand,
          type = "DOG",
          boundary = tes,
          direction = direction,
          window_idx = w,
          start_pos = w_start,
          end_pos = w_end,
          is_dog = FALSE,
          n_reads_covering = 0L,
          frac_reads_covering = 0,
          n_reads_total_rt = 0L
        )
      }
    }
  }

  windows_dt <- rbindlist(all_windows)
  n_pos <- sum(windows_dt$is_dog)
  n_neg_w <- sum(!windows_dt$is_dog)
  cat("  Generated", nrow(windows_dt), "window labels (",
      n_pos, "positive,", n_neg_w, "negative)\n")

  return(windows_dt)
}

# ══════════════════════════════════════════════════════════════════════════════
# SAVE OUTPUTS
# ══════════════════════════════════════════════════════════════════════════════
save_truth_outputs <- function(rt_summary, window_labels, output_dir, sample_name) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Gene-level truth
  if (nrow(rt_summary) > 0) {
    truth_file <- file.path(output_dir, paste0(sample_name, "_truth_dogs.tsv.gz"))
    fwrite(rt_summary, truth_file, sep = "\t", quote = FALSE, compress = "gzip")
    cat("  Saved:", truth_file, "\n")

    # BED file for IGV
    bed_dt <- rt_summary[, .(
      chr, start = ifelse(strand == "+", tes, tes - max_extension),
      end = ifelse(strand == "+", tes + max_extension, tes),
      name = paste0("DoG_", gene_name, " (", n_reads_readthrough, " reads, ",
                     max_extension, "bp)"),
      score = pmin(n_reads_readthrough * 100, 1000),
      strand
    )]
    bed_file <- file.path(output_dir, paste0(sample_name, "_truth_dogs.bed"))
    cat("track name=\"", sample_name, " DoG Truth\" ",
        "description=\"Long-read validated DoGs\" ",
        "color=0,128,0\n", sep = "", file = bed_file)
    fwrite(bed_dt, bed_file, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
    cat("  Saved:", bed_file, "\n")
  }

  # Window-level truth labels
  if (nrow(window_labels) > 0) {
    windows_file <- file.path(output_dir, paste0(sample_name, "_truth_windows.tsv.gz"))
    fwrite(window_labels, windows_file, sep = "\t", quote = FALSE, compress = "gzip")
    cat("  Saved:", windows_file, "\n")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════
run_longread_truth <- function(bam_file, gtf_file, output_dir, sample_name,
                                threads = 4, window_size = 100,
                                min_extension = 200, min_reads = 2,
                                max_intergenic = 100000, platform = "auto") {

  start_time <- Sys.time()

  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("DOGCATCHER — LONG-READ GROUND TRUTH LABELER\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("Sample:        ", sample_name, "\n")
  cat("BAM:           ", bam_file, "\n")
  cat("GTF:           ", gtf_file, "\n")
  cat("Platform:      ", platform, "\n")
  cat("Window size:   ", window_size, "bp\n")
  cat("Min extension: ", min_extension, "bp\n")
  cat("Min reads:     ", min_reads, "\n")
  cat("────────────────────────────────────────────────────────────────────────────\n\n")

  # Load genes
  genes <- load_genes(gtf_file)

  # Find readthrough reads
  rt_data <- find_readthrough_reads(bam_file, genes,
                                     min_extension = min_extension,
                                     platform = platform)

  # Generate window labels
  window_labels <- label_windows(rt_data, genes,
                                  window_size = window_size,
                                  min_reads = min_reads,
                                  max_intergenic = max_intergenic)

  # Save
  cat("\nSaving outputs...\n")
  save_truth_outputs(rt_data$summary, window_labels, output_dir, sample_name)

  elapsed <- difftime(Sys.time(), start_time, units = "secs")
  cat("\n════════════════════════════════════════════════════════════════════════════\n")
  cat("COMPLETE — ", round(elapsed, 1), "seconds\n")
  cat("  DoG genes found:", nrow(rt_data$summary), "\n")
  cat("  Window labels:", nrow(window_labels), "\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")

  return(list(summary = rt_data$summary, windows = window_labels))
}

# ══════════════════════════════════════════════════════════════════════════════
# CLI EXECUTION
# ══════════════════════════════════════════════════════════════════════════════
if (!interactive()) {
  opt <- parse_args(OptionParser(option_list = option_list))

  if (is.null(opt$bam)) stop("--bam is required")
  if (is.null(opt$gtf)) stop("--gtf is required")
  if (is.null(opt$sample_name)) {
    opt$sample_name <- tools::file_path_sans_ext(basename(opt$bam))
  }

  run_longread_truth(
    bam_file = opt$bam,
    gtf_file = opt$gtf,
    output_dir = opt$output_dir,
    sample_name = opt$sample_name,
    threads = opt$threads,
    window_size = opt$window_size,
    min_extension = opt$min_extension,
    min_reads = opt$min_reads,
    max_intergenic = opt$max_intergenic,
    platform = opt$platform
  )
}
