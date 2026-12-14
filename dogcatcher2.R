#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER R
# 
# Detection of Downstream-Of-Gene (DoG) Transcription
# R rewrite using GenomicRanges for clean, efficient genomic operations
#
# Detects:
#   - DoGs:  3' readthrough (sense strand, downstream of gene)
#   - PoGs:  5' readthrough (sense strand, upstream of gene)  
#   - ADoGs: Antisense 3' readthrough
#   - APoGs: Antisense 5' readthrough
#
# Key Features:
#   - Direct BAM input (no BedGraph conversion needed)
#   - Integrated GTF flattening (removes nested genes automatically)
#   - BAM/GTF chromosome naming validation
#   - GenomicRanges-based overlap operations (fast!)
#   - Local vs Global DoG classification
#   - Parallel processing per chromosome
#   - Colored BED output for IGV visualization
#
# Output Files:
#   sample_dogs.bed    - DoGs colored by type (blue=local, red=global)
#   sample_pogs.bed    - PoGs (green)
#   sample_adogs.bed   - Antisense DoGs (orange)
#   sample_apogs.bed   - Antisense PoGs (purple)
#   sample_results.csv - All data combined for downstream analysis
#
# Usage:
#   Rscript dogcatcher.R \
#     --bam sample.bam \
#     --gtf annotation.gtf \
#     --output_dir dogcatcher_out \
#     --sample_name sample1
#
# Dependencies (Bioconductor):
#   GenomicRanges, GenomicAlignments, Rsamtools, rtracklayer
#
# Dependencies (CRAN):
#   parallel, optparse, data.table
#
# Author: Dogcatcher R v1.1 (strand-aware fix)
# ══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicAlignments)
  library(Rsamtools)
  library(rtracklayer)
  library(parallel)
  library(optparse)
  library(data.table)
})
# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════
option_list <- list(
  make_option(c("--bigwig_plus"), type = "character", default = NULL,
              help = "BigWig file for plus strand coverage (alternative to BAM input)"),
  make_option(c("--bigwig_minus"), type = "character", default = NULL,
              help = "BigWig file for minus strand coverage (alternative to BAM input)"),
  make_option(c("-b", "--bam"), type = "character", default = NULL,
              help = "Input BAM file (coordinate-sorted, indexed)"),
  make_option(c("-g", "--gtf"), type = "character", default = NULL,
              help = "Gene annotation GTF file"),
  make_option(c("-o", "--output_dir"), type = "character", default = "dogcatcher_out",
              help = "Output directory [default: dogcatcher_out]"),
  make_option(c("-s", "--sample_name"), type = "character", default = NULL,
              help = "Sample name for output files"),
  make_option(c("-t", "--threads"), type = "integer", default = 4,
              help = "Number of threads [default: 4]"),
  make_option(c("-w", "--window_size"), type = "integer", default = 100,
              help = "Sliding window size in bp [default: 100]"),
  make_option(c("-c", "--coverage_pct"), type = "numeric", default = 0.10,
              help = "Coverage threshold as fraction of gene body exon reference [default: 0.10]"),
  make_option(c("--min_exon_cov"), type = "numeric", default = 3.0,
              help = "Minimum coverage at 3'/5' exon reference to run detection [default: 3.0]"),
  make_option(c("--min_dog_length"), type = "integer", default = 4000,
              help = "Minimum DoG length to report [default: 4000]"),
  make_option(c("--max_intergenic"), type = "integer", default = 100000,
              help = "Maximum intergenic distance to check [default: 100000]"),
  make_option(c("--no_normalize"), action = "store_true", default = FALSE,
              help = "Skip gene body normalization (use raw coverage for detection) [default: FALSE]"),
  make_option(c("--export_windows"), action = "store_true", default = FALSE,
              help = "Export per-window coverage profiles for each gene (enables ML/alternative algorithms)"),
  make_option(c("--detector"), type = "character", default = "bayesian_changepoint",
              help = "Detection algorithm: sliding_window, changepoint, hmm, segmented, bayesian_changepoint [default: bayesian_changepoint]"),
  make_option(c("--mode"), type = "character", default = "shortread",
              help = "Run mode: shortread (coverage-based detection) or longread (read endpoint truth) [default: shortread]"),
  make_option(c("--platform"), type = "character", default = "auto",
              help = "Long-read platform: pacbio, ont, auto [default: auto]"),
  make_option(c("--min_reads"), type = "integer", default = 2,
              help = "Long-read mode: minimum readthrough reads per gene [default: 2]"),
  make_option(c("--min_extension"), type = "integer", default = 200,
              help = "Long-read mode: minimum extension past TES to count a read [default: 200]")
)
# ══════════════════════════════════════════════════════════════════════════════
# FLATTEN GTF - Remove nested genes
# ══════════════════════════════════════════════════════════════════════════════
flatten_gtf <- function(gtf_file) {
  #' Remove nested genes from GTF annotation
  #'
  #' Nested genes (completely inside another gene on same strand) cause
  #' problems for DoG detection. This function removes them.
  #'
  #' Also handles:
  #' - Removing non-standard chromosomes (patches, scaffolds)
  #' - Collapsing multiple transcript entries to gene-level
  #' - Filtering RefSeq predicted transcripts (XR_/XM_)
  #'
  #' @param gtf_file Path to GTF file
  #' @return List with plus and minus strand GRanges
  
  cat("Flattening GTF annotation...\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 1: Import GTF (single load — extract genes and exons from one import)
  # ────────────────────────────────────────────────────────────────────────────

  cat("  Loading full GTF (single pass)...\n")
  all_features <- import(gtf_file)

  # Extract genes
  genes <- all_features[all_features$type == "gene"]

  # If no gene features, try to collapse from exons/transcripts
  if (length(genes) == 0) {
    cat("  No 'gene' features found, attempting to derive from transcripts...\n")
    if ("gene_id" %in% names(mcols(all_features))) {
      genes <- reduce(split(all_features, all_features$gene_id))
      genes <- unlist(genes)
      genes$gene_id <- names(genes)
      names(genes) <- NULL
    }
  }

  # Extract exons (kept for exon reference building in step 8)
  all_exons <- all_features[all_features$type == "exon"]
  rm(all_features)  # free memory
  
  cat("  Total genes:", length(genes), "\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 2: Filter chromosomes
  # ────────────────────────────────────────────────────────────────────────────
  
  # Keep only standard chromosomes (remove patches, scaffolds, etc.)
  all_seqs <- as.character(seqnames(genes))
  
  # Standard chromosomes (with or without 'chr' prefix)
  standard_chr <- c(
    paste0("chr", c(1:22, "X", "Y", "M")),
    as.character(c(1:22, "X", "Y", "MT"))
  )
  
  genes <- genes[all_seqs %in% standard_chr]
  cat("  After chromosome filter:", length(genes), "\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 3: Filter RefSeq predicted transcripts
  # ────────────────────────────────────────────────────────────────────────────
  
  if ("gene_id" %in% names(mcols(genes))) {
    predicted <- grepl("^XR_|^XM_", genes$gene_id)
    if (sum(predicted) > 0) {
      cat("  Removing", sum(predicted), "RefSeq predicted transcripts (XR_/XM_)\n")
      genes <- genes[!predicted]
    }
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 4: Ensure gene_name exists
  # ────────────────────────────────────────────────────────────────────────────
  
  if (!"gene_name" %in% names(mcols(genes))) {
    if ("gene_id" %in% names(mcols(genes))) {
      genes$gene_name <- genes$gene_id
    } else {
      genes$gene_name <- paste0("gene_", seq_along(genes))
      genes$gene_id <- genes$gene_name
    }
  }
  
  # Fill NA gene_names with gene_id
  na_names <- is.na(genes$gene_name)
  if (sum(na_names) > 0) {
    genes$gene_name[na_names] <- genes$gene_id[na_names]
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 5: Split by strand
  # ────────────────────────────────────────────────────────────────────────────
  
  genes_plus <- genes[strand(genes) == "+"]
  genes_minus <- genes[strand(genes) == "-"]
  
  cat("  + strand:", length(genes_plus), "genes\n")
  cat("  - strand:", length(genes_minus), "genes\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 6: Find and remove nested genes (FAST version using GenomicRanges)
  # ────────────────────────────────────────────────────────────────────────────
  
  find_nested_fast <- function(gr) {
    #' Find genes completely inside other genes using findOverlaps
    #' Much faster than O(n^2) loop
    
    if (length(gr) < 2) return(logical(length(gr)))
    
    # Find all overlapping pairs
    hits <- findOverlaps(gr, gr, type = "within")
    
    # "within" means query is completely within subject
    # Remove self-hits
    hits <- hits[queryHits(hits) != subjectHits(hits)]
    
    # queryHits are the nested genes (completely inside subjectHits)
    nested_idx <- unique(queryHits(hits))
    
    nested <- logical(length(gr))
    nested[nested_idx] <- TRUE
    
    return(nested)
  }
  
  cat("  Finding nested genes...\n")
  
  nested_plus <- find_nested_fast(genes_plus)
  genes_plus_clean <- genes_plus[!nested_plus]
  
  nested_minus <- find_nested_fast(genes_minus)
  genes_minus_clean <- genes_minus[!nested_minus]
  
  total_nested <- sum(nested_plus) + sum(nested_minus)
  cat("  Removed", total_nested, "nested genes\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 7: Sort by position
  # ────────────────────────────────────────────────────────────────────────────
  
  genes_plus_clean <- sort(genes_plus_clean)
  genes_minus_clean <- sort(genes_minus_clean)
  
  cat("  Final: + strand =", length(genes_plus_clean), 
      ", - strand =", length(genes_minus_clean), "\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Step 8: Extract exon coordinates for 3' reference (last exons ≥500bp)
  # ────────────────────────────────────────────────────────────────────────────

  cat("  Building 3' and 5' exon reference lookups...\n")

  # Use exons extracted in step 1 (single GTF load)
  exons <- all_exons[as.character(seqnames(all_exons)) %in% standard_chr]
  rm(all_exons)  # free memory

  all_gene_ids <- c(genes_plus_clean$gene_id, genes_minus_clean$gene_id)
  if ("gene_id" %in% names(mcols(exons))) {
    exons <- exons[exons$gene_id %in% all_gene_ids]
  }

  # Helper: accumulate exons from one end until ≥500bp total
  accumulate_exons <- function(g_exons, min_bp = 500L) {
    total_bp <- 0L
    ref_exons <- list()
    for (j in seq_len(nrow(g_exons))) {
      ref_exons[[j]] <- g_exons[j]
      total_bp <- total_bp + g_exons$width[j]
      if (total_bp >= min_bp) break
    }
    rbindlist(ref_exons)
  }

  exon_ref_3prime <- list()  # For DoGs/ADoGs: last exons at 3' end
  exon_ref_5prime <- list()  # For PoGs/APoGs: first exons at 5' end

  if (length(exons) > 0 && "gene_id" %in% names(mcols(exons))) {
    exon_dt <- data.table(
      gene_id = exons$gene_id,
      chr = as.character(seqnames(exons)),
      strand = as.character(strand(exons)),
      start = start(exons),
      end = end(exons),
      width = width(exons)
    )
    exon_dt <- unique(exon_dt, by = c("gene_id", "chr", "start", "end"))

    for (gid in all_gene_ids) {
      g_exons <- exon_dt[gene_id == gid]
      if (nrow(g_exons) == 0) next

      strand_char <- g_exons$strand[1]

      # 3' reference: last exons (where DoGs originate)
      if (strand_char == "+") {
        sorted_3p <- g_exons[order(-end)]   # highest coord first = 3' end
        sorted_5p <- g_exons[order(start)]  # lowest coord first = 5' end
      } else {
        sorted_3p <- g_exons[order(start)]  # lowest coord first = 3' end for - strand
        sorted_5p <- g_exons[order(-end)]   # highest coord first = 5' end for - strand
      }

      exon_ref_3prime[[gid]] <- accumulate_exons(sorted_3p)
      exon_ref_5prime[[gid]] <- accumulate_exons(sorted_5p)
    }
  }

  cat("  3' exon references:", length(exon_ref_3prime), "genes\n")
  cat("  5' exon references:", length(exon_ref_5prime), "genes\n")

  return(list(
    plus = genes_plus_clean,
    minus = genes_minus_clean,
    nested_removed = total_nested,
    exon_ref_3prime = exon_ref_3prime,
    exon_ref_5prime = exon_ref_5prime
  ))
}
# ══════════════════════════════════════════════════════════════════════════════
# CHROMOSOME NAME VALIDATION
# ══════════════════════════════════════════════════════════════════════════════
validate_chromosome_names <- function(bam_file, gtf_chromosomes) {
  #' Validate that BAM and GTF use compatible chromosome naming
  #'
  #' Checks for common mismatches like "chr1" vs "1" naming conventions.
  #' Stops with informative error if incompatible.
  #'
  #' @param bam_file Path to BAM file
  #' @param gtf_chromosomes Character vector of chromosome names from GTF
  #' @return TRUE if compatible (invisibly), stops with error otherwise
  
  # Get BAM chromosome names from header
  bam_header <- scanBamHeader(bam_file)
  bam_chromosomes <- names(bam_header[[1]]$targets)
  
  # Check for overlap
  common <- intersect(bam_chromosomes, gtf_chromosomes)
  
  if (length(common) == 0) {
    # No overlap - likely naming mismatch
    
    # Check if it's a chr prefix issue
    gtf_has_chr <- any(grepl("^chr", gtf_chromosomes))
    bam_has_chr <- any(grepl("^chr", bam_chromosomes))
    
    cat("\n")
    cat("════════════════════════════════════════════════════════════════════════════\n")
    cat("ERROR: Chromosome name mismatch between BAM and GTF!\n")
    cat("════════════════════════════════════════════════════════════════════════════\n")
    cat("\nBAM chromosomes (first 5):\n")
    cat("  ", paste(head(bam_chromosomes, 5), collapse = ", "), "\n")
    cat("\nGTF chromosomes (first 5):\n")
    cat("  ", paste(head(gtf_chromosomes, 5), collapse = ", "), "\n")
    
    if (gtf_has_chr && !bam_has_chr) {
      cat("\nIssue: GTF uses 'chr' prefix but BAM does not.\n")
      cat("Solution: Use a GTF without 'chr' prefix, or realign with 'chr' reference.\n")
    } else if (!gtf_has_chr && bam_has_chr) {
      cat("\nIssue: BAM uses 'chr' prefix but GTF does not.\n")
      cat("Solution: Use a GTF with 'chr' prefix (GENCODE/UCSC style).\n")
    } else {
      cat("\nChromosome names don't match. Ensure BAM and GTF use same reference.\n")
    }
    cat("════════════════════════════════════════════════════════════════════════════\n\n")
    
    stop("Chromosome name mismatch - cannot proceed")
  }
  
  # Check if only partial overlap (warning)
  gtf_only <- setdiff(gtf_chromosomes, bam_chromosomes)
  bam_only <- setdiff(bam_chromosomes, gtf_chromosomes)
  
  if (length(gtf_only) > 0 && length(gtf_only) <= 5) {
    cat("  Note: Some GTF chromosomes not in BAM:", paste(gtf_only, collapse = ", "), "\n")
  }
  
  cat("  Validated", length(common), "matching chromosomes\n")
  
  return(invisible(TRUE))
}
# ══════════════════════════════════════════════════════════════════════════════
# COVERAGE CALCULATION
# ══════════════════════════════════════════════════════════════════════════════
get_strand_coverage <- function(bam_file, chromosome, strand_filter = "+") {
  #' Get strand-specific coverage for a chromosome
  #'
  #' @param bam_file Path to indexed BAM file
  #' @param chromosome Chromosome name
  #' @param strand_filter "+" or "-"
  #' @return RleList coverage object
  
  # Set up BAM parameters
  param <- ScanBamParam(
    which = GRanges(seqnames = chromosome, ranges = IRanges(1, 536870912)),
    flag = scanBamFlag(isUnmappedQuery = FALSE)
  )
  
  # Read alignments
  ga <- readGAlignments(bam_file, param = param)
  
  if (length(ga) == 0) {
    return(NULL)
  }
  
  # Filter by strand
  # For paired-end, use first-in-pair strand logic for stranded data
  if (strand_filter == "+") {
    ga_strand <- ga[strand(ga) == "+"]
  } else {
    ga_strand <- ga[strand(ga) == "-"]
  }
  
  if (length(ga_strand) == 0) {
    return(NULL)
  }
  
  # Calculate coverage
  cov <- coverage(ga_strand)
  
  return(cov[[chromosome]])
}

get_bigwig_coverage <- function(bigwig_file, chromosome) {
  #' Get coverage from a BigWig file for a chromosome
  #'
  #' @param bigwig_file Path to BigWig file
  #' @param chromosome Chromosome name
  #' @return Rle coverage object

  if (is.null(bigwig_file) || !file.exists(bigwig_file)) return(NULL)

  bw <- import(bigwig_file, format = "BigWig",
               which = GRanges(seqnames = chromosome, ranges = IRanges(1, 536870912)))

  if (length(bw) == 0) return(NULL)

  # Convert to coverage Rle
  cov <- coverage(bw, weight = "score")
  return(cov[[chromosome]])
}
# ══════════════════════════════════════════════════════════════════════════════
# COVERAGE PROFILE EXTRACTION
# ══════════════════════════════════════════════════════════════════════════════
#
# This is the foundation layer. It extracts the raw coverage signal downstream
# (or upstream) of a gene boundary as a vector of per-window metrics.
# The signal is DECOUPLED from the decision (is this a DoG?).
#
# Any detection algorithm — sliding window, changepoint, HMM, ML classifier —
# consumes this same profile. To add a new algorithm:
#   1. Write a function: my_detector(profile) -> list(length, confidence, ...)
#   2. Register it in DETECTOR_REGISTRY (below)
#   3. Use --detector my_detector on the command line
#
# ══════════════════════════════════════════════════════════════════════════════
extract_coverage_profile <- function(cov_rle, gene_boundary, max_distance,
                                      window_size, direction = "downstream") {
  #' Extract per-window coverage profile downstream/upstream of a gene boundary
  #'
  #' Returns a data.table with one row per window containing:
  #'   - window_idx: window number (1 = closest to gene)
  #'   - start_pos, end_pos: genomic coordinates
  #'   - cov_frac: fraction of bases with coverage > 0
  #'   - mean_cov: mean coverage depth in window
  #'   - max_cov: max coverage depth in window
  #'   - median_cov: median coverage depth in window
  #'
  #' @param cov_rle Rle coverage object for the chromosome

  #' @param gene_boundary Gene end (for downstream) or start (for upstream)
  #' @param max_distance Maximum distance to profile
  #' @param window_size Window size in bp
  #' @param direction "downstream" or "upstream"
  #' @return data.table of per-window coverage metrics

  empty_dt <- data.table(
    window_idx = integer(0), start_pos = integer(0), end_pos = integer(0),
    cov_frac = numeric(0), mean_cov = numeric(0), max_cov = numeric(0),
    median_cov = numeric(0)
  )

  if (is.null(cov_rle) || max_distance <= 0) return(empty_dt)

  max_distance <- min(max_distance, 100000)
  n_windows <- floor(max_distance / window_size)
  if (n_windows == 0) n_windows <- 1

  rle_len <- length(cov_rle)

  # Compute all window coordinates vectorized
  idx <- seq_len(n_windows)
  if (direction == "downstream") {
    w_start <- gene_boundary + (idx - 1L) * window_size
    w_end   <- gene_boundary + idx * window_size - 1L
  } else {
    w_end   <- gene_boundary - (idx - 1L) * window_size
    w_start <- gene_boundary - idx * window_size + 1L
  }

  # Clamp to valid range
  w_start <- pmax(1L, w_start)
  w_end   <- pmin(rle_len, w_end)

  # Find valid windows (start < end and within chromosome)
  valid <- w_start < w_end
  if (!any(valid)) return(empty_dt)

  # Trim to last valid window (no point keeping trailing out-of-bounds)
  last_valid <- max(which(valid))
  w_start <- w_start[1:last_valid]
  w_end   <- w_end[1:last_valid]
  n_windows <- last_valid
  valid <- valid[1:last_valid]

  # Use Views() for vectorized extraction — single C-level call
  v <- Views(cov_rle, start = w_start, end = w_end)
  w_mean_cov <- viewMeans(v)
  w_max_cov  <- viewMaxs(v)
  w_sums     <- viewSums(v)
  w_widths   <- w_end - w_start + 1L

  # Coverage fraction: need to count non-zero bases per window
  # viewSums on a logical Rle (cov > 0) gives us this efficiently
  cov_logical <- cov_rle > 0
  v_logical <- Views(cov_logical, start = w_start, end = w_end)
  w_nonzero <- viewSums(v_logical)
  w_cov_frac <- w_nonzero / w_widths

  # Median requires per-window computation (no viewMedians in IRanges)
  # but median_cov is rarely used by detectors — compute only for valid windows
  w_median_cov <- numeric(n_windows)
  for (i in which(valid)) {
    w_median_cov[i] <- median(as.numeric(cov_rle[w_start[i]:w_end[i]]))
  }

  # Zero out invalid windows
  w_mean_cov[!valid] <- 0
  w_max_cov[!valid] <- 0
  w_cov_frac[!valid] <- 0
  w_median_cov[!valid] <- 0

  data.table(
    window_idx = seq_len(n_windows), start_pos = w_start, end_pos = w_end,
    cov_frac = w_cov_frac, mean_cov = w_mean_cov, max_cov = w_max_cov,
    median_cov = w_median_cov
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# DETECTION ALGORITHMS — PLUGGABLE ARCHITECTURE
# ══════════════════════════════════════════════════════════════════════════════
#
# Each detector takes a coverage profile (from extract_coverage_profile) and
# returns a list with at minimum:
#   - length: readthrough length in bp (0 = no DoG)
#   - confidence: numeric score (0-1), NA for binary detectors
#   - method: string name of the detector
#
# The profile data.table has columns:
#   window_idx, start_pos, end_pos, cov_frac, mean_cov, max_cov, median_cov
#
# To add a new detector:
#   1. Write the function following the signature below
#   2. Add it to DETECTOR_REGISTRY
#
# ══════════════════════════════════════════════════════════════════════════════

# ── Source detector functions from shared file ────────────────────────────────
# All detectors defined in dogcatcher2_detectors.R (single source of truth)
.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  return(getwd())
}
.det_file <- file.path(.get_script_dir(), "dogcatcher2_detectors.R")
if (file.exists(.det_file)) {
  source(.det_file, local = FALSE)
} else {
  stop("Cannot find dogcatcher2_detectors.R at: ", .det_file,
       "\n  Must be in same directory as dogcatcher2.R")
}

# ══════════════════════════════════════════════════════════════════════════════
# READTHROUGH LENGTH — DISPATCHES TO SELECTED DETECTOR
# ══════════════════════════════════════════════════════════════════════════════
calculate_readthrough_length <- function(cov_rle, gene_boundary, max_distance,
                                          window_size, threshold, direction = "downstream",
                                          detector_fn = NULL, return_profile = FALSE,
                                          gene_body_tail_cov = NULL,
                                          no_normalize = FALSE) {
  #' Calculate how far readthrough extends, dispatching to selected detector
  #'
  #' Extracts coverage profile, then runs the chosen detection algorithm.
  #' If return_profile=TRUE, also returns the raw profile for export.
  #'
  #' @param cov_rle Rle coverage object
  #' @param gene_boundary Gene end (downstream) or start (upstream)
  #' @param max_distance Maximum distance to check
  #' @param window_size Sliding window size
  #' @param threshold Coverage threshold (0-1)
  #' @param direction "downstream" or "upstream"
  #' @param detector_fn Detection function (default: detect_sliding_window)
  #' @param return_profile If TRUE, return list(length, confidence, profile) instead of just length
  #' @param gene_body_tail_cov Mean coverage of gene body tail (for gene_body_ratio detector)
  #' @return Length of readthrough region (numeric), or list if return_profile=TRUE

  if (is.null(detector_fn)) detector_fn <- detect_sliding_window

  if (is.null(cov_rle) || max_distance <= 0) {
    if (return_profile) return(list(length = 0, confidence = NA_real_, profile = data.table()))
    return(0)
  }

  # Extract the full coverage profile — this is algorithm-agnostic
  profile <- extract_coverage_profile(cov_rle, gene_boundary, max_distance,
                                       window_size, direction)

  # Normalize by exon reference and attach to profile for all detectors
  if (!is.null(gene_body_tail_cov) && gene_body_tail_cov > 0 && !no_normalize) {
    attr(profile, "gene_body_tail_cov") <- gene_body_tail_cov
    profile[, mean_cov_norm := mean_cov / gene_body_tail_cov]
  } else if (!is.null(gene_body_tail_cov) && gene_body_tail_cov > 0 && no_normalize) {
    # No normalization: use raw coverage but still track the reference
    attr(profile, "gene_body_tail_cov") <- gene_body_tail_cov
    profile[, mean_cov_norm := mean_cov]
  } else {
    profile[, mean_cov_norm := NA_real_]
  }

  # Run the selected detector on the profile
  result <- detector_fn(profile, window_size, threshold)

  # Cap at max_distance
  result$length <- min(result$length, max_distance)

  if (return_profile) {
    return(list(length = result$length, confidence = result$confidence, profile = profile))
  }

  return(result$length)
}
# ══════════════════════════════════════════════════════════════════════════════
# DoG AND PoG DETECTION - STRAND-AWARE VERSION
# ══════════════════════════════════════════════════════════════════════════════
#
# CRITICAL STRAND LOGIC:
#
# PLUS STRAND (+) GENE:
#                     Transcription direction →→→→→→→→→→
#     LOW COORD                                              HIGH COORD
#     [  PoG  ][ APoG ]|=====5'=======GENE=======3'=====|[ ADoG ][  DoG  ]
#     ───────>  <───────              →→→→→              <───────  ───────>
#     sense(+)  anti(-)             + strand             anti(-)  sense(+)
#
# MINUS STRAND (-) GENE:
#                     ←←←←←←←←←← Transcription direction
#     LOW COORD                                              HIGH COORD
#     [  DoG  ][ ADoG ]|=====3'=======GENE=======5'=====|[ APoG ][  PoG  ]
#     <───────  ───────>              ←←←←←              ───────>  <───────
#     sense(-)  anti(+)             - strand             anti(+)  sense(-)
#
# ══════════════════════════════════════════════════════════════════════════════
find_dogs_and_pogs <- function(genes_gr, cov_rle, window_size, threshold,
                                min_length = 200, max_intergenic = 100000,
                                detector_fn = NULL, export_windows = FALSE,
                                min_exon_cov = 3.0, no_normalize = FALSE,
                                exon_ref = NULL, exon_ref_5prime = NULL) {
  #' Find DoGs (3' readthrough) and PoGs (5' readthrough) - STRAND AWARE
  #'
  #' CRITICAL STRAND LOGIC:
  #'   Plus strand (+):  5' = start (low),  3' = end (high)   -> DoG extends RIGHT
  #'   Minus strand (-): 5' = end (high),   3' = start (low)  -> DoG extends LEFT
  #'
  #' @param genes_gr GRanges of genes (single chromosome, single strand)
  #' @param cov_rle Rle coverage for this chromosome
  #' @param window_size Sliding window size
  #' @param threshold Coverage threshold
  #' @param min_length Minimum readthrough length to report
  #' @param max_intergenic Maximum intergenic distance
  #' @param detector_fn Detection function from DETECTOR_REGISTRY (NULL = sliding_window)
  #' @param export_windows If TRUE, collect per-window coverage profiles for all genes
  #' @return List with dogs and pogs data.tables (+ profiles list if export_windows=TRUE)
  
  if (length(genes_gr) == 0 || is.null(cov_rle)) {
    empty <- list(dogs = data.table(), pogs = data.table())
    if (export_windows) empty$profiles <- list()
    return(empty)
  }

  # Get strand (all genes should be same strand since we split by strand earlier)
  strand_char <- as.character(strand(genes_gr)[1])
  chr_name <- as.character(seqnames(genes_gr)[1])

  # Sort genes by position
  genes_gr <- sort(genes_gr)
  n_genes <- length(genes_gr)

  # Initialize results
  dogs_list <- list()
  pogs_list <- list()
  profiles_list <- list()  # Collected when export_windows=TRUE

  # ── Compute gene body coverage + exon references (vectorized) ────────────
  rle_len <- length(cov_rle)

  # Gene body coverage — vectorized with Views()
  gs_all <- pmax(1L, start(genes_gr))
  ge_all <- pmin(rle_len, end(genes_gr))
  valid_genes <- gs_all < ge_all

  gene_body_cov <- numeric(n_genes)
  if (any(valid_genes)) {
    v_genes <- Views(cov_rle, start = gs_all[valid_genes], end = ge_all[valid_genes])
    gene_body_cov[valid_genes] <- viewMeans(v_genes)
  }

  # Exon reference coverage — helper using Views() on multiple exon intervals
  exon_ref_cov_vectorized <- function(ref_lookup, gene_ids, cov_rle, rle_len) {
    result <- numeric(length(gene_ids))
    # Batch all exon intervals across all genes into one Views() call
    all_starts <- integer(0)
    all_ends <- integer(0)
    gene_map <- integer(0)  # which gene each interval belongs to

    for (gi in seq_along(gene_ids)) {
      gid <- gene_ids[gi]
      if (!is.null(ref_lookup) && gid %in% names(ref_lookup)) {
        ref_exons <- ref_lookup[[gid]]
        es <- pmax(1L, ref_exons$start)
        ee <- pmin(rle_len, ref_exons$end)
        keep <- es < ee
        if (any(keep)) {
          all_starts <- c(all_starts, es[keep])
          all_ends <- c(all_ends, ee[keep])
          gene_map <- c(gene_map, rep(gi, sum(keep)))
        }
      }
    }

    if (length(all_starts) > 0) {
      v <- Views(cov_rle, start = all_starts, end = all_ends)
      v_sums <- viewSums(v)
      v_widths <- all_ends - all_starts + 1L
      # Aggregate by gene: weighted mean across exons
      for (gi in unique(gene_map)) {
        mask <- gene_map == gi
        result[gi] <- sum(v_sums[mask]) / sum(v_widths[mask])
      }
    }
    result
  }

  gene_ids <- genes_gr$gene_id
  ref_cov_3prime <- exon_ref_cov_vectorized(exon_ref, gene_ids, cov_rle, rle_len)
  ref_cov_5prime <- exon_ref_cov_vectorized(exon_ref_5prime, gene_ids, cov_rle, rle_len)

  # Fallback for genes without exon refs: use last/first window_size bp
  for (gi in which(valid_genes & ref_cov_3prime == 0)) {
    gs <- gs_all[gi]; ge <- ge_all[gi]
    if (strand_char == "+") {
      ref_cov_3prime[gi] <- mean(as.numeric(cov_rle[max(gs, ge - window_size + 1L):ge]))
    } else {
      ref_cov_3prime[gi] <- mean(as.numeric(cov_rle[gs:min(ge, gs + window_size - 1L)]))
    }
  }
  for (gi in which(valid_genes & ref_cov_5prime == 0)) {
    gs <- gs_all[gi]; ge <- ge_all[gi]
    if (strand_char == "+") {
      ref_cov_5prime[gi] <- mean(as.numeric(cov_rle[gs:min(ge, gs + window_size - 1L)]))
    } else {
      ref_cov_5prime[gi] <- mean(as.numeric(cov_rle[max(gs, ge - window_size + 1L):ge]))
    }
  }

  if (strand_char == "+") {
    # ═══════════════════════════════════════════════════════════════════════════
    # PLUS STRAND: 5' at start (low coord), 3' at end (high coord)
    #   - DoG extends RIGHT (downstream = toward higher coordinates)
    #   - PoG extends LEFT (upstream = toward lower coordinates)
    # ═══════════════════════════════════════════════════════════════════════════
    
    # Intergenic distances for + strand genes (sorted by position)
    # Right intergenic: from this gene's 3' end to next gene's start
    right_intergenic <- c(start(genes_gr)[-1] - end(genes_gr)[-n_genes], NA)
    # Left intergenic: from prev gene's end to this gene's 5' start
    left_intergenic <- c(NA, start(genes_gr)[-1] - end(genes_gr)[-n_genes])
    
    # ── DoGs (3' readthrough - extend RIGHT for + strand) ──
    for (i in seq_len(n_genes)) {
      if (is.na(right_intergenic[i]) || right_intergenic[i] <= 0) next
      if (ref_cov_3prime[i] < min_exon_cov) next  # Need enough signal at 3' exon to normalize

      gene_start <- start(genes_gr)[i]
      gene_end <- end(genes_gr)[i]  # 3' end for + strand
      gene_id <- genes_gr$gene_id[i]
      gene_name <- if (!is.null(genes_gr$gene_name)) genes_gr$gene_name[i] else gene_id

      max_dist <- min(right_intergenic[i], max_intergenic)

      # Extend RIGHT from gene end (3' end for + strand)
      rt_result <- calculate_readthrough_length(
        cov_rle, gene_end, max_dist, window_size, threshold, "downstream",
        detector_fn = detector_fn, return_profile = export_windows,
        gene_body_tail_cov = ref_cov_3prime[i],
        no_normalize = no_normalize
      )

      # Unpack result depending on whether profile was requested
      if (export_windows) {
        dog_length <- rt_result$length
        # Store profile keyed by gene
        profiles_list[[paste0("DOG_", gene_name)]] <- data.table(
          gene_id = gene_id, gene_name = gene_name, chr = chr_name,
          strand = strand_char, type = "DOG", boundary = gene_end,
          direction = "downstream", rt_result$profile
        )
      } else {
        dog_length <- rt_result
      }

      if (dog_length >= min_length) {
        dog_start <- gene_end
        dog_end <- gene_end + dog_length
        next_gene_start <- if (i < n_genes) start(genes_gr)[i + 1] else NA
        # Scan length is floor(gap / window_size) * window_size, so a DoG that runs the
        # full intergenic gap ends up to (window_size - 1) bp short of the next gene.
        is_global <- !is.na(next_gene_start) && dog_end >= next_gene_start - window_size

        # Read-in gene info: if global DoG extends into next gene
        read_in_gene_id <- NA_character_
        read_in_gene_name <- NA_character_
        read_in_ratio <- NA_real_
        if (is_global && i < n_genes) {
          read_in_gene_id <- genes_gr$gene_id[i + 1]
          read_in_gene_name <- if (!is.null(genes_gr$gene_name)) genes_gr$gene_name[i + 1] else read_in_gene_id
          # log2 ratio of upstream intergenic signal / downstream gene body
          downstream_gene_cov <- gene_body_cov[i + 1]
          if (downstream_gene_cov > 0 && ref_cov_3prime[i] > 0) {
            # Use the DoG signal near the downstream gene as upstream intergenic estimate
            read_in_ratio <- round(log2(ref_cov_3prime[i] * (dog_length / (end(genes_gr)[i + 1] - start(genes_gr)[i + 1])) / downstream_gene_cov), 3)
          }
        }

        dogs_list[[length(dogs_list) + 1]] <- list(
          chr = chr_name,
          start = dog_start,
          end = dog_end,
          gene_start = gene_start,
          gene_end = gene_end,
          gene_id = gene_id,
          gene_name = gene_name,
          strand = strand_char,
          length = dog_length,
          global = is_global,
          intergenic_length = right_intergenic[i],
          type = "DOG",
          dog_id = paste0("DOG_", gene_name),
          read_in_gene_id = read_in_gene_id,
          read_in_gene_name = read_in_gene_name,
          read_in_ratio = read_in_ratio
        )
      }
    }

    # ── PoGs (5' readthrough - extend LEFT for + strand) ──
    for (i in seq_len(n_genes)) {
      if (is.na(left_intergenic[i]) || left_intergenic[i] <= 0) next
      if (ref_cov_5prime[i] < min_exon_cov) next  # Need enough signal at 5' exon to normalize

      gene_start <- start(genes_gr)[i]  # 5' end for + strand
      gene_end <- end(genes_gr)[i]
      gene_id <- genes_gr$gene_id[i]
      gene_name <- if (!is.null(genes_gr$gene_name)) genes_gr$gene_name[i] else gene_id

      max_dist <- min(left_intergenic[i], max_intergenic)

      # Extend LEFT from gene start (5' end for + strand)
      rt_result <- calculate_readthrough_length(
        cov_rle, gene_start, max_dist, window_size, threshold, "upstream",
        detector_fn = detector_fn, return_profile = export_windows,
        gene_body_tail_cov = ref_cov_5prime[i],
        no_normalize = no_normalize
      )

      if (export_windows) {
        pog_length <- rt_result$length
        profiles_list[[paste0("POG_", gene_name)]] <- data.table(
          gene_id = gene_id, gene_name = gene_name, chr = chr_name,
          strand = strand_char, type = "POG", boundary = gene_start,
          direction = "upstream", rt_result$profile
        )
      } else {
        pog_length <- rt_result
      }

      if (pog_length >= min_length) {
        pog_start <- gene_start - pog_length
        pog_end <- gene_start
        prev_gene_end <- if (i > 1) end(genes_gr)[i - 1] else NA
        # Scan length is floor(gap / window_size) * window_size, so a DoG that runs the
        # full intergenic gap ends up to (window_size - 1) bp short of the next gene.
        is_global <- !is.na(prev_gene_end) && pog_start <= prev_gene_end + window_size

        pogs_list[[length(pogs_list) + 1]] <- list(
          chr = chr_name,
          start = pog_start,
          end = pog_end,
          gene_start = gene_start,
          gene_end = gene_end,
          gene_id = gene_id,
          gene_name = gene_name,
          strand = strand_char,
          length = pog_length,
          global = is_global,
          intergenic_length = left_intergenic[i],
          type = "POG",
          dog_id = paste0("POG_", gene_name),
          read_in_gene_id = NA_character_,
          read_in_gene_name = NA_character_,
          read_in_ratio = NA_real_
        )
      }
    }
    
  } else {
    # ═══════════════════════════════════════════════════════════════════════════
    # MINUS STRAND: 5' at end (high coord), 3' at start (low coord)
    #   - DoG extends LEFT (downstream = toward lower coordinates)
    #   - PoG extends RIGHT (upstream = toward higher coordinates)
    # ═══════════════════════════════════════════════════════════════════════════
    
    # For minus strand genes sorted by genomic position:
    # The 3' end (where DoG originates) is at start(gene) - the LOW coordinate
    # "Downstream" in transcription terms is toward LOWER genomic coordinates
    
    # Left intergenic: space BEFORE this gene's start (3' end for - strand)
    # This is where DoGs extend into
    left_intergenic <- c(NA, start(genes_gr)[-1] - end(genes_gr)[-n_genes])
    
    # Right intergenic: space AFTER this gene's end (5' end for - strand)  
    # This is where PoGs extend into
    right_intergenic <- c(start(genes_gr)[-1] - end(genes_gr)[-n_genes], NA)
    
    # ── DoGs (3' readthrough - extend LEFT for - strand) ──
    for (i in seq_len(n_genes)) {
      # For - strand, DoG extends into the LEFT intergenic space
      if (is.na(left_intergenic[i]) || left_intergenic[i] <= 0) next
      if (ref_cov_3prime[i] < min_exon_cov) next  # Need enough signal at 3' exon to normalize

      gene_start <- start(genes_gr)[i]  # 3' end for - strand
      gene_end <- end(genes_gr)[i]      # 5' end for - strand
      gene_id <- genes_gr$gene_id[i]
      gene_name <- if (!is.null(genes_gr$gene_name)) genes_gr$gene_name[i] else gene_id

      max_dist <- min(left_intergenic[i], max_intergenic)

      # Extend LEFT from gene start (3' end for - strand)
      rt_result <- calculate_readthrough_length(
        cov_rle, gene_start, max_dist, window_size, threshold, "upstream",
        detector_fn = detector_fn, return_profile = export_windows,
        gene_body_tail_cov = ref_cov_3prime[i],
        no_normalize = no_normalize
      )

      if (export_windows) {
        dog_length <- rt_result$length
        profiles_list[[paste0("DOG_", gene_name)]] <- data.table(
          gene_id = gene_id, gene_name = gene_name, chr = chr_name,
          strand = strand_char, type = "DOG", boundary = gene_start,
          direction = "upstream", rt_result$profile
        )
      } else {
        dog_length <- rt_result
      }

      if (dog_length >= min_length) {
        dog_start <- gene_start - dog_length
        dog_end <- gene_start
        prev_gene_end <- if (i > 1) end(genes_gr)[i - 1] else NA
        # Scan length is floor(gap / window_size) * window_size, so a DoG that runs the
        # full intergenic gap ends up to (window_size - 1) bp short of the next gene.
        is_global <- !is.na(prev_gene_end) && dog_start <= prev_gene_end + window_size

        # Read-in gene info for - strand: DoG extends LEFT into previous gene
        read_in_gene_id <- NA_character_
        read_in_gene_name <- NA_character_
        read_in_ratio <- NA_real_
        if (is_global && i > 1) {
          read_in_gene_id <- genes_gr$gene_id[i - 1]
          read_in_gene_name <- if (!is.null(genes_gr$gene_name)) genes_gr$gene_name[i - 1] else read_in_gene_id
          downstream_gene_cov <- gene_body_cov[i - 1]
          if (downstream_gene_cov > 0 && ref_cov_3prime[i] > 0) {
            read_in_ratio <- round(log2(ref_cov_3prime[i] * (dog_length / (end(genes_gr)[i - 1] - start(genes_gr)[i - 1])) / downstream_gene_cov), 3)
          }
        }

        dogs_list[[length(dogs_list) + 1]] <- list(
          chr = chr_name,
          start = dog_start,
          end = dog_end,
          gene_start = gene_start,
          gene_end = gene_end,
          gene_id = gene_id,
          gene_name = gene_name,
          strand = strand_char,
          length = dog_length,
          global = is_global,
          intergenic_length = left_intergenic[i],
          type = "DOG",
          dog_id = paste0("DOG_", gene_name),
          read_in_gene_id = read_in_gene_id,
          read_in_gene_name = read_in_gene_name,
          read_in_ratio = read_in_ratio
        )
      }
    }

    # ── PoGs (5' readthrough - extend RIGHT for - strand) ──
    for (i in seq_len(n_genes)) {
      # For - strand, PoG extends into the RIGHT intergenic space
      if (is.na(right_intergenic[i]) || right_intergenic[i] <= 0) next
      if (ref_cov_5prime[i] < min_exon_cov) next  # Need enough signal at 5' exon to normalize

      gene_start <- start(genes_gr)[i]  # 3' end for - strand
      gene_end <- end(genes_gr)[i]      # 5' end for - strand
      gene_id <- genes_gr$gene_id[i]
      gene_name <- if (!is.null(genes_gr$gene_name)) genes_gr$gene_name[i] else gene_id

      max_dist <- min(right_intergenic[i], max_intergenic)

      # Extend RIGHT from gene end (5' end for - strand)
      rt_result <- calculate_readthrough_length(
        cov_rle, gene_end, max_dist, window_size, threshold, "downstream",
        detector_fn = detector_fn, return_profile = export_windows,
        gene_body_tail_cov = ref_cov_5prime[i],
        no_normalize = no_normalize
      )

      if (export_windows) {
        pog_length <- rt_result$length
        profiles_list[[paste0("POG_", gene_name)]] <- data.table(
          gene_id = gene_id, gene_name = gene_name, chr = chr_name,
          strand = strand_char, type = "POG", boundary = gene_end,
          direction = "downstream", rt_result$profile
        )
      } else {
        pog_length <- rt_result
      }

      if (pog_length >= min_length) {
        pog_start <- gene_end
        pog_end <- gene_end + pog_length
        next_gene_start <- if (i < n_genes) start(genes_gr)[i + 1] else NA
        # Scan length is floor(gap / window_size) * window_size, so a DoG that runs the
        # full intergenic gap ends up to (window_size - 1) bp short of the next gene.
        is_global <- !is.na(next_gene_start) && pog_end >= next_gene_start - window_size

        pogs_list[[length(pogs_list) + 1]] <- list(
          chr = chr_name,
          start = pog_start,
          end = pog_end,
          gene_start = gene_start,
          gene_end = gene_end,
          gene_id = gene_id,
          gene_name = gene_name,
          strand = strand_char,
          length = pog_length,
          global = is_global,
          intergenic_length = right_intergenic[i],
          type = "POG",
          dog_id = paste0("POG_", gene_name),
          read_in_gene_id = NA_character_,
          read_in_gene_name = NA_character_,
          read_in_ratio = NA_real_
        )
      }
    }
  }

  # Convert to data.tables
  dogs_df <- if (length(dogs_list) > 0) rbindlist(dogs_list) else data.table()
  pogs_df <- if (length(pogs_list) > 0) rbindlist(pogs_list) else data.table()

  result <- list(dogs = dogs_df, pogs = pogs_df)
  if (export_windows) result$profiles <- profiles_list
  return(result)
}
# ══════════════════════════════════════════════════════════════════════════════
# ADoG AND APoG DETECTION (Antisense)
# ══════════════════════════════════════════════════════════════════════════════
find_adogs_and_apogs <- function(genes_gr, opposite_genes_gr, cov_rle,
                                  window_size, threshold, min_length = 200,
                                  max_intergenic = 100000,
                                  detector_fn = NULL, export_windows = FALSE,
                                  min_exon_cov = 3.0, no_normalize = FALSE,
                                  exon_ref = NULL, exon_ref_5prime = NULL) {
  #' Find ADoGs and APoGs (antisense readthrough)
  #'
  #' ADoGs/APoGs are readthrough events detected on the opposite strand
  #' that do NOT overlap with any gene on that opposite strand.
  #'
  #' @param genes_gr GRanges of genes (single chromosome, single strand)
  #' @param opposite_genes_gr GRanges of genes on opposite strand
  #' @param cov_rle Rle coverage for OPPOSITE strand
  #' @param window_size Sliding window size
  #' @param threshold Coverage threshold
  #' @param min_length Minimum readthrough length to report
  #' @param max_intergenic Maximum intergenic distance
  #' @param detector_fn Detection function from DETECTOR_REGISTRY
  #' @param export_windows If TRUE, collect per-window coverage profiles
  #' @return List with adogs and apogs data.tables (+ profiles if export_windows)

  # First, find potential readthrough using same logic as DoGs/PoGs
  results <- find_dogs_and_pogs(genes_gr, cov_rle, window_size, threshold,
                                 min_length, max_intergenic,
                                 detector_fn = detector_fn,
                                 export_windows = export_windows,
                                 min_exon_cov = min_exon_cov,
                                 no_normalize = no_normalize,
                                 exon_ref = exon_ref,
                                 exon_ref_5prime = exon_ref_5prime)

  # Rename types to antisense versions and update dog_id
  if (nrow(results$dogs) > 0) {
    results$dogs$type <- "ADOG"
    results$dogs$dog_id <- paste0("ADOG_", results$dogs$gene_name)
  }
  if (nrow(results$pogs) > 0) {
    results$pogs$type <- "APOG"
    results$pogs$dog_id <- paste0("APOG_", results$pogs$gene_name)
  }
  
  # Filter out any that overlap with opposite strand genes
  if (length(opposite_genes_gr) > 0 && nrow(results$dogs) > 0) {
    # Create GRanges from ADoGs
    adog_gr <- GRanges(
      seqnames = results$dogs$chr,
      ranges = IRanges(start = results$dogs$start, end = results$dogs$end)
    )
    
    # Find overlaps with opposite strand genes
    overlaps <- overlapsAny(adog_gr, opposite_genes_gr)
    results$dogs <- results$dogs[!overlaps, ]
  }
  
  if (length(opposite_genes_gr) > 0 && nrow(results$pogs) > 0) {
    # Create GRanges from APoGs
    apog_gr <- GRanges(
      seqnames = results$pogs$chr,
      ranges = IRanges(start = results$pogs$start, end = results$pogs$end)
    )
    
    # Find overlaps with opposite strand genes
    overlaps <- overlapsAny(apog_gr, opposite_genes_gr)
    results$pogs <- results$pogs[!overlaps, ]
  }
  
  return(list(adogs = results$dogs, apogs = results$pogs))
}
# ══════════════════════════════════════════════════════════════════════════════
# PROCESS SINGLE CHROMOSOME
# ══════════════════════════════════════════════════════════════════════════════
process_chromosome <- function(chr_name, genes_plus, genes_minus, bam_file,
                                window_size, threshold, min_length, max_intergenic,
                                detector_fn = NULL, export_windows = FALSE,
                                min_exon_cov = 3.0, no_normalize = FALSE,
                                exon_ref = NULL, exon_ref_5prime = NULL,
                                bigwig_plus = NULL, bigwig_minus = NULL) {
  #' Process a single chromosome for all DoG types
  #'
  #' @param chr_name Chromosome name
  #' @param genes_plus GRanges of plus strand genes
  #' @param genes_minus GRanges of minus strand genes
  #' @param bam_file Path to BAM file
  #' @param window_size Sliding window size
  #' @param threshold Coverage threshold
  #' @param min_length Minimum DoG length
  #' @param max_intergenic Maximum intergenic distance
  #' @param detector_fn Detection function from DETECTOR_REGISTRY
  #' @param export_windows If TRUE, collect per-window coverage profiles
  #' @return List with all DoG types for this chromosome (+ profiles if export_windows)
  
  cat("  Processing", chr_name, "...\n")
  
  # Filter genes for this chromosome
  genes_plus_chr <- genes_plus[seqnames(genes_plus) == chr_name]
  genes_minus_chr <- genes_minus[seqnames(genes_minus) == chr_name]
  
  # Get strand-specific coverage (BigWig takes priority over BAM)
  if (!is.null(bigwig_plus)) {
    cov_plus <- tryCatch(get_bigwig_coverage(bigwig_plus, chr_name), error = function(e) NULL)
  } else {
    cov_plus <- tryCatch(get_strand_coverage(bam_file, chr_name, "+"), error = function(e) NULL)
  }

  if (!is.null(bigwig_minus)) {
    cov_minus <- tryCatch(get_bigwig_coverage(bigwig_minus, chr_name), error = function(e) NULL)
  } else {
    cov_minus <- tryCatch(get_strand_coverage(bam_file, chr_name, "-"), error = function(e) NULL)
  }
  
  results <- list(
    dogs_plus = data.table(),
    pogs_plus = data.table(),
    dogs_minus = data.table(),
    pogs_minus = data.table(),
    adogs_plus = data.table(),
    apogs_plus = data.table(),
    adogs_minus = data.table(),
    apogs_minus = data.table()
  )
  all_profiles <- list()

  # ═══════════════════════════════════════════════════════════════════════════
  # Sense strand DoGs/PoGs
  # ═══════════════════════════════════════════════════════════════════════════

  # Plus strand genes with plus strand coverage
  if (length(genes_plus_chr) > 0 && !is.null(cov_plus)) {
    sense_plus <- find_dogs_and_pogs(genes_plus_chr, cov_plus, window_size,
                                      threshold, min_length, max_intergenic,
                                      detector_fn = detector_fn,
                                      export_windows = export_windows,
                                      min_exon_cov = min_exon_cov,
                                      no_normalize = no_normalize,
                                      exon_ref = exon_ref,
                                      exon_ref_5prime = exon_ref_5prime)
    results$dogs_plus <- sense_plus$dogs
    results$pogs_plus <- sense_plus$pogs
    if (export_windows) all_profiles <- c(all_profiles, sense_plus$profiles)
  }

  # Minus strand genes with minus strand coverage
  if (length(genes_minus_chr) > 0 && !is.null(cov_minus)) {
    sense_minus <- find_dogs_and_pogs(genes_minus_chr, cov_minus, window_size,
                                       threshold, min_length, max_intergenic,
                                       detector_fn = detector_fn,
                                       export_windows = export_windows,
                                       min_exon_cov = min_exon_cov,
                                       no_normalize = no_normalize,
                                       exon_ref = exon_ref,
                                       exon_ref_5prime = exon_ref_5prime)
    results$dogs_minus <- sense_minus$dogs
    results$pogs_minus <- sense_minus$pogs
    if (export_windows) all_profiles <- c(all_profiles, sense_minus$profiles)
  }

  # ═══════════════════════════════════════════════════════════════════════════
  # Antisense ADoGs/APoGs
  # ═══════════════════════════════════════════════════════════════════════════

  # Plus strand genes with MINUS strand coverage (antisense)
  if (length(genes_plus_chr) > 0 && !is.null(cov_minus)) {
    anti_plus <- find_adogs_and_apogs(genes_plus_chr, genes_minus_chr, cov_minus,
                                       window_size, threshold, min_length, max_intergenic,
                                       detector_fn = detector_fn,
                                       export_windows = export_windows,
                                       min_exon_cov = min_exon_cov,
                                       no_normalize = no_normalize,
                                       exon_ref = exon_ref,
                                       exon_ref_5prime = exon_ref_5prime)
    results$adogs_plus <- anti_plus$adogs
    results$apogs_plus <- anti_plus$apogs
    if (export_windows) all_profiles <- c(all_profiles, anti_plus$profiles)
  }

  # Minus strand genes with PLUS strand coverage (antisense)
  if (length(genes_minus_chr) > 0 && !is.null(cov_plus)) {
    anti_minus <- find_adogs_and_apogs(genes_minus_chr, genes_plus_chr, cov_plus,
                                        window_size, threshold, min_length, max_intergenic,
                                        detector_fn = detector_fn,
                                        export_windows = export_windows,
                                        min_exon_cov = min_exon_cov,
                                        no_normalize = no_normalize,
                                        exon_ref = exon_ref,
                                        exon_ref_5prime = exon_ref_5prime)
    results$adogs_minus <- anti_minus$adogs
    results$apogs_minus <- anti_minus$apogs
    if (export_windows) all_profiles <- c(all_profiles, anti_minus$profiles)
  }

  if (export_windows) results$profiles <- all_profiles

  # Summary for this chromosome
  n_dogs <- nrow(results$dogs_plus) + nrow(results$dogs_minus)
  n_pogs <- nrow(results$pogs_plus) + nrow(results$pogs_minus)
  n_adogs <- nrow(results$adogs_plus) + nrow(results$adogs_minus)
  n_apogs <- nrow(results$apogs_plus) + nrow(results$apogs_minus)

  cat("    ", chr_name, ": DoGs=", n_dogs, " PoGs=", n_pogs,
      " ADoGs=", n_adogs, " APoGs=", n_apogs, "\n", sep = "")

  return(results)
}
# ══════════════════════════════════════════════════════════════════════════════
# MULTI-SAMPLE FILTERING AND MERGING
# ══════════════════════════════════════════════════════════════════════════════
filter_dogs_by_length <- function(dogs_df, mode = "longest") {
  #' Keep longest or shortest DoG per gene
  #'
  #' When multiple samples detect DoGs for the same gene, this function
  #' keeps only the longest (or shortest) one to create consensus contigs.
  #'
  #' @param dogs_df data.table/data.frame of DoG results with length column
  #' @param mode "longest" (default) or "shortest"
  #' @return Filtered data.table with one DoG per gene
  #' @export
  
  if (nrow(dogs_df) == 0) return(dogs_df)
  
  dogs_dt <- as.data.table(dogs_df)
  
  # Sort by length
  if (mode == "longest") {
    dogs_dt <- dogs_dt[order(-length)]
  } else {
    dogs_dt <- dogs_dt[order(length)]
  }
  
  # Keep first (longest/shortest) per gene
  dogs_filtered <- dogs_dt[!duplicated(gene_name)]
  
  return(dogs_filtered)
}
merge_consecutive_globals <- function(dogs_dt) {
  #' Merge consecutive global DoGs
  #'
  #' When a global DoG from gene A runs through gene B, and gene B also
  #' appears to have a DoG, that's actually still gene A's readthrough.
  #' This function removes "shadow" DoGs from genes inside another gene's
  #' global readthrough, and extends the upstream DoG to cover the full extent.
  #'
  #' Logic:
  #' - For each global DoG, find any DoGs from downstream genes that fall
  #'   within its range
  #' - Remove those downstream DoGs (they're shadows)
  #' - Extend the upstream DoG's end to the furthest extent
  #'
  #' @param dogs_dt data.table of DoGs with chr, start, end, strand, global columns
  #' @return data.table with merged globals
  #' @export
  
  if (nrow(dogs_dt) == 0) return(dogs_dt)
  
  dogs_dt <- as.data.table(copy(dogs_dt))
  
  # Process each strand separately
  result_list <- list()
  
  for (strand_char in c("+", "-")) {
    strand_dogs <- dogs_dt[strand == strand_char]
    
    if (nrow(strand_dogs) == 0) {
      next
    }
    
    # Process each chromosome
    for (chr_name in unique(strand_dogs$chr)) {
      chr_dogs <- strand_dogs[chr == chr_name]
      
      if (nrow(chr_dogs) <= 1) {
        result_list[[length(result_list) + 1]] <- chr_dogs
        next
      }
      
      # Sort by gene_end (3' end of parent gene) for + strand
      # or by gene_start for - strand
      if (strand_char == "+") {
        chr_dogs <- chr_dogs[order(gene_end)]
      } else {
        chr_dogs <- chr_dogs[order(-gene_start)]
      }
      
      # Track which DoGs to keep
      keep <- rep(TRUE, nrow(chr_dogs))
      
      # For each global DoG, check if it overlaps with downstream DoGs' parent genes
      for (i in seq_len(nrow(chr_dogs) - 1)) {
        if (!keep[i]) next  # Already marked for removal
        if (!chr_dogs$global[i]) next  # Only process globals
        
        current_end <- chr_dogs$end[i]
        
        # Look at downstream DoGs
        for (j in (i + 1):nrow(chr_dogs)) {
          if (!keep[j]) next
          
          # Check if this DoG's parent gene is inside current DoG's range
          if (strand_char == "+") {
            # Gene B's start is inside DoG A's range
            if (chr_dogs$gene_start[j] < current_end) {
              # This DoG is a "shadow" - mark for removal
              keep[j] <- FALSE
              
              # Extend current DoG's end if the shadow goes further
              if (chr_dogs$end[j] > current_end) {
                chr_dogs$end[i] <- chr_dogs$end[j]
                chr_dogs$length[i] <- chr_dogs$end[i] - chr_dogs$start[i]
                current_end <- chr_dogs$end[i]
              }
            }
          } else {
            # For - strand, check if gene end is inside DoG range
            if (chr_dogs$gene_end[j] > chr_dogs$start[i]) {
              keep[j] <- FALSE
              
              if (chr_dogs$start[j] < chr_dogs$start[i]) {
                chr_dogs$start[i] <- chr_dogs$start[j]
                chr_dogs$length[i] <- chr_dogs$end[i] - chr_dogs$start[i]
              }
            }
          }
        }
      }
      
      result_list[[length(result_list) + 1]] <- chr_dogs[keep]
    }
  }
  
  if (length(result_list) == 0) {
    return(dogs_dt[0])
  }
  
  return(rbindlist(result_list, fill = TRUE))
}
remove_overlapping_adogs <- function(dogs_df, adogs_df) {
  #' Remove ADoGs that overlap with DoGs
  #'
  #' ADoGs (antisense DoGs) that overlap with sense DoGs are likely
  #' artifacts and should be removed.
  #'
  #' @param dogs_df data.table/data.frame of DoG regions
  #' @param adogs_df data.table/data.frame of ADoG regions
  #' @return Filtered ADoG data.table
  #' @export
  
  if (nrow(dogs_df) == 0 || nrow(adogs_df) == 0) {
    return(as.data.table(adogs_df))
  }
  
  # Create GRanges
  dogs_gr <- GRanges(
    seqnames = dogs_df$chr,
    ranges = IRanges(start = dogs_df$start, end = dogs_df$end)
  )
  
  adogs_gr <- GRanges(
    seqnames = adogs_df$chr,
    ranges = IRanges(start = adogs_df$start, end = adogs_df$end)
  )
  
  # Find overlaps
  overlaps <- overlapsAny(adogs_gr, dogs_gr)
  
  # Remove overlapping ADoGs
  adogs_filtered <- as.data.table(adogs_df)[!overlaps]
  
  return(adogs_filtered)
}
calculate_readin_ratio <- function(dogs_df, genes_gr, cov_rle_list, window = 500) {
  #' Calculate read-in ratio for downstream gene (ARTDeco-style)
  #'
  #' For GLOBAL DoGs only: checks if the downstream gene the DoG overlaps
  #' has independent transcription at its 5' end.
  #'
  #' Compares two equal-sized windows:
  #'   1. Downstream gene's 5' end (first `window` bp)
  #'   2. DoG region just before the gene (last `window` bp before gene starts)
  #'
  #' If ratio > 1: downstream gene has MORE signal at 5' = likely independent
  #' If ratio < 1: downstream gene has LESS signal at 5' = likely readthrough
  #'
  #' NOTE: Only applies to global DoGs. Local DoGs don't reach the next gene.
  #'
  #' @param dogs_df data.table/data.frame of DoG regions (must have global column)
  #' @param genes_gr GRanges of gene annotations
  #' @param cov_rle_list Named list of coverage Rle objects by chromosome
  #' @param window Size of window to compare (default 500bp)
  #' @return data.table with readin_ratio and downstream_gene columns added
  #' @export
  
  if (nrow(dogs_df) == 0) {
    return(as.data.table(dogs_df))
  }
  
  dogs_dt <- as.data.table(dogs_df)
  dogs_dt$readin_ratio <- NA_real_
  dogs_dt$downstream_gene <- NA_character_
  
  # Only process global DoGs - local DoGs don't reach the next gene
  if (!"global" %in% names(dogs_dt)) {
    warning("global column not found - cannot calculate read-in ratio")
    return(dogs_dt)
  }
  
  global_idx <- which(dogs_dt$global == TRUE)
  
  if (length(global_idx) == 0) {
    return(dogs_dt)
  }
  
  # For each GLOBAL DoG, find the gene it overlaps and check its 5' signal
  for (i in global_idx) {
    dog <- dogs_dt[i]
    chr <- dog$chr
    dog_start <- dog$start
    dog_end <- dog$end
    parent_gene_start <- dog$gene_start  # The source gene
    parent_gene_end <- dog$gene_end
    strand_char <- dog$strand
    
    # Get genes on same chromosome and strand
    chr_genes <- genes_gr[seqnames(genes_gr) == chr & strand(genes_gr) == strand_char]
    
    if (length(chr_genes) == 0) next
    
    # Find the downstream gene that this global DoG overlaps
    if (strand_char == "+") {
      # Find genes whose start is between our gene's end and the DoG's end
      downstream <- chr_genes[start(chr_genes) > parent_gene_end & start(chr_genes) <= dog_end]
      
      if (length(downstream) > 0) {
        # Get the first (nearest) downstream gene
        downstream <- downstream[which.min(start(downstream))]
        downstream_start <- start(downstream)
        
        # Window 1: Downstream gene's 5' (first `window` bp of gene)
        gene_5prime_start <- downstream_start
        gene_5prime_end <- min(downstream_start + window, end(downstream))
        
        # Window 2: DoG region just BEFORE the gene (last `window` bp before gene)
        dog_before_end <- downstream_start - 1
        dog_before_start <- max(parent_gene_end + 1, downstream_start - window)
        
        # Store the gene name
        if (!is.null(downstream$gene_name)) {
          dogs_dt$downstream_gene[i] <- downstream$gene_name[1]
        } else if (!is.null(downstream$gene_id)) {
          dogs_dt$downstream_gene[i] <- downstream$gene_id[1]
        }
      } else {
        next
      }
    } else {
      # For - strand: 5' is at the END of the gene coordinates
      downstream <- chr_genes[end(chr_genes) < parent_gene_start & end(chr_genes) >= dog_start]
      
      if (length(downstream) > 0) {
        downstream <- downstream[which.max(end(downstream))]
        downstream_end <- end(downstream)
        
        # Window 1: Downstream gene's 5' (last `window` bp of gene, since - strand)
        gene_5prime_end <- downstream_end
        gene_5prime_start <- max(start(downstream), downstream_end - window)
        
        # Window 2: DoG region just BEFORE the gene (first `window` bp after gene ends)
        dog_before_start <- downstream_end + 1
        dog_before_end <- min(parent_gene_start - 1, downstream_end + window)
        
        if (!is.null(downstream$gene_name)) {
          dogs_dt$downstream_gene[i] <- downstream$gene_name[1]
        } else if (!is.null(downstream$gene_id)) {
          dogs_dt$downstream_gene[i] <- downstream$gene_id[1]
        }
      } else {
        next
      }
    }
    
    # Calculate coverage in both windows
    if (chr %in% names(cov_rle_list) && !is.null(cov_rle_list[[chr]])) {
      cov <- cov_rle_list[[chr]]
      cov_len <- length(cov)
      
      # Clamp to valid ranges
      gene_5prime_start <- max(1, gene_5prime_start)
      gene_5prime_end <- min(cov_len, gene_5prime_end)
      dog_before_start <- max(1, dog_before_start)
      dog_before_end <- min(cov_len, dog_before_end)
      
      # Calculate mean coverage in each window
      if (gene_5prime_start < gene_5prime_end && dog_before_start < dog_before_end) {
        gene_5prime_cov <- mean(as.numeric(cov[gene_5prime_start:gene_5prime_end]))
        dog_before_cov <- mean(as.numeric(cov[dog_before_start:dog_before_end]))
        
        # Ratio: gene 5' signal / DoG signal just before
        # High ratio (>1) = gene has independent promoter activity
        # Low ratio (<1) = signal drops at gene boundary = readthrough
        if (dog_before_cov > 0) {
          dogs_dt$readin_ratio[i] <- gene_5prime_cov / dog_before_cov
        }
      }
    }
  }
  
  return(dogs_dt)
}
merge_sample_dogs <- function(dogs_list, filter_mode = "longest", 
                               remove_adog_overlaps = TRUE) {
  #' Merge DoG calls from multiple samples into consensus contigs
  #'
  #' @param dogs_list List of data.tables, one per sample
  #' @param filter_mode "longest" or "shortest"
  #' @param remove_adog_overlaps Remove ADoGs overlapping with DoGs
  #' @return List with merged dogs, pogs, adogs, apogs
  #' @export
  
  # Combine all samples
  all_dogs <- rbindlist(dogs_list, fill = TRUE)
  
  if (nrow(all_dogs) == 0) {
    return(list(
      dogs = data.table(),
      pogs = data.table(),
      adogs = data.table(),
      apogs = data.table()
    ))
  }
  
  # Split by type
  dogs <- all_dogs[type == "DOG"]
  pogs <- all_dogs[type == "POG"]
  adogs <- all_dogs[type == "ADOG"]
  apogs <- all_dogs[type == "APOG"]
  
  # Filter each type
  dogs_filt <- filter_dogs_by_length(dogs, filter_mode)
  pogs_filt <- filter_dogs_by_length(pogs, filter_mode)
  adogs_filt <- filter_dogs_by_length(adogs, filter_mode)
  apogs_filt <- filter_dogs_by_length(apogs, filter_mode)
  
  # Remove ADoGs/APoGs overlapping with DoGs
  if (remove_adog_overlaps && nrow(dogs_filt) > 0) {
    adogs_filt <- remove_overlapping_adogs(dogs_filt, adogs_filt)
    apogs_filt <- remove_overlapping_adogs(dogs_filt, apogs_filt)
  }
  
  return(list(
    dogs = dogs_filt,
    pogs = pogs_filt,
    adogs = adogs_filt,
    apogs = apogs_filt
  ))
}
# ══════════════════════════════════════════════════════════════════════════════
# OUTPUT FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════
save_colored_bed <- function(results_df, output_file, result_type) {
  #' Save DoG results as colored BED file for IGV visualization
  #'
  #' BED9 format with RGB colors:
  #'   Local DoG:  0,0,255 (blue)
  #'   Global DoG: 255,0,0 (red)
  #'   PoG:        0,200,0 (green)
  #'   ADoG:       255,165,0 (orange)
  #'   APoG:       128,0,128 (purple)
  #'
  #' @param results_df data.table of results
  #' @param output_file Output BED file path
  #' @param result_type "DOG", "POG", "ADOG", or "APOG"
  
  if (nrow(results_df) == 0) return(invisible(NULL))
  
  # Define colors by type
  colors <- list(
    DOG_local = "0,0,255",      # Blue
    DOG_global = "255,0,0",     # Red
    POG_local = "0,200,0",      # Green
    POG_global = "0,100,0",     # Dark green
    ADOG_local = "255,165,0",   # Orange
    ADOG_global = "255,100,0",  # Dark orange
    APOG_local = "128,0,128",   # Purple
    APOG_global = "75,0,75"     # Dark purple
  )
  
  # Assign colors based on type and global flag
  results_df[, color := ifelse(
    global == TRUE,
    colors[[paste0(result_type, "_global")]],
    colors[[paste0(result_type, "_local")]]
  )]
  
  # Create BED9 format
  # chr, start, end, name, score, strand, thickStart, thickEnd, itemRgb
  bed_df <- results_df[, .(
    chr = chr,
    start = start,
    end = end,
    name = dog_id,
    score = 0,
    strand = strand,
    thickStart = start,
    thickEnd = end,
    itemRgb = color
  )]
  
  # Write with track header
  track_name <- gsub(".bed$", "", basename(output_file))
  track_line <- paste0('track name="', track_name, '" itemRgb="On"')
  
  writeLines(track_line, output_file)
  fwrite(bed_df, output_file, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  
  return(invisible(nrow(results_df)))
}
save_dogcatcher_outputs <- function(dogs_plus, dogs_minus, pogs_plus, pogs_minus,
                                     adogs_plus, adogs_minus, apogs_plus, apogs_minus,
                                     output_dir, sample_name) {
  #' Save all Dogcatcher results: colored BEDs + combined CSV
  #'
  #' Output structure:
  #'   output_dir/
  #'   ├── sample_dogs.bed       # Colored BED for IGV
  #'   ├── sample_pogs.bed
  #'   ├── sample_adogs.bed
  #'   ├── sample_apogs.bed
  #'   └── sample_results.csv    # All data in one file
  #'
  #' @param dogs_plus, dogs_minus, etc. data.tables of results
  #' @param output_dir Output directory
  #' @param sample_name Sample name for output files
  #' @return List with counts of each type saved
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  counts <- list()
  
  # ── Colored BED files ──
  cat("  Saving BED files (colored for IGV)...\n")
  
  # DoGs
  dogs_all <- rbind(dogs_plus, dogs_minus, fill = TRUE)
  if (nrow(dogs_all) > 0) {
    bed_file <- file.path(output_dir, paste0(sample_name, "_dogs.bed"))
    counts$dogs <- save_colored_bed(dogs_all, bed_file, "DOG")
    cat("    ", sample_name, "_dogs.bed: ", counts$dogs, " DoGs\n", sep = "")
  } else {
    counts$dogs <- 0
  }
  
  # PoGs
  pogs_all <- rbind(pogs_plus, pogs_minus, fill = TRUE)
  if (nrow(pogs_all) > 0) {
    bed_file <- file.path(output_dir, paste0(sample_name, "_pogs.bed"))
    counts$pogs <- save_colored_bed(pogs_all, bed_file, "POG")
    cat("    ", sample_name, "_pogs.bed: ", counts$pogs, " PoGs\n", sep = "")
  } else {
    counts$pogs <- 0
  }
  
  # ADoGs
  adogs_all <- rbind(adogs_plus, adogs_minus, fill = TRUE)
  if (nrow(adogs_all) > 0) {
    bed_file <- file.path(output_dir, paste0(sample_name, "_adogs.bed"))
    counts$adogs <- save_colored_bed(adogs_all, bed_file, "ADOG")
    cat("    ", sample_name, "_adogs.bed: ", counts$adogs, " ADoGs\n", sep = "")
  } else {
    counts$adogs <- 0
  }
  
  # APoGs
  apogs_all <- rbind(apogs_plus, apogs_minus, fill = TRUE)
  if (nrow(apogs_all) > 0) {
    bed_file <- file.path(output_dir, paste0(sample_name, "_apogs.bed"))
    counts$apogs <- save_colored_bed(apogs_all, bed_file, "APOG")
    cat("    ", sample_name, "_apogs.bed: ", counts$apogs, " APoGs\n", sep = "")
  } else {
    counts$apogs <- 0
  }
  
  # ── Combined CSV ──
  cat("  Saving combined CSV...\n")
  
  all_results <- rbindlist(list(
    dogs_all, pogs_all, adogs_all, apogs_all
  ), fill = TRUE)
  
  if (nrow(all_results) > 0) {
    # Remove the color column if it exists
    if ("color" %in% names(all_results)) {
      all_results[, color := NULL]
    }
    
    # Add sample name column
    all_results[, sample := sample_name]
    
    # Reorder columns for readability
    col_order <- c("sample", "dog_id", "type", "chr", "start", "end", "strand",
                   "gene_id", "gene_name", "gene_start", "gene_end",
                   "length", "global", "intergenic_length")
    col_order <- col_order[col_order %in% names(all_results)]
    other_cols <- setdiff(names(all_results), col_order)
    setcolorder(all_results, c(col_order, other_cols))
    
    csv_file <- file.path(output_dir, paste0(sample_name, "_results.csv"))
    fwrite(all_results, csv_file, sep = "\t", quote = FALSE)
    cat("    ", sample_name, "_results.csv: ", nrow(all_results), " total regions\n", sep = "")
  }
  
  return(invisible(counts))
}
# ══════════════════════════════════════════════════════════════════════════════
# MAIN FUNCTION
# ══════════════════════════════════════════════════════════════════════════════
run_dogcatcher <- function(bam_file, gtf_file, output_dir, sample_name,
                            threads = 4, window_size = 100, coverage_pct = 0.95,
                            min_dog_length = 200, max_intergenic = 100000,
                            export_windows = FALSE, detector = "sliding_window",
                            min_exon_cov = 3.0, no_normalize = FALSE,
                            bigwig_plus = NULL, bigwig_minus = NULL) {
  #' Run complete Dogcatcher analysis
  #'
  #' @param bam_file Input BAM file (coordinate-sorted, indexed)
  #' @param gtf_file Gene annotation GTF
  #' @param output_dir Output directory
  #' @param sample_name Sample name for output files
  #' @param threads Number of parallel threads
  #' @param window_size Sliding window size (bp)
  #' @param coverage_pct Coverage percentage threshold (0-1)
  #' @param min_dog_length Minimum DoG length to report
  #' @param max_intergenic Maximum intergenic distance to check
  #' @param export_windows If TRUE, save per-window coverage profiles as TSV (for ML/alternative algorithms)
  #' @param detector Detection algorithm name (see DETECTOR_REGISTRY)
  #' @return Summary statistics
  #' @export

  start_time <- Sys.time()

  # Resolve detector function
  detector_fn <- get_detector(detector)

  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("DOGCATCHER R v1.2 (pluggable detectors)\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("Sample:       ", sample_name, "\n")
  if (!is.null(bam_file)) cat("BAM:          ", bam_file, "\n")
  if (!is.null(bigwig_plus)) cat("BigWig+:      ", bigwig_plus, "\n")
  if (!is.null(bigwig_minus)) cat("BigWig-:      ", bigwig_minus, "\n")
  cat("GTF:          ", gtf_file, "\n")
  cat("Output:       ", output_dir, "\n")
  cat("Detector:     ", detector, "\n")
  cat("Threads:      ", threads, "\n")
  cat("Window size:  ", window_size, "bp\n")
  cat("Coverage:     ", coverage_pct * 100, "%\n")
  cat("Min exon cov:", min_exon_cov, "x\n")
  cat("Min DoG len:  ", min_dog_length, "bp\n")
  cat("Max intergen: ", max_intergenic, "bp\n")
  cat("Export windows:", export_windows, "\n")
  cat("────────────────────────────────────────────────────────────────────────────\n\n")
  
  # Create output directory
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 1: Load and flatten GTF
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[1/6] Loading annotation...\n")
  flattened <- flatten_gtf(gtf_file)
  genes_plus <- flattened$plus
  genes_minus <- flattened$minus
  exon_ref_3prime <- flattened$exon_ref_3prime
  exon_ref_5prime <- flattened$exon_ref_5prime
  
  # Get chromosome list
  chromosomes <- unique(c(
    as.character(seqnames(genes_plus)),
    as.character(seqnames(genes_minus))
  ))
  chromosomes <- sort(chromosomes)
  
  cat("  Chromosomes:", paste(chromosomes, collapse = ", "), "\n\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 2: Check input files (BAM or bigWig)
  # ══════════════════════════════════════════════════════════════════════════

  if (!is.null(bigwig_plus)) {
    cat("[2/6] Using bigWig input (skipping BAM check)...\n")
    if (!file.exists(bigwig_plus)) stop("bigWig plus file not found: ", bigwig_plus)
    if (!is.null(bigwig_minus) && !file.exists(bigwig_minus)) {
      stop("bigWig minus file not found: ", bigwig_minus)
    }
    cat("  Plus:  ", bigwig_plus, "\n")
    if (!is.null(bigwig_minus)) cat("  Minus: ", bigwig_minus, "\n")
    cat("\n")
  } else {
    cat("[2/6] Checking BAM file...\n")

    if (!file.exists(bam_file)) {
      stop("BAM file not found: ", bam_file)
    }

    bai_file <- paste0(bam_file, ".bai")
    if (!file.exists(bai_file)) {
      # Try alternative index name
      bai_file <- sub("\\.bam$", ".bai", bam_file)
      if (!file.exists(bai_file)) {
        cat("  Indexing BAM file...\n")
        indexBam(bam_file)
      }
    }
    cat("  BAM file indexed\n")

    # Validate chromosome naming between BAM and GTF
    validate_chromosome_names(bam_file, chromosomes)
    cat("\n")
  }
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 3: Process chromosomes in parallel
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[3/6] Finding DoGs, PoGs, ADoGs, APoGs...\n")
  
  if (threads > 1) {
    # Parallel processing
    cl <- makeCluster(min(threads, length(chromosomes)))

    # Export required objects to cluster
    clusterExport(cl, c(
      "genes_plus", "genes_minus", "bam_file", "window_size",
      "coverage_pct", "min_dog_length", "max_intergenic",
      "detector_fn", "export_windows", "min_exon_cov", "no_normalize",
      "bigwig_plus", "bigwig_minus",
      "exon_ref_3prime", "exon_ref_5prime",
      "process_chromosome", "find_dogs_and_pogs", "find_adogs_and_apogs",
      "calculate_readthrough_length",
      "get_strand_coverage", "get_bigwig_coverage",
      "extract_coverage_profile",
      "detect_sliding_window", "detect_changepoint", "detect_hmm",
      "detect_segmented", "detect_bayesian_changepoint",
      "DETECTOR_REGISTRY", "get_detector"
    ), envir = environment())

    # Load packages on workers
    clusterEvalQ(cl, {
      suppressPackageStartupMessages({
        library(GenomicRanges)
        library(GenomicAlignments)
        library(Rsamtools)
        library(data.table)
      })
    })

    # Process in parallel
    all_results <- parLapply(cl, chromosomes, function(chr) {
      process_chromosome(chr, genes_plus, genes_minus, bam_file,
                        window_size, coverage_pct, min_dog_length, max_intergenic,
                        detector_fn = detector_fn, export_windows = export_windows,
                        min_exon_cov = min_exon_cov, no_normalize = no_normalize,
                        exon_ref = exon_ref_3prime, exon_ref_5prime = exon_ref_5prime,
                        bigwig_plus = bigwig_plus, bigwig_minus = bigwig_minus)
    })

    stopCluster(cl)
  } else {
    # Sequential processing
    all_results <- lapply(chromosomes, function(chr) {
      process_chromosome(chr, genes_plus, genes_minus, bam_file,
                        window_size, coverage_pct, min_dog_length, max_intergenic,
                        detector_fn = detector_fn, export_windows = export_windows,
                        min_exon_cov = min_exon_cov, no_normalize = no_normalize,
                        exon_ref = exon_ref_3prime, exon_ref_5prime = exon_ref_5prime,
                        bigwig_plus = bigwig_plus, bigwig_minus = bigwig_minus)
    })
  }
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 4: Combine and merge consecutive globals
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("\n[4/5] Combining results and merging consecutive globals...\n")
  
  # Combine all results
  dogs_plus <- rbindlist(lapply(all_results, function(x) x$dogs_plus))
  pogs_plus <- rbindlist(lapply(all_results, function(x) x$pogs_plus))
  dogs_minus <- rbindlist(lapply(all_results, function(x) x$dogs_minus))
  pogs_minus <- rbindlist(lapply(all_results, function(x) x$pogs_minus))
  adogs_plus <- rbindlist(lapply(all_results, function(x) x$adogs_plus))
  apogs_plus <- rbindlist(lapply(all_results, function(x) x$apogs_plus))
  adogs_minus <- rbindlist(lapply(all_results, function(x) x$adogs_minus))
  apogs_minus <- rbindlist(lapply(all_results, function(x) x$apogs_minus))
  
  # Merge consecutive global DoGs
  # When global DoG from gene A runs through gene B, gene B shouldn't have its own DoG
  pre_merge_dogs <- nrow(dogs_plus) + nrow(dogs_minus)
  
  dogs_all <- rbind(dogs_plus, dogs_minus, fill = TRUE)
  if (nrow(dogs_all) > 0) {
    dogs_all <- merge_consecutive_globals(dogs_all)
    dogs_plus <- dogs_all[strand == "+"]
    dogs_minus <- dogs_all[strand == "-"]
  }
  
  post_merge_dogs <- nrow(dogs_plus) + nrow(dogs_minus)
  if (pre_merge_dogs != post_merge_dogs) {
    cat("  Merged consecutive globals: ", pre_merge_dogs, " -> ", post_merge_dogs, " DoGs\n", sep = "")
  }
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 4b: Save window profiles (if requested)
  # ══════════════════════════════════════════════════════════════════════════

  if (export_windows) {
    cat("\n  Saving window coverage profiles...\n")
    all_profiles <- unlist(lapply(all_results, function(x) x$profiles), recursive = FALSE)
    if (length(all_profiles) > 0) {
      profiles_dt <- rbindlist(all_profiles, fill = TRUE)
      profiles_file <- file.path(output_dir, paste0(sample_name, "_window_profiles.tsv.gz"))
      fwrite(profiles_dt, profiles_file, sep = "\t", quote = FALSE, compress = "gzip")
      cat("    ", sample_name, "_window_profiles.tsv.gz: ",
          nrow(profiles_dt), " windows across ", length(all_profiles), " genes\n", sep = "")
    }
  }

  # ══════════════════════════════════════════════════════════════════════════
  # Step 5: Save outputs (colored BEDs + combined CSV)
  # ══════════════════════════════════════════════════════════════════════════

  cat("\n[5/5] Saving outputs...\n")
  
  save_dogcatcher_outputs(
    dogs_plus, dogs_minus, pogs_plus, pogs_minus,
    adogs_plus, adogs_minus, apogs_plus, apogs_minus,
    output_dir, sample_name
  )
  
  # ══════════════════════════════════════════════════════════════════════════
  # Summary
  # ══════════════════════════════════════════════════════════════════════════
  
  elapsed <- difftime(Sys.time(), start_time, units = "secs")
  
  total_dogs <- nrow(dogs_plus) + nrow(dogs_minus)
  total_pogs <- nrow(pogs_plus) + nrow(pogs_minus)
  total_adogs <- nrow(adogs_plus) + nrow(adogs_minus)
  total_apogs <- nrow(apogs_plus) + nrow(apogs_minus)
  
  # Count local vs global
  all_dogs <- rbind(dogs_plus, dogs_minus)
  n_global <- if (nrow(all_dogs) > 0) sum(all_dogs$global == TRUE, na.rm = TRUE) else 0
  n_local <- total_dogs - n_global
  
  cat("\n════════════════════════════════════════════════════════════════════════════\n")
  cat("COMPLETE - Finished in", round(elapsed, 1), "seconds\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("\nResults:\n")
  cat("  DoGs  (3' sense):      ", total_dogs, " (", n_local, " local, ", n_global, " global)\n", sep = "")
  cat("  PoGs  (5' sense):      ", total_pogs, "\n", sep = "")
  cat("  ADoGs (3' antisense):  ", total_adogs, "\n", sep = "")
  cat("  APoGs (5' antisense):  ", total_apogs, "\n", sep = "")
  cat("\nOutput files:\n")
  cat("  ", sample_name, "_dogs.bed    - DoGs colored by type (blue=local, red=global)\n", sep = "")
  cat("  ", sample_name, "_pogs.bed    - PoGs (green)\n", sep = "")
  cat("  ", sample_name, "_adogs.bed   - Antisense DoGs (orange)\n", sep = "")
  cat("  ", sample_name, "_apogs.bed   - Antisense PoGs (purple)\n", sep = "")
  cat("  ", sample_name, "_results.csv - All data combined\n", sep = "")
  
  # Return summary
  return(list(
    sample = sample_name,
    total_dogs = total_dogs,
    total_pogs = total_pogs,
    total_adogs = total_adogs,
    total_apogs = total_apogs,
    dogs_local = n_local,
    dogs_global = n_global,
    elapsed_seconds = as.numeric(elapsed)
  ))
}
# ══════════════════════════════════════════════════════════════════════════════
# LONG-READ MODE — Read endpoint-based DoG detection
# ══════════════════════════════════════════════════════════════════════════════
#
# Each long read IS a transcript. A read that starts inside a gene body and
# extends past the TES is direct evidence of readthrough transcription.
# No coverage windows or detectors needed — the read endpoints ARE the truth.
#
# Reports per gene: max_extension, median_extension, n_reads, rt_fraction,
# and all individual read endpoint distances.
# ══════════════════════════════════════════════════════════════════════════════

run_dogcatcher_longread <- function(bam_file, gtf_file, output_dir, sample_name,
                                     threads = 4, min_dog_length = 4000,
                                     max_intergenic = 100000, platform = "auto",
                                     min_reads = 2, min_extension = 200) {

  start_time <- Sys.time()

  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("DOGCATCHER — LONG-READ MODE\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("Sample:        ", sample_name, "\n")
  cat("BAM:           ", bam_file, "\n")
  cat("GTF:           ", gtf_file, "\n")
  cat("Platform:      ", platform, "\n")
  cat("Min extension: ", min_extension, "bp\n")
  cat("Min reads:     ", min_reads, "\n")
  cat("Min DoG length:", min_dog_length, "bp\n")
  cat("────────────────────────────────────────────────────────────────────────────\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # ── Step 1: Flatten GTF (same as short-read mode) ─────────────────────
  cat("[1/4] Loading and flattening annotation...\n")
  flattened <- flatten_gtf(gtf_file)
  genes_plus <- flattened$plus
  genes_minus <- flattened$minus

  # Combine into single GRanges
  all_genes <- c(genes_plus, genes_minus)
  cat("  Total genes after flattening:", length(all_genes), "\n\n")

  # ── Step 2: Load long-read alignments ──────────────────────────────────
  cat("[2/4] Loading long-read alignments...\n")
  param <- ScanBamParam(
    flag = scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE),
    what = c("qname", "mapq")
  )
  ga <- readGAlignments(bam_file, param = param, use.names = TRUE)
  cat("  Loaded", length(ga), "primary alignments\n")

  # Auto-detect platform
  if (platform == "auto") {
    rl <- qwidth(ga)
    median_rl <- median(rl, na.rm = TRUE)
    platform <- if (!is.na(median_rl) && median_rl > 5000) "pacbio" else "ont"
    cat("  Auto-detected platform:", platform, "(median read length:", median_rl, "bp)\n")
  }

  # MAPQ filter
  mapq_threshold <- if (platform == "pacbio") 20 else 5
  ga <- ga[mcols(ga)$mapq >= mapq_threshold]
  cat("  After MAPQ >=", mapq_threshold, "filter:", length(ga), "alignments\n\n")

  # ── Step 3: Find readthrough reads per gene ────────────────────────────
  cat("[3/4] Finding readthrough reads...\n")

  ga_strand <- as.character(strand(ga))
  ga_start <- start(ga)
  ga_end <- end(ga)

  gene_strand_vec <- as.character(strand(all_genes))
  gene_start_vec <- start(all_genes)
  gene_end_vec <- end(all_genes)
  gene_id_vec <- all_genes$gene_id
  gene_name_vec <- if (!is.null(all_genes$gene_name)) all_genes$gene_name else gene_id_vec

  # TES per gene
  tes_vec <- ifelse(gene_strand_vec == "+", gene_end_vec, gene_start_vec)

  # Bulk overlap query
  cat("  Computing gene-read overlaps...\n")
  olaps <- findOverlaps(all_genes, ga)
  gene_hits <- queryHits(olaps)
  read_hits <- subjectHits(olaps)

  # Same-strand filter
  same_strand <- gene_strand_vec[gene_hits] == ga_strand[read_hits]
  gene_hits <- gene_hits[same_strand]
  read_hits <- read_hits[same_strand]
  cat("  Same-strand overlaps:", length(gene_hits), "\n")

  # 5' origin filter: read must start inside gene body
  read_5prime <- ifelse(ga_strand[read_hits] == "+", ga_start[read_hits], ga_end[read_hits])
  origin_in_gene <- read_5prime >= gene_start_vec[gene_hits] & read_5prime <= gene_end_vec[gene_hits]
  n_before <- length(gene_hits)
  gene_hits <- gene_hits[origin_in_gene]
  read_hits <- read_hits[origin_in_gene]
  cat("  After 5' origin filter:", length(gene_hits),
      "(removed", n_before - length(gene_hits), ")\n")

  # Compute extensions
  extensions <- ifelse(
    gene_strand_vec[gene_hits] == "+",
    ga_end[read_hits] - tes_vec[gene_hits],
    tes_vec[gene_hits] - ga_start[read_hits]
  )

  # Filter to readthrough reads
  rt_mask <- extensions >= min_extension
  rt_gene_hits <- gene_hits[rt_mask]
  rt_extensions <- extensions[rt_mask]
  cat("  Readthrough read-gene pairs (>=", min_extension, "bp):", sum(rt_mask), "\n")

  # Total reads per gene (for rt_fraction)
  total_per_gene <- tabulate(gene_hits, nbins = length(all_genes))

  # ── Build per-gene results ─────────────────────────────────────────────
  if (length(rt_gene_hits) > 0) {
    rt_dt <- data.table(gene_idx = rt_gene_hits, extension = rt_extensions)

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
      chr = as.character(seqnames(all_genes))[gene_idx],
      strand = gene_strand_vec[gene_idx],
      tes = tes_vec[gene_idx],
      gene_start = gene_start_vec[gene_idx],
      gene_end = gene_end_vec[gene_idx],
      n_reads_total = total_per_gene[gene_idx]
    )]
    gene_summary[, rt_fraction := n_reads_readthrough / n_reads_total]

    # Filter by min_reads and min_dog_length
    dogs <- gene_summary[n_reads_readthrough >= min_reads & max_extension >= min_dog_length]
  } else {
    dogs <- data.table()
  }

  n_dogs <- nrow(dogs)
  cat("  DoGs found (>=", min_reads, "reads, >=", min_dog_length, "bp):", n_dogs, "\n\n")

  # ── Step 4: Save outputs ───────────────────────────────────────────────
  cat("[4/4] Saving outputs...\n")

  if (n_dogs > 0) {
    # Results CSV (matches short-read format where possible)
    results_dt <- dogs[, .(
      sample = sample_name,
      dog_id = paste0("DOG_", gene_name),
      type = "DOG",
      chr, strand, gene_id, gene_name, gene_start, gene_end,
      start = ifelse(strand == "+", tes, tes - max_extension),
      end = ifelse(strand == "+", tes + max_extension, tes),
      length = max_extension,
      median_length = median_extension,
      n_reads_readthrough,
      n_reads_total,
      rt_fraction = round(rt_fraction, 4),
      extensions_all
    )]

    results_file <- file.path(output_dir, paste0(sample_name, "_results.csv"))
    fwrite(results_dt, results_file, sep = "\t")
    cat("  ", results_file, ":", n_dogs, "DoGs\n")

    # BED file for IGV
    bed_dt <- results_dt[, .(
      chr, start, end,
      name = paste0(gene_name, "_DoG_", length, "bp"),
      score = pmin(n_reads_readthrough * 10, 1000),
      strand
    )]
    bed_file <- file.path(output_dir, paste0(sample_name, "_dogs.bed"))
    fwrite(bed_dt, bed_file, sep = "\t", col.names = FALSE)
    cat("  ", bed_file, ":", n_dogs, "DoGs\n")

    # Full truth table (all genes with readthrough, no min_dog_length filter)
    if (nrow(gene_summary) > 0) {
      truth_dt <- gene_summary[n_reads_readthrough >= min_reads, .(
        gene_id, gene_name, chr, strand, tes, gene_start, gene_end,
        n_reads_total, n_reads_readthrough, rt_fraction = round(rt_fraction, 4),
        max_extension, median_extension, mean_extension, extensions_all
      )]
      truth_file <- file.path(output_dir, paste0(sample_name, "_truth_all.tsv.gz"))
      fwrite(truth_dt, truth_file, sep = "\t", compress = "gzip")
      cat("  ", truth_file, ":", nrow(truth_dt), "genes with readthrough\n")
    }
  }

  elapsed <- difftime(Sys.time(), start_time, units = "secs")

  cat("\n════════════════════════════════════════════════════════════════════════════\n")
  cat("COMPLETE —", round(as.numeric(elapsed), 1), "seconds\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("  DoGs (>=", min_dog_length, "bp):", n_dogs, "\n")
  if (n_dogs > 0) {
    cat("  Median DoG length:", median(dogs$max_extension), "bp (max)\n")
    cat("  Median DoG length:", median(dogs$median_extension), "bp (median)\n")
    cat("  Median RT fraction:", round(median(dogs$rt_fraction), 3), "\n")
  }

  return(invisible(list(
    n_dogs = n_dogs,
    elapsed_seconds = as.numeric(elapsed)
  )))
}

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE EXECUTION
# ══════════════════════════════════════════════════════════════════════════════
if (!interactive()) {
  # Parse arguments
  opt <- parse_args(OptionParser(option_list = option_list))
  
  # Validate required arguments
  if (is.null(opt$bam) && is.null(opt$bigwig_plus)) {
    stop("Either --bam or --bigwig_plus/--bigwig_minus is required")
  }
  if (is.null(opt$gtf)) {
    stop("--gtf is required")
  }
  if (is.null(opt$sample_name)) {
    # Derive from BAM or bigWig filename
    if (!is.null(opt$bam)) {
      opt$sample_name <- tools::file_path_sans_ext(basename(opt$bam))
    } else {
      opt$sample_name <- sub("_plus\\.bw$", "", basename(opt$bigwig_plus))
    }
  }
  
  # Dispatch by mode
  if (opt$mode == "longread") {
    run_dogcatcher_longread(
      bam_file = opt$bam,
      gtf_file = opt$gtf,
      output_dir = opt$output_dir,
      sample_name = opt$sample_name,
      threads = opt$threads,
      min_dog_length = opt$min_dog_length,
      max_intergenic = opt$max_intergenic,
      platform = opt$platform,
      min_reads = opt$min_reads,
      min_extension = opt$min_extension
    )
  } else {
    run_dogcatcher(
      bam_file = opt$bam,
      gtf_file = opt$gtf,
      output_dir = opt$output_dir,
      sample_name = opt$sample_name,
      threads = opt$threads,
      window_size = opt$window_size,
      coverage_pct = opt$coverage_pct,
      min_dog_length = opt$min_dog_length,
      max_intergenic = opt$max_intergenic,
      export_windows = opt$export_windows,
      detector = opt$detector,
      min_exon_cov = opt$min_exon_cov,
      no_normalize = opt$no_normalize,
      bigwig_plus = opt$bigwig_plus,
      bigwig_minus = opt$bigwig_minus
    )
  }
}