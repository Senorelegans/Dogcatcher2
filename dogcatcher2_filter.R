#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER FILTER
#
# Merges DoG calls across samples and creates consensus contigs
#
# Steps:
#   1. Load _results.csv files from all samples
#   2. Filter by min_samples (DoG must appear in N samples)
#   3. Keep longest (or shortest) per gene
#   4. Remove ADoGs that overlap with DoGs
#   5. PolyA site handling: annotate (default) or remove
#   6. Output consensus contigs (colored BEDs + CSV + GTF)
#
# Usage:
#   # Default: annotate polyA sites as columns (keeps all regions)
#   Rscript dogcatcher_filter.R \
#     --input_dir dogcatcher_out \
#     --output_dir dogcatcher_consensus \
#     --organism hg38
#
#   # Remove regions with polyA sites (legacy behavior)
#   Rscript dogcatcher_filter.R \
#     --input_dir dogcatcher_out \
#     --output_dir dogcatcher_consensus \
#     --polya_mode remove
#
#   # With custom polyA file (e.g. PolyASite 2.0 intergenic sites)
#   Rscript dogcatcher_filter.R \
#     --input_dir dogcatcher_out \
#     --output_dir dogcatcher_consensus \
#     --polya_db my_polya_sites.bed
#
#   # Skip polyA step
#   Rscript dogcatcher_filter.R \
#     --input_dir dogcatcher_out \
#     --output_dir dogcatcher_consensus \
#     --polya_mode skip
#
#   # Modes: annotate (default), remove, skip
#
# Input format (from dogcatcher.R):
#   input_dir/
#   ├── sample1_results.csv
#   ├── sample1_dogs.bed
#   ├── sample2_results.csv
#   └── ...
#
# Output format:
#   output_dir/
#   ├── consensus_dogs.bed      # Colored BED for IGV
#   ├── consensus_pogs.bed
#   ├── consensus_adogs.bed
#   ├── consensus_apogs.bed
#   ├── consensus_results.csv   # All data combined
#   └── consensus_dogs.gtf      # For featureCounts/Rsubread
#
# ══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(data.table)
  library(optparse)
})
# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════
option_list <- list(
  make_option(c("-i", "--input_dir"), type = "character", default = ".",
              help = "Directory containing dogcatcher _results.csv files [default: .]"),
  make_option(c("-o", "--output_dir"), type = "character", default = "dogcatcher_consensus",
              help = "Output directory [default: dogcatcher_consensus]"),
  make_option(c("-f", "--filter"), type = "character", default = "longest",
              help = "Filter mode: 'longest' or 'shortest' [default: longest]"),
  make_option(c("--min_samples"), type = "integer", default = 1,
              help = "Minimum samples a DoG must appear in [default: 1]"),
  make_option(c("--prefix"), type = "character", default = "consensus",
              help = "Output file prefix [default: consensus]"),
  
  # PolyA options
  make_option(c("--organism"), type = "character", default = "hg38",
              help = "Genome build: hg38, mm39, or other [default: hg38]"),
  make_option(c("--polya_db"), type = "character", default = NULL,
              help = "Custom PolyA file (overrides auto-download)"),
  make_option(c("--polya_mode"), type = "character", default = "annotate",
              help = "PolyA handling: 'annotate' (keep all, add columns), 'remove' (filter out), or 'skip' [default: annotate]"),
  make_option(c("--polyaexport"), type = "character", default = NULL,
              help = "PolyASite 2.0 BED file (intergenic/downstream sites) for dsRNA export prediction. Separate from GENCODE polyA.")
)
# ══════════════════════════════════════════════════════════════════════════════
# COLOR DEFINITIONS (match dogcatcher.R)
# ══════════════════════════════════════════════════════════════════════════════
COLORS <- list(
  DOG_local = "0,0,255",      # Blue
  DOG_global = "255,0,0",     # Red
  POG_local = "0,200,0",      # Green
  POG_global = "0,100,0",     # Dark green
  ADOG_local = "255,165,0",   # Orange
  ADOG_global = "255,100,0",  # Dark orange
  APOG_local = "128,0,128",   # Purple
  APOG_global = "75,0,75"     # Dark purple
)
# ══════════════════════════════════════════════════════════════════════════════
# POLYA LOADING AND FILTERING
# ══════════════════════════════════════════════════════════════════════════════
load_polya_db <- function(polya_file = NULL, organism = "hg38",
                          auto_download = TRUE, cache_dir = "~/.dogcatcher") {
  #' Load GENCODE polyA annotations
  #'
  #' Downloads polyA annotations matched to the genome build.
  #' IMPORTANT: polyA coordinates must match your GTF/BAM genome build!
  #'
  #' Supported builds:
  #'   hg38 (GRCh38) - GENCODE v46 human polyA sites
  #'   mm39 (GRCm39) - GENCODE vM35 mouse polyA sites
  #'
  #' @param polya_file Path to custom polyA file (optional, overrides auto-download)
  #' @param organism Genome build: "hg38", "mm39", or "other"
  #' @param auto_download If TRUE and no file provided, download GENCODE polyA
  #' @param cache_dir Directory to cache downloaded files
  #' @return GRanges of polyA sites
  
  # Expand path
  cache_dir <- path.expand(cache_dir)
  
  # If custom file provided, use it
  if (!is.null(polya_file) && file.exists(polya_file)) {
    cat("  Using custom polyA file:", polya_file, "\n")
  } else if (auto_download) {
    
    # GENCODE polyA annotations (literature standard for DOG calling)
    polya_urls <- list(
      hg38 = list(
        url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.polyAs.gff3.gz",
        file = "gencode.v46.polyAs.hg38.gff3.gz",
        desc = "GENCODE v46 (GRCh38/hg38)"
      ),
      mm39 = list(
        url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M35/gencode.vM35.polyAs.gff3.gz",
        file = "gencode.vM35.polyAs.mm39.gff3.gz",
        desc = "GENCODE vM35 (GRCm39/mm39)"
      )
    )
    
    # Check if genome build is supported
    organism <- tolower(organism)
    
    if (organism %in% names(polya_urls)) {
      cached_file <- file.path(cache_dir, polya_urls[[organism]]$file)
      
      if (file.exists(cached_file)) {
        cat("  Using cached polyA annotations:", polya_urls[[organism]]$desc, "\n")
        polya_file <- cached_file
      } else {
        cat("  Downloading polyA annotations:", polya_urls[[organism]]$desc, "...\n")
        
        # Create cache directory
        dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
        
        tryCatch({
          download.file(polya_urls[[organism]]$url, cached_file, mode = "wb", quiet = TRUE)
          cat("  Downloaded to:", cached_file, "\n")
          polya_file <- cached_file
        }, error = function(e) {
          warning("Could not download polyA annotations: ", e$message)
          cat("  Continuing without polyA filter\n")
          return(GRanges())
        })
      }
    } else {
      # Unsupported genome build
      cat("
================================================================================
WARNING: PolyA auto-download not available for '", organism, "'
================================================================================
Supported genome builds:
  hg38 - Human GRCh38 (GENCODE v46)
  mm39 - Mouse GRCm39 (GENCODE vM35)
Options:
  1. Provide custom polyA file with --polya_db
  2. Use --no_polya_filter to skip filtering
Skipping polyA filter for now.
================================================================================
", sep = "")
      return(GRanges())
    }
  } else {
    cat("  No polyA file provided, skipping polyA filter\n")
    return(GRanges())
  }
  
  if (is.null(polya_file) || !file.exists(polya_file)) {
    return(GRanges())
  }
  
  # Detect format and load
  cat("  Loading polyA sites from:", basename(polya_file), "\n")
  
  if (grepl("\\.gff3?(\\.gz)?$", polya_file, ignore.case = TRUE)) {
    # GENCODE GFF3 format
    polya <- tryCatch({
      import(polya_file)
    }, error = function(e) {
      warning("Could not parse GFF3: ", e$message)
      return(GRanges())
    })
  } else if (grepl("\\.bed(\\.gz)?$", polya_file, ignore.case = TRUE)) {
    # BED format
    polya <- tryCatch({
      import(polya_file, format = "BED")
    }, error = function(e) {
      warning("Could not parse BED: ", e$message)
      return(GRanges())
    })
  } else {
    # Try PolyA_DB tab-separated format
    polya_df <- tryCatch({
      fread(polya_file)
    }, error = function(e) {
      warning("Could not read file: ", e$message)
      return(data.table())
    })
    
    if (nrow(polya_df) == 0) return(GRanges())
    
    # Try to detect columns
    if ("chrom" %in% names(polya_df) && "position" %in% names(polya_df)) {
      polya <- GRanges(
        seqnames = polya_df$chrom,
        ranges = IRanges(start = polya_df$position, width = 1),
        strand = if ("strand" %in% names(polya_df)) polya_df$strand else "*"
      )
    } else if (ncol(polya_df) >= 3) {
      # Assume BED-like: chr, start, end
      polya <- GRanges(
        seqnames = polya_df[[1]],
        ranges = IRanges(start = as.integer(polya_df[[2]]), 
                        end = as.integer(polya_df[[3]]))
      )
    } else {
      warning("Unrecognized polyA file format")
      return(GRanges())
    }
  }
  
  cat("  Loaded", length(polya), "polyA sites\n")
  return(polya)
}

annotate_polya_sites <- function(df, polya_gr) {
  #' Annotate DoGs with polyA site overlap
  #'
  #' Adds columns indicating whether a DoG region contains known polyA sites.
  #' Regions with downstream polyA sites may represent extended isoforms
  #' (alternative polyadenylation) rather than true readthrough. These are
  #' retained because they are biologically relevant: a transcript using a
  #' distal polyA site still traverses intervening TEs and can form dsRNA
  #' that gets exported to the cytoplasm.
  #'
  #' @param df data.table of DoG regions
  #' @param polya_gr GRanges of known polyA sites (from PolyA_DB, GENCODE, or PolyASite)
  #' @return data.table with added columns: has_polya, n_polya_sites, nearest_polya_dist

  if (nrow(df) == 0) {
    df[, has_polya := logical(0)]
    df[, n_polya_sites := integer(0)]
    df[, nearest_polya_dist := numeric(0)]
    return(df)
  }

  if (length(polya_gr) == 0) {
    df[, has_polya := FALSE]
    df[, n_polya_sites := 0L]
    df[, nearest_polya_dist := NA_real_]
    return(df)
  }

  # Create GRanges from DoGs
  dogs_gr <- GRanges(
    seqnames = df$chr,
    ranges = IRanges(start = df$start, end = df$end)
  )

  # Annotate: does this region contain polyA sites?
  has_polya <- overlapsAny(dogs_gr, polya_gr)

  # Count how many polyA sites overlap each region
  overlaps <- countOverlaps(dogs_gr, polya_gr)

  # Distance to nearest polyA site from region start
  nearest_idx <- nearest(dogs_gr, polya_gr)
  nearest_dist <- ifelse(
    is.na(nearest_idx), NA_real_,
    as.numeric(distance(dogs_gr, polya_gr[nearest_idx]))
  )

  df[, has_polya := has_polya]
  df[, n_polya_sites := as.integer(overlaps)]
  df[, nearest_polya_dist := nearest_dist]

  n_with <- sum(has_polya)
  cat("  Annotated", n_with, "of", nrow(df), "regions with polyA sites\n")

  return(df)
}

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════
load_all_results <- function(input_dir) {
  #' Load all _results.csv files from input directory
  #'
  #' @param input_dir Directory containing dogcatcher output
  #' @return Combined data.table with all results
  
  # Find all results files
  csv_files <- list.files(input_dir, pattern = "_results\\.csv$", 
                          full.names = TRUE, recursive = TRUE)
  
  if (length(csv_files) == 0) {
    stop("No _results.csv files found in: ", input_dir)
  }
  
  cat("  Found", length(csv_files), "sample result files\n")
  
  # Load and combine
  all_data <- rbindlist(lapply(csv_files, function(f) {
    df <- fread(f)
    # Ensure sample column exists
    if (!"sample" %in% names(df)) {
      # Extract sample name from filename
      df$sample <- gsub("_results\\.csv$", "", basename(f))
    }
    return(df)
  }), fill = TRUE)
  
  cat("  Loaded", nrow(all_data), "total regions from", 
      length(unique(all_data$sample)), "samples\n")
  
  return(all_data)
}

count_samples_per_gene <- function(df) {
  #' Count how many samples each gene appears in
  #'
  #' @param df data.table with sample and gene_name columns
  #' @return data.table with n_samples column added
  
  if (nrow(df) == 0) return(df)
  
  # Count samples per gene per type
  sample_counts <- df[, .(n_samples = uniqueN(sample)), by = .(gene_name, type)]
  
  # Merge back
  df <- merge(df, sample_counts, by = c("gene_name", "type"), all.x = TRUE)
  
  return(df)
}

filter_by_min_samples <- function(df, min_samples) {
  #' Filter to genes appearing in minimum number of samples
  #'
  #' @param df data.table with n_samples column
  #' @param min_samples Minimum sample count required
  #' @return Filtered data.table
  
  if (nrow(df) == 0 || min_samples <= 1) return(df)
  
  before <- nrow(df)
  df <- df[n_samples >= min_samples]
  after <- nrow(df)
  
  cat("  Filtered from", before, "to", after, "regions (min_samples =", min_samples, ")\n")
  
  return(df)
}

filter_by_length <- function(df, filter_mode = "longest") {
  #' Keep longest or shortest DoG per gene (within each type)
  #'
  #' @param df data.table of results
  #' @param filter_mode "longest" or "shortest"
  #' @return Filtered data.table with one region per gene per type
  
  if (nrow(df) == 0) return(df)
  
  before <- nrow(df)
  
  # Sort by length
  if (filter_mode == "longest") {
    df <- df[order(-length)]
  } else {
    df <- df[order(length)]
  }
  
  # Keep first (longest/shortest) per gene per type
  df <- df[!duplicated(paste(gene_name, type, sep = "_"))]
  
  after <- nrow(df)
  cat("  Kept", filter_mode, "per gene:", before, "→", after, "regions\n")
  
  return(df)
}

remove_overlapping_adogs <- function(df) {
  #' Remove ADoGs/APoGs that overlap with DoGs/PoGs
  #'
  #' @param df data.table with all result types
  #' @return data.table with overlapping antisense removed
  
  # Separate sense and antisense
  sense <- df[type %in% c("DOG", "POG")]
  antisense <- df[type %in% c("ADOG", "APOG")]
  
  if (nrow(sense) == 0 || nrow(antisense) == 0) {
    return(df)
  }
  
  # Create GRanges
  sense_gr <- GRanges(
    seqnames = sense$chr,
    ranges = IRanges(start = sense$start, end = sense$end),
    strand = sense$strand
  )
  
  antisense_gr <- GRanges(
    seqnames = antisense$chr,
    ranges = IRanges(start = antisense$start, end = antisense$end),
    strand = antisense$strand
  )
  
  # Find overlaps (ignore strand - we want any overlap)
  overlaps <- overlapsAny(antisense_gr, sense_gr, ignore.strand = TRUE)
  
  n_removed <- sum(overlaps)
  cat("  Removed", n_removed, "antisense regions overlapping sense regions\n")
  
  # Keep non-overlapping antisense
  antisense_clean <- antisense[!overlaps]
  
  # Combine back
  result <- rbind(sense, antisense_clean, fill = TRUE)
  
  return(result)
}

save_colored_bed <- function(df, output_file, result_type) {
  #' Save results as colored BED9 file
  #'
  #' @param df data.table of results
  #' @param output_file Output file path
  #' @param result_type "DOG", "POG", "ADOG", or "APOG"
  #' @return Number of regions saved
  
  if (nrow(df) == 0) return(0)
  
  # Assign colors based on global flag
  df[, color := ifelse(
    global == TRUE,
    COLORS[[paste0(result_type, "_global")]],
    COLORS[[paste0(result_type, "_local")]]
  )]
  
  # Create BED9
  bed <- df[, .(
    chr,
    start = start - 1,  # BED is 0-based
    end = end,
    name = dog_id,
    score = 0,
    strand,
    thickStart = start - 1,
    thickEnd = end,
    itemRgb = color
  )]
  
  # Write with track header
  track_line <- paste0('track name="', result_type, '_consensus" itemRgb="On"')
  writeLines(track_line, output_file)
  fwrite(bed, output_file, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  
  return(nrow(bed))
}

save_gtf <- function(df, output_file) {
  #' Save results as GTF for featureCounts/Rsubread
  #'
  #' Uses dog_id as the gene_id attribute for DESeq2 compatibility
  #'
  #' @param df data.table of results
  #' @param output_file Output file path
  #' @return Number of regions saved
  
  if (nrow(df) == 0) return(0)
  
  gtf <- df[, .(
    seqname = chr,
    source = "dogcatcher",
    feature = "gene",
    start = start,
    end = end,
    score = ".",
    strand = strand,
    frame = ".",
    attribute = paste0(
      'gene_id "', dog_id, '"; ',
      'gene_name "', dog_id, '"; ',
      'parent_gene "', gene_name, '"; ',
      'parent_gene_id "', gene_id, '"; ',
      'type "', type, '"; ',
      'global "', tolower(as.character(global)), '";'
    )
  )]
  
  fwrite(gtf, output_file, sep = "\t", col.names = FALSE, quote = FALSE)
  
  return(nrow(gtf))
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════
main <- function() {
  
  opt <- parse_args(OptionParser(option_list = option_list))
  
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("DOGCATCHER FILTER\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("Input:       ", opt$input_dir, "\n")
  cat("Output:      ", opt$output_dir, "\n")
  cat("Filter:      ", opt$filter, "\n")
  cat("Min samples: ", opt$min_samples, "\n")
  cat("Prefix:      ", opt$prefix, "\n")
  cat("Organism:    ", opt$organism, "\n")
  cat("PolyA mode:", opt$polya_mode, "\n")
  cat("────────────────────────────────────────────────────────────────────────────\n\n")
  
  # Create output directory
  dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 1: Load all results
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[1/6] Loading results...\n")
  all_results <- load_all_results(opt$input_dir)
  
  # Show summary by type
  type_summary <- all_results[, .N, by = type]
  cat("\n  By type:\n")
  for (i in seq_len(nrow(type_summary))) {
    cat("    ", type_summary$type[i], ": ", type_summary$N[i], "\n", sep = "")
  }
  cat("\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 2: Count samples per gene
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[2/6] Counting sample occurrences...\n")
  all_results <- count_samples_per_gene(all_results)
  
  # Show distribution
  sample_dist <- all_results[, .N, by = n_samples][order(n_samples)]
  cat("  Sample count distribution:\n")
  for (i in seq_len(min(10, nrow(sample_dist)))) {
    cat("    ", sample_dist$n_samples[i], " samples: ", sample_dist$N[i], " regions\n", sep = "")
  }
  cat("\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 3: Filter by min_samples
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[3/6] Filtering by min_samples...\n")
  filtered <- filter_by_min_samples(all_results, opt$min_samples)
  cat("\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 4: Keep longest/shortest per gene
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[4/6] Filtering to", opt$filter, "per gene...\n")
  consensus <- filter_by_length(filtered, opt$filter)
  
  # Remove overlapping antisense
  consensus <- remove_overlapping_adogs(consensus)
  cat("\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 5: PolyA site handling (annotate or remove)
  # ══════════════════════════════════════════════════════════════════════════

  polya_mode <- opt$polya_mode

  if (polya_mode != "skip") {
    cat("[5/6] PolyA sites (mode:", polya_mode, ")...\n")

    # Load polyA sites
    polya_gr <- load_polya_db(
      polya_file = opt$polya_db,
      organism = opt$organism,
      auto_download = is.null(opt$polya_db)
    )

    if (length(polya_gr) > 0) {
      # Always annotate first
      consensus <- annotate_polya_sites(consensus, polya_gr)

      # If remove mode, filter out regions with polyA sites after annotating
      if (polya_mode == "remove") {
        before_polya <- nrow(consensus)
        consensus <- consensus[has_polya == FALSE]
        after_polya <- nrow(consensus)
        cat("  Removed", before_polya - after_polya, "regions containing polyA sites\n")
        cat("  Total after polyA removal:", after_polya, "\n")
      }
    }
  } else {
    cat("[5/6] Skipping polyA step (--polya_mode skip)\n")
  }
  cat("\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 6: Save outputs
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[6/6] Saving consensus contigs...\n")
  
  # Split by type
  dogs <- consensus[type == "DOG"]
  pogs <- consensus[type == "POG"]
  adogs <- consensus[type == "ADOG"]
  apogs <- consensus[type == "APOG"]
  
  # Save colored BED files
  cat("  Saving BED files (colored for IGV)...\n")
  
  n_dogs <- save_colored_bed(dogs, 
    file.path(opt$output_dir, paste0(opt$prefix, "_dogs.bed")), "DOG")
  cat("    ", opt$prefix, "_dogs.bed: ", n_dogs, " DoGs\n", sep = "")
  
  n_pogs <- save_colored_bed(pogs,
    file.path(opt$output_dir, paste0(opt$prefix, "_pogs.bed")), "POG")
  cat("    ", opt$prefix, "_pogs.bed: ", n_pogs, " PoGs\n", sep = "")
  
  n_adogs <- save_colored_bed(adogs,
    file.path(opt$output_dir, paste0(opt$prefix, "_adogs.bed")), "ADOG")
  cat("    ", opt$prefix, "_adogs.bed: ", n_adogs, " ADoGs\n", sep = "")
  
  n_apogs <- save_colored_bed(apogs,
    file.path(opt$output_dir, paste0(opt$prefix, "_apogs.bed")), "APOG")
  cat("    ", opt$prefix, "_apogs.bed: ", n_apogs, " APoGs\n", sep = "")
  
  # Save combined CSV
  cat("  Saving combined CSV...\n")
  csv_file <- file.path(opt$output_dir, paste0(opt$prefix, "_results.csv"))
  
  # Clean up for output - remove intermediate columns
  out_cols <- c("dog_id", "type", "chr", "start", "end", "strand",
                "gene_id", "gene_name", "gene_start", "gene_end",
                "length", "global", "intergenic_length", "n_samples")
  out_cols <- out_cols[out_cols %in% names(consensus)]
  
  fwrite(consensus[, ..out_cols], csv_file, sep = "\t", quote = FALSE)
  cat("    ", opt$prefix, "_results.csv: ", nrow(consensus), " total regions\n", sep = "")
  
  # Save GTF for quantification
  cat("  Saving GTF for quantification...\n")

  # Sense GTF (DOG + POG) - use with featureCounts strandSpecific=1
  sense <- consensus[type %in% c("DOG", "POG")]
  gtf_sense_file <- file.path(opt$output_dir, paste0(opt$prefix, "_sense.gtf"))
  n_sense <- save_gtf(sense, gtf_sense_file)
  cat("    ", opt$prefix, "_sense.gtf: ", n_sense, " features (DOG+POG, strandSpecific=1)\n", sep = "")

  # Antisense GTF (ADOG + APOG) - use with featureCounts strandSpecific=2
  antisense <- consensus[type %in% c("ADOG", "APOG")]
  gtf_anti_file <- file.path(opt$output_dir, paste0(opt$prefix, "_antisense.gtf"))
  n_anti <- save_gtf(antisense, gtf_anti_file)
  cat("    ", opt$prefix, "_antisense.gtf: ", n_anti, " features (ADOG+APOG, strandSpecific=2)\n", sep = "")

  # All types combined
  gtf_all_file <- file.path(opt$output_dir, paste0(opt$prefix, "_all.gtf"))
  n_gtf_all <- save_gtf(consensus, gtf_all_file)
  cat("    ", opt$prefix, "_all.gtf: ", n_gtf_all, " features\n", sep = "")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Summary
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("\n════════════════════════════════════════════════════════════════════════════\n")
  cat("COMPLETE\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  
  cat("\nConsensus contigs:\n")
  cat("  DoGs:  ", n_dogs, "\n")
  cat("  PoGs:  ", n_pogs, "\n")
  cat("  ADoGs: ", n_adogs, "\n")
  cat("  APoGs: ", n_apogs, "\n")
  cat("  Total: ", nrow(consensus), "\n")
  
  # Show length distribution
  if (nrow(consensus) > 0) {
    cat("\nDoG length distribution:\n")
    if (n_dogs > 0) {
      cat("  DoGs:  median =", median(dogs$length), "bp,",
          "max =", max(dogs$length), "bp\n")
    }
  }
  
  cat("\nOutput files:\n")
  cat("  ", opt$output_dir, "/\n", sep = "")
  cat("  ├── ", opt$prefix, "_dogs.bed          (colored BED for IGV)\n", sep = "")
  cat("  ├── ", opt$prefix, "_pogs.bed\n", sep = "")
  cat("  ├── ", opt$prefix, "_adogs.bed\n", sep = "")
  cat("  ├── ", opt$prefix, "_apogs.bed\n", sep = "")
  cat("  ├── ", opt$prefix, "_results.csv       (all data)\n", sep = "")
  cat("  ├── ", opt$prefix, "_sense.gtf         (DOG+POG, strandSpecific=1)\n", sep = "")
  cat("  ├── ", opt$prefix, "_antisense.gtf     (ADOG+APOG, strandSpecific=2)\n", sep = "")
  cat("  └── ", opt$prefix, "_all.gtf           (all types combined)\n", sep = "")
  
  cat("\nReady for:\n")
  cat("  - IGV visualization (load .bed files)\n")
  cat("  - Quantification with featureCounts/Rsubread (use .gtf)\n")
  cat("  - Integration with dog_genome_precompute_features.R\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# RUN
# ══════════════════════════════════════════════════════════════════════════════
if (!interactive()) {
  main()
}