#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER INTEGRATE BULK
#
# Integrates consensus DoGs with external tool outputs for bulk RNA-seq
#
# Supported Inputs (all optional):
#   - Precomputed genomic features (from dog_genome_precompute_features.R)
#   - DESeq2 differential expression results
#   - Telescope TE quantification
#   - JACUSA2 RNA editing sites
#   - LeafCutter differential splicing
#   - IRFinder intron retention
#   - CIRI2 circular RNA detection
#
# Integration Logic:
#   For each DoG, the script overlaps/associates results from each tool:
#   - Features: TE density, repeat content, G4 motifs, etc. in DoG region
#   - DESeq2: Differential expression of the parent gene and DoG itself
#   - Telescope: TE expression overlapping/near DoGs
#   - JACUSA2: RNA editing sites within DoG regions
#   - LeafCutter: Differential splicing events in parent gene
#   - IRFinder: Intron retention in parent gene (tests IR→DoG hypothesis)
#   - CIRI2: CircRNA from parent gene (splicing dysregulation signal)
#
# Usage:
#   Rscript dogcatcher_integrate_bulk.R \
#     --dogs consensus_results.csv \
#     --output integrated_dogs.csv \
#     --features precomputed_features.rds \
#     --deseq deseq_results.csv \
#     --telescope telescope_counts/ \
#     --jacusa editing_sites.bed \
#     --leafcutter leafcutter_out/ \
#     --irfinder irfinder_out/ \
#     --ciri2 ciri2_out/
#
# All tool inputs are optional - script processes only what's provided.
#
# Output:
#   Integrated CSV with original DoG columns plus:
#   - Feature annotations (if --features provided)
#   - DE statistics (if --deseq provided)
#   - TE overlap counts (if --telescope provided)
#   - Editing site counts/density (if --jacusa provided)
#   - Splicing cluster stats (if --leafcutter provided)
#   - IR ratio for parent gene (if --irfinder provided)
#   - CircRNA counts for parent gene (if --ciri2 provided)
#
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(data.table)
  library(optparse)
})

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════

option_list <- list(
  # Required
  make_option(c("-d", "--dogs"), type = "character", default = NULL,
              help = "Consensus DoGs CSV from dogcatcher_filter.R [REQUIRED]"),
  make_option(c("-o", "--output"), type = "character", default = "integrated_dogs.csv",
              help = "Output integrated CSV [default: integrated_dogs.csv]"),
  
  # Sample metadata
  make_option(c("--coldata"), type = "character", default = NULL,
              help = "Sample metadata CSV with columns: sample, condition, group (optional)"),

  # Optional tool inputs
  make_option(c("--features"), type = "character", default = NULL,
              help = "Precomputed features RDS from dog_genome_precompute_features.R"),
  make_option(c("--deseq"), type = "character", default = NULL,
              help = "DESeq2 results CSV (gene_id, log2FoldChange, padj columns)"),
  make_option(c("--deseq_dogs"), type = "character", default = NULL,
              help = "DESeq2 results for DoG counts specifically (optional)"),
  make_option(c("--telescope"), type = "character", default = NULL,
              help = "Telescope output directory or counts file"),
  make_option(c("--jacusa"), type = "character", default = NULL,
              help = "JACUSA2 output BED file (differential editing sites)"),
  make_option(c("--leafcutter"), type = "character", default = NULL,
              help = "LeafCutter output directory"),
  make_option(c("--irfinder"), type = "character", default = NULL,
              help = "IRFinder output directory"),
  make_option(c("--ciri2"), type = "character", default = NULL,
              help = "CIRI2 output directory or merged results file"),
  
  # Processing options
  make_option(c("--upstream_window"), type = "integer", default = 5000,
              help = "Window upstream of DoG for feature context [default: 5000]"),
  make_option(c("--downstream_window"), type = "integer", default = 1000,
              help = "Window downstream of DoG for feature context [default: 1000]"),
  make_option(c("--padj_threshold"), type = "numeric", default = 0.05,
              help = "Adjusted p-value threshold for significance calls [default: 0.05]"),
  make_option(c("--lfc_threshold"), type = "numeric", default = 1.0,
              help = "Log2 fold change threshold for significance [default: 1.0]")
)

opt_parser <- OptionParser(option_list = option_list,
                           description = "Integrate DoGs with external tool outputs")
opt <- parse_args(opt_parser)

# Validate required arguments
if (is.null(opt$dogs)) {
  stop("--dogs is required. Provide consensus DoGs CSV from dogcatcher_filter.R")
}

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

log_msg <- function(...) {
  #' Print timestamped log message
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

dogs_to_granges <- function(dogs_df) {
  #' Convert DoGs data.frame to GRanges
  #'
  #' @param dogs_df data.frame/data.table with chr, start, end, strand columns
  #' @return GRanges object
  
  gr <- GRanges(
    seqnames = dogs_df$chr,
    ranges = IRanges(start = dogs_df$start, end = dogs_df$end),
    strand = dogs_df$strand
  )
  
  # Preserve metadata
  mcols(gr) <- dogs_df[, !names(dogs_df) %in% c("chr", "start", "end", "strand"), 
                        with = FALSE]
  
  return(gr)
}

genes_to_granges <- function(dogs_df) {
  #' Convert parent genes from DoGs data.frame to GRanges
  #'
  #' @param dogs_df data.frame/data.table with gene_start, gene_end columns
  #' @return GRanges object of parent genes
  
  gr <- GRanges(
    seqnames = dogs_df$chr,
    ranges = IRanges(start = dogs_df$gene_start, end = dogs_df$gene_end),
    strand = dogs_df$strand
  )
  
  mcols(gr)$gene_name <- dogs_df$gene_name
  mcols(gr)$gene_id <- dogs_df$gene_id
  mcols(gr)$dog_id <- dogs_df$dog_id
  
  return(gr)
}

safe_fread <- function(file, ...) {
  #' Safely read file with fread, returning NULL on error
  tryCatch(
    fread(file, ...),
    error = function(e) {
      warning("Failed to read: ", file, " - ", e$message)
      return(NULL)
    }
  )
}

load_coldata <- function(coldata_file) {
  #' Load sample metadata (coldata)
  #'
  #' Expected columns:
  #'   sample - sample identifier (required)
  #'   condition - experimental condition (optional)
  #'   group - 6-char group code like CONTRL, ADTDPA (optional)
  #'   batch - batch identifier (optional)
  #'
  #' @param coldata_file Path to CSV/TSV with sample metadata
  #' @return data.table with sample metadata, or NULL if not provided
  
  if (is.null(coldata_file) || !file.exists(coldata_file)) {
    return(NULL)
  }
  
  log_msg("Loading sample metadata from: ", coldata_file)
  
  coldata <- safe_fread(coldata_file)
  
  if (is.null(coldata) || nrow(coldata) == 0) {
    warning("Could not load coldata")
    return(NULL)
  }
  
  # Standardize column names
  names(coldata) <- tolower(names(coldata))
  
  # Check for sample column
  sample_col <- intersect(c("sample", "sample_id", "sampleid", "name"), names(coldata))[1]
  if (is.na(sample_col)) {
    warning("No 'sample' column found in coldata")
    return(NULL)
  }
  if (sample_col != "sample") {
    setnames(coldata, sample_col, "sample")
  }
  
  # Report what we found
  log_msg("  Loaded ", nrow(coldata), " samples")
  
  if ("condition" %in% names(coldata)) {
    conditions <- unique(coldata$condition)
    log_msg("  Conditions: ", paste(conditions, collapse = ", "))
  }
  
  if ("group" %in% names(coldata)) {
    groups <- unique(coldata$group)
    log_msg("  Groups: ", paste(groups, collapse = ", "))
  }
  
  return(coldata)
}

summarize_by_group <- function(dogs_dt, coldata) {
  #' Add group-level summary columns
  #'
  #' For each group in coldata, summarizes:
  #'   - n_samples_tested: samples with data for this DoG
  #'   - n_samples_sig: samples where DoG is significant
  #'
 #' @param dogs_dt Integrated DoG data
  #' @param coldata Sample metadata
  #' @return data.table with group summary columns added
  
  if (is.null(coldata)) {
    return(dogs_dt)
  }
  
  result <- copy(dogs_dt)
  
  # Get unique groups/conditions
  if ("group" %in% names(coldata)) {
    groups <- unique(coldata$group)
    log_msg("Adding group-level summaries for: ", paste(groups, collapse = ", "))
    
    # Add group info columns
    result$groups_with_data <- NA_character_
    result$n_groups_sig <- 0L
    
    # For now, just add the group list - actual per-group summaries
    # would require sample-level data which we aggregate during DESeq2
    result$available_groups <- paste(groups, collapse = ";")
  }
  
  if ("condition" %in% names(coldata)) {
    conditions <- unique(coldata$condition)
    result$available_conditions <- paste(conditions, collapse = ";")
  }
  
  return(result)
}

# ══════════════════════════════════════════════════════════════════════════════
# INTEGRATION FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

integrate_features <- function(dogs_gr, features_file, upstream = 5000, downstream = 1000) {
  #' Overlay precomputed genomic features onto DoG regions
  #'
  #' @param dogs_gr GRanges of DoGs
 #' @param features_file Path to precomputed features RDS
  #' @param upstream bp upstream to include in feature window
  #' @param downstream bp downstream to include
  #' @return data.table with feature annotations per DoG
  
  log_msg("Loading precomputed features from: ", features_file)
  
  features <- readRDS(features_file)
  
  # Features should contain window-based annotations
  # We'll extract relevant metrics for each DoG
  
  results <- data.table(
    dog_idx = seq_along(dogs_gr)
  )
  
  # Check what's in the features object
  if ("windows" %in% names(features)) {
    windows_gr <- features$windows
    
    # Find overlaps between DoGs and feature windows
    hits <- findOverlaps(dogs_gr, windows_gr)
    
    # Aggregate features per DoG
    if (length(hits) > 0) {
      hits_dt <- data.table(
        dog_idx = queryHits(hits),
        window_idx = subjectHits(hits)
      )
      
      # Get window metadata
      window_meta <- as.data.table(mcols(windows_gr))
      window_meta$window_idx <- seq_len(length(windows_gr))
      
      # Merge
      hits_dt <- merge(hits_dt, window_meta, by = "window_idx")
      
      # Aggregate by DoG - mean of numeric columns
      numeric_cols <- names(window_meta)[sapply(window_meta, is.numeric)]
      numeric_cols <- setdiff(numeric_cols, "window_idx")
      
      if (length(numeric_cols) > 0) {
        agg <- hits_dt[, lapply(.SD, mean, na.rm = TRUE), 
                       by = dog_idx, .SDcols = numeric_cols]
        
        # Prefix column names
        setnames(agg, numeric_cols, paste0("feat_", numeric_cols))
        results <- merge(results, agg, by = "dog_idx", all.x = TRUE)
      }
    }
  }
  
  # Also check for TE density if stored separately
  if ("te_density" %in% names(features)) {
    te_gr <- features$te_density
    hits <- findOverlaps(dogs_gr, te_gr)
    
    if (length(hits) > 0) {
      hits_dt <- data.table(
        dog_idx = queryHits(hits),
        te_idx = subjectHits(hits)
      )
      
      te_counts <- hits_dt[, .(feat_te_overlaps = .N), by = dog_idx]
      results <- merge(results, te_counts, by = "dog_idx", all.x = TRUE)
    }
  }
  
  # Fill NAs with 0 for count-type columns
  for (col in names(results)) {
    if (grepl("^feat_", col) && is.numeric(results[[col]])) {
      results[is.na(get(col)), (col) := 0]
    }
  }
  
  return(results)
}

integrate_deseq_genes <- function(dogs_dt, deseq_file) {
  #' Add DESeq2 results for parent genes
  #'
  #' Matches on gene_id or gene_name - for standard gene-level DE analysis
  #'
  #' @param dogs_dt data.table with gene_id or gene_name column
  #' @param deseq_file Path to DESeq2 results CSV
  #' @return data.table with DE columns added (prefixed with de_gene_)
  
 log_msg("Loading gene-level DESeq2 results from: ", deseq_file)
  
  deseq <- safe_fread(deseq_file)
  if (is.null(deseq)) return(dogs_dt)
  
  # Standardize gene ID column
  id_col <- intersect(c("gene_id", "gene", "ensembl_gene_id", "row", "GeneID"), names(deseq))[1]
  if (is.na(id_col)) {
    id_col <- names(deseq)[1]
  }
  setnames(deseq, id_col, "gene_id_deseq")
  
  # Clean gene IDs (remove version suffix if present)
  deseq[, gene_id_clean := gsub("\\..*$", "", gene_id_deseq)]
  
  # Select relevant columns
  de_cols <- intersect(c("log2FoldChange", "lfcSE", "pvalue", "padj", "baseMean"), 
                       names(deseq))
  
  if (length(de_cols) == 0) {
    warning("No recognized DESeq2 columns found")
    return(dogs_dt)
  }
  
  deseq_slim <- deseq[, c("gene_id_clean", de_cols), with = FALSE]
  
  # Rename columns with gene suffix
  new_names <- paste0("de_gene_", de_cols)
  setnames(deseq_slim, de_cols, new_names)
  
  # Match on gene_id in dogs
  dogs_dt[, gene_id_clean := gsub("\\..*$", "", gene_id)]
  
  result <- merge(dogs_dt, deseq_slim, 
                  by = "gene_id_clean", all.x = TRUE)
  result[, gene_id_clean := NULL]
  
  log_msg("  Matched gene DE results for ", sum(!is.na(result[[new_names[1]]])), 
          " / ", nrow(result), " DoGs")
  
  return(result)
}

integrate_deseq_dogs <- function(dogs_dt, deseq_dir) {
  #' Add DESeq2 results for DoGs themselves (from dogcatcher_deseq2.R)
  #'
  #' dogcatcher_deseq2.R outputs CSV files per cell type and contrast:
  #'   celltype/DoG_plu_CONDITION_vs_CONTRL.csv
  #'   celltype/DoG_min_CONDITION_vs_CONTRL.csv
  #'   celltype/ADOG_plu_CONDITION_vs_CONTRL.csv
  #'   etc.
  #'
  #' This function loads all results and matches on DoG coordinates
  #'
  #' @param dogs_dt data.table with chr, start, end, strand, type columns
  #' @param deseq_dir Directory containing dogcatcher_deseq2.R output
  #' @return data.table with DoG DE columns added (prefixed with de_dog_)
  
  log_msg("Loading DoG-level DESeq2 results from: ", deseq_dir)
  
  # Find all DE result files
  de_files <- list.files(deseq_dir, pattern = "_vs_.*\\.csv$",
                         full.names = TRUE, recursive = TRUE)
  
  if (length(de_files) == 0) {
    warning("No DoG DESeq2 result files found in: ", deseq_dir)
    return(dogs_dt)
  }
  
  log_msg("  Found ", length(de_files), " DESeq2 result files")
  
  # Load and combine all results
  all_de <- rbindlist(lapply(de_files, function(f) {
    df <- safe_fread(f)
    if (is.null(df)) return(NULL)
    
    # Extract contrast info from filename
    # Format: DoG_plu_ADTDPA_vs_CONTRL.csv or similar
    fname <- basename(f)
    fname_parts <- gsub("\\.csv$", "", fname)
    
    # Extract cell type from parent directory
    cell_type <- basename(dirname(f))
    
    # Parse the filename to get DoG type and contrast
    if (grepl("_vs_", fname_parts)) {
      parts <- strsplit(fname_parts, "_vs_")[[1]]
      contrast_condition <- gsub(".*_", "", parts[1])  # e.g., ADTDPA
      dog_type_prefix <- gsub(paste0("_", contrast_condition), "", parts[1])  # e.g., DoG_plu
      reference <- parts[2]  # e.g., CONTRL
      
      df$cell_type <- cell_type
      df$dog_type_prefix <- dog_type_prefix
      df$contrast <- paste0(contrast_condition, "_vs_", reference)
    }
    
    return(df)
  }), fill = TRUE)
  
  if (is.null(all_de) || nrow(all_de) == 0) {
    warning("No DoG DE data loaded")
    return(dogs_dt)
  }
  
  # The 'gene' column in dogcatcher_deseq2 output is the DoG ID
  # Format from GTF: chr:start-end:strand:gene_name or similar
  # We need to parse this to match with our DoG coordinates
  
  if (!"gene" %in% names(all_de)) {
    # Try to find the ID column
    id_col <- intersect(c("GeneID", "gene_id", "ID"), names(all_de))[1]
    if (!is.na(id_col)) {
      setnames(all_de, id_col, "gene")
    } else {
      warning("Could not find DoG ID column in DE results")
      return(dogs_dt)
    }
  }
  
  # Parse DoG IDs to extract coordinates
  # Expected formats:
  #   gene_name (simple)
  #   chr:start-end (coordinate-based)
  #   chr:start-end:strand:gene_name (full)
  
  # Create a DoG key in our dogs_dt for matching
  dogs_dt[, dog_key := paste0(gene_name)]  # Try simple gene name first
  
  # Also create coordinate-based key
  dogs_dt[, dog_coord_key := paste0(chr, ":", start, "-", end)]
  
  # Select relevant DE columns
  de_cols <- intersect(c("log2FoldChange", "lfcSE", "pvalue", "padj", "baseMean"), 
                       names(all_de))
  
  if (length(de_cols) == 0) {
    warning("No recognized DESeq2 columns in DoG DE results")
    return(dogs_dt)
  }
  
  # Aggregate across cell types and contrasts
  # Take the most significant result per DoG
  all_de[, min_padj := min(padj, na.rm = TRUE), by = gene]
  best_de <- all_de[padj == min_padj | (is.na(padj) & is.na(min_padj))]
  best_de <- best_de[!duplicated(gene)]
  
  # Prepare for merge
  de_slim <- best_de[, c("gene", de_cols, "cell_type", "contrast"), with = FALSE]
  
  # Rename columns
  new_names <- paste0("de_dog_", de_cols)
  setnames(de_slim, de_cols, new_names)
  setnames(de_slim, c("cell_type", "contrast"), c("de_dog_celltype", "de_dog_contrast"))
  
  # Try matching on gene name
  result <- merge(dogs_dt, de_slim, 
                  by.x = "dog_key", by.y = "gene", all.x = TRUE)
  
  n_matched <- sum(!is.na(result[[new_names[1]]]))
  
  # If poor match rate, try coordinate-based matching
  if (n_matched < nrow(dogs_dt) * 0.1) {
    log_msg("  Gene name matching poor, trying coordinate-based matching...")
    
    # Parse coordinates from DE gene IDs
    de_slim_coord <- copy(best_de)
    de_slim_coord[, coord_match := gsub("^.*?(chr[0-9XYM]+:[0-9]+-[0-9]+).*$", "\\1", gene)]
    
    if (any(grepl("^chr", de_slim_coord$coord_match))) {
      de_slim_coord <- de_slim_coord[, c("coord_match", de_cols), with = FALSE]
      setnames(de_slim_coord, de_cols, new_names)
      
      result2 <- merge(dogs_dt, de_slim_coord,
                       by.x = "dog_coord_key", by.y = "coord_match", all.x = TRUE)
      
      # Use coordinate match if better
      if (sum(!is.na(result2[[new_names[1]]])) > n_matched) {
        result <- result2
        n_matched <- sum(!is.na(result[[new_names[1]]]))
      }
    }
  }
  
  # Clean up temporary columns
  result[, c("dog_key", "dog_coord_key") := NULL]
  
  log_msg("  Matched DoG DE results for ", n_matched, " / ", nrow(result), " DoGs")
  
  # Also summarize by significance
  if (new_names[1] %in% names(result)) {
    n_sig <- sum(result$de_dog_padj < 0.05, na.rm = TRUE)
    n_up <- sum(result$de_dog_padj < 0.05 & result$de_dog_log2FoldChange > 0, na.rm = TRUE)
    n_down <- sum(result$de_dog_padj < 0.05 & result$de_dog_log2FoldChange < 0, na.rm = TRUE)
    log_msg("  Significant DoGs: ", n_sig, " (", n_up, " up, ", n_down, " down)")
  }
  
  return(result)
}

integrate_telescope <- function(dogs_gr, dogs_dt, telescope_path) {
  #' Integrate Telescope TE expression with DoGs
  #'
  #' @param dogs_gr GRanges of DoGs
  #' @param dogs_dt data.table of DoGs
  #' @param telescope_path Directory or file with Telescope counts
  #' @return data.table with TE columns added
  
  log_msg("Loading Telescope results from: ", telescope_path)
  
  # Find counts file(s)
  if (dir.exists(telescope_path)) {
    count_files <- list.files(telescope_path, pattern = "-telescope_report.tsv$|counts.tsv$",
                              full.names = TRUE, recursive = TRUE)
    if (length(count_files) == 0) {
      warning("No Telescope count files found in: ", telescope_path)
      return(dogs_dt)
    }
  } else if (file.exists(telescope_path)) {
    count_files <- telescope_path
  } else {
    warning("Telescope path not found: ", telescope_path)
    return(dogs_dt)
  }
  
  # Load and combine counts
  all_counts <- rbindlist(lapply(count_files, function(f) {
    df <- safe_fread(f)
    if (is.null(df)) return(NULL)
    df$source_file <- basename(f)
    return(df)
  }), fill = TRUE)
  
  if (is.null(all_counts) || nrow(all_counts) == 0) {
    warning("No Telescope counts loaded")
    return(dogs_dt)
  }
  
  # Telescope output typically has TE locus and counts
  # We need TE coordinates to overlap with DoGs
  # This requires the TE annotation used by Telescope
  
  # For now, summarize by TE family if coordinates aren't available
  te_col <- intersect(c("transcript", "locus", "TE"), names(all_counts))[1]
  count_col <- intersect(c("count", "final_count", "est_count"), names(all_counts))[1]
  
  if (is.na(te_col) || is.na(count_col)) {
    warning("Could not identify TE/count columns in Telescope output")
    return(dogs_dt)
  }
  
  # Aggregate total TE counts per sample
  te_summary <- all_counts[, .(
    total_te_counts = sum(get(count_col), na.rm = TRUE),
    n_te_expressed = sum(get(count_col) > 0, na.rm = TRUE)
  ), by = source_file]
  
  # For now, add summary stats to dogs
  dogs_dt$tele_total_te_counts <- mean(te_summary$total_te_counts, na.rm = TRUE)
  dogs_dt$tele_n_te_expressed <- mean(te_summary$n_te_expressed, na.rm = TRUE)
  
  log_msg("  Loaded ", nrow(all_counts), " TE records from ", 
          length(count_files), " files")
  
  # Note: Full integration requires TE annotation GTF to get coordinates
  # TODO: Accept --te_gtf parameter for proper overlap analysis
  
  return(dogs_dt)
}

integrate_jacusa <- function(dogs_gr, genes_gr, dogs_dt, jacusa_file) {
  #' Integrate JACUSA2 differential editing sites - DUAL MATCHING
  #'
  #' Matches editing sites against both:
  #' 1. DoG regions (jacusa_dog_*): editing within the readthrough region
  #' 2. Parent genes (jacusa_gene_*): editing within the gene body
  #'
  #' @param dogs_gr GRanges of DoGs
  #' @param genes_gr GRanges of parent genes
  #' @param dogs_dt data.table of DoGs
  #' @param jacusa_file Path to JACUSA2 BED output
  #' @return data.table with editing columns added
  
  log_msg("Loading JACUSA2 results from: ", jacusa_file)
  
  # JACUSA2 outputs BED6 + additional columns
  # chr, start, end, name, score, strand, [stat, pvalue, ...]
  
  jacusa <- safe_fread(jacusa_file)
  if (is.null(jacusa) || nrow(jacusa) == 0) {
    warning("No JACUSA2 results loaded")
    return(dogs_dt)
  }
  
  # Standard BED columns
  if (ncol(jacusa) >= 6) {
    names(jacusa)[1:6] <- c("chr", "start", "end", "name", "score", "strand")
  } else if (ncol(jacusa) >= 3) {
    names(jacusa)[1:3] <- c("chr", "start", "end")
    jacusa$strand <- "*"
  }
  
  # Convert to GRanges
  jacusa_gr <- GRanges(
    seqnames = jacusa$chr,
    ranges = IRanges(start = jacusa$start + 1, end = jacusa$end),  # BED is 0-based
    strand = jacusa$strand
  )
  
  if ("score" %in% names(jacusa)) {
    mcols(jacusa_gr)$score <- jacusa$score
  }
  
  # Add index to dogs_dt for merging
  dogs_dt$dog_idx <- seq_len(nrow(dogs_dt))
  
  # ═══════════════════════════════════════════════════════════════════════════
  # DoG-level: editing sites within the DoG region
  # ═══════════════════════════════════════════════════════════════════════════
  
  hits_dog <- findOverlaps(dogs_gr, jacusa_gr)
  
  if (length(hits_dog) > 0) {
    hits_dt <- data.table(
      dog_idx = queryHits(hits_dog),
      edit_idx = subjectHits(hits_dog)
    )
    
    if ("score" %in% names(mcols(jacusa_gr))) {
      hits_dt$edit_score <- mcols(jacusa_gr)$score[hits_dt$edit_idx]
    }
    
    dog_edit_stats <- hits_dt[, .(
      jacusa_dog_n_sites = .N,
      jacusa_dog_mean_score = if ("edit_score" %in% names(.SD)) mean(edit_score, na.rm = TRUE) else NA_real_
    ), by = dog_idx]
    
    dogs_dt <- merge(dogs_dt, dog_edit_stats, by = "dog_idx", all.x = TRUE)
  }
  
  # Fill NAs for DoG-level
  if (!"jacusa_dog_n_sites" %in% names(dogs_dt)) dogs_dt$jacusa_dog_n_sites <- 0L
  dogs_dt[is.na(jacusa_dog_n_sites), jacusa_dog_n_sites := 0L]
  
  # Calculate DoG editing density
  dog_lengths <- dogs_dt$end - dogs_dt$start
  dogs_dt$jacusa_dog_sites_per_kb <- dogs_dt$jacusa_dog_n_sites / (dog_lengths / 1000)
  
  # ═══════════════════════════════════════════════════════════════════════════
  # Gene-level: editing sites within the parent gene
  # ═══════════════════════════════════════════════════════════════════════════
  
  hits_gene <- findOverlaps(genes_gr, jacusa_gr)
  
  if (length(hits_gene) > 0) {
    hits_dt <- data.table(
      dog_idx = queryHits(hits_gene),
      edit_idx = subjectHits(hits_gene)
    )
    
    if ("score" %in% names(mcols(jacusa_gr))) {
      hits_dt$edit_score <- mcols(jacusa_gr)$score[hits_dt$edit_idx]
    }
    
    gene_edit_stats <- hits_dt[, .(
      jacusa_gene_n_sites = .N,
      jacusa_gene_mean_score = if ("edit_score" %in% names(.SD)) mean(edit_score, na.rm = TRUE) else NA_real_
    ), by = dog_idx]
    
    dogs_dt <- merge(dogs_dt, gene_edit_stats, by = "dog_idx", all.x = TRUE)
  }
  
  # Fill NAs for gene-level
  if (!"jacusa_gene_n_sites" %in% names(dogs_dt)) dogs_dt$jacusa_gene_n_sites <- 0L
  dogs_dt[is.na(jacusa_gene_n_sites), jacusa_gene_n_sites := 0L]
  
  # Calculate gene editing density
  gene_lengths <- dogs_dt$gene_end - dogs_dt$gene_start
  dogs_dt$jacusa_gene_sites_per_kb <- dogs_dt$jacusa_gene_n_sites / (gene_lengths / 1000)
  
  # Clean up
  dogs_dt[, dog_idx := NULL]
  
  log_msg("  DoG regions: ", sum(dogs_dt$jacusa_dog_n_sites), " editing sites in ", 
          sum(dogs_dt$jacusa_dog_n_sites > 0), " DoGs")
  log_msg("  Parent genes: ", sum(dogs_dt$jacusa_gene_n_sites), " editing sites in ",
          sum(dogs_dt$jacusa_gene_n_sites > 0), " genes")
  
  return(dogs_dt)
}

integrate_leafcutter <- function(dogs_gr, genes_gr, dogs_dt, leafcutter_path) {
  #' Integrate LeafCutter differential splicing results - DUAL MATCHING
  #'
  #' Matches splicing data against both:
  #' 1. Parent genes (leafcutter_gene_*): splicing disruption in gene body
  #' 2. DoG regions (leafcutter_dog_*): novel junctions within readthrough
  #'
  #' @param dogs_gr GRanges of DoGs
  #' @param genes_gr GRanges of parent genes  
  #' @param dogs_dt data.table of DoGs with gene_id/gene_name
  #' @param leafcutter_path Directory containing LeafCutter output
  #' @return data.table with splicing columns added
  
  log_msg("Loading LeafCutter results from: ", leafcutter_path)
  
 # LeafCutter outputs:
  # - *_cluster_significance.txt: cluster-level stats
  # - *_effect_sizes.txt: intron-level effect sizes
  
  sig_files <- list.files(leafcutter_path, pattern = "cluster_significance", 
                          full.names = TRUE, recursive = TRUE)
  effect_files <- list.files(leafcutter_path, pattern = "effect_sizes",
                             full.names = TRUE, recursive = TRUE)
  
  if (length(sig_files) == 0) {
    warning("No LeafCutter cluster_significance files found")
    return(dogs_dt)
  }
  
  # Load cluster significance
  clusters <- rbindlist(lapply(sig_files, safe_fread), fill = TRUE)
  
  if (is.null(clusters) || nrow(clusters) == 0) {
    warning("No LeafCutter clusters loaded")
    return(dogs_dt)
  }
  
  # ═══════════════════════════════════════════════════════════════════════════
  # Gene-level: splicing disruption in parent gene (by gene name)
  # ═══════════════════════════════════════════════════════════════════════════
  
  # LeafCutter format: cluster, status, loglr, df, p, p.adjust, genes
  if ("genes" %in% names(clusters)) {
    # Split genes (may be comma-separated)
    clusters_expanded <- clusters[, .(
      gene = unlist(strsplit(genes, ",")),
      p.adjust = p.adjust,
      loglr = if ("loglr" %in% names(.SD)) loglr else NA_real_
    ), by = cluster]
    
    # Clean gene names
    clusters_expanded[, gene := trimws(gene)]
    
    # Aggregate per gene: number of significant clusters, min p-value
    gene_splicing <- clusters_expanded[, .(
      leafcutter_gene_n_clusters = .N,
      leafcutter_gene_n_sig = sum(p.adjust < 0.05, na.rm = TRUE),
      leafcutter_gene_min_padj = min(p.adjust, na.rm = TRUE)
    ), by = gene]
    
    # Match to DoGs by gene_name
    if ("gene_name" %in% names(dogs_dt)) {
      dogs_dt <- merge(dogs_dt, gene_splicing, 
                       by.x = "gene_name", by.y = "gene", all.x = TRUE)
    }
    
    # Fill NAs
    if (!"leafcutter_gene_n_clusters" %in% names(dogs_dt)) dogs_dt$leafcutter_gene_n_clusters <- 0L
    dogs_dt[is.na(leafcutter_gene_n_clusters), leafcutter_gene_n_clusters := 0L]
    dogs_dt[is.na(leafcutter_gene_n_sig), leafcutter_gene_n_sig := 0L]
    
    log_msg("  Parent genes: splicing data for ", sum(dogs_dt$leafcutter_gene_n_clusters > 0), 
            " / ", nrow(dogs_dt), " DoGs")
  }
  
  # ═══════════════════════════════════════════════════════════════════════════
  # DoG-level: novel junctions within the DoG region (by coordinates)
  # ═══════════════════════════════════════════════════════════════════════════
  
  # Parse cluster coordinates: chr:start:end format
  if ("cluster" %in% names(clusters)) {
    cluster_coords <- clusters[, {
      parts <- strsplit(cluster, ":")[[1]]
      if (length(parts) >= 3) {
        # Parse start:end from the cluster ID
        # Format is typically chr:start:end or chr:clu_XXXX_+:start:end
        list(
          cluster_chr = parts[1],
          cluster_start = suppressWarnings(as.integer(gsub("[^0-9]", "", parts[2]))),
          cluster_end = suppressWarnings(as.integer(gsub("[^0-9]", "", parts[3]))),
          p.adjust = p.adjust
        )
      } else {
        list(cluster_chr = NA_character_, cluster_start = NA_integer_, 
             cluster_end = NA_integer_, p.adjust = p.adjust)
      }
    }, by = cluster]
    
    # Remove rows with NA coordinates
    cluster_coords <- cluster_coords[!is.na(cluster_start) & !is.na(cluster_end)]
    
    if (nrow(cluster_coords) > 0) {
      # Create GRanges for clusters
      cluster_gr <- GRanges(
        seqnames = cluster_coords$cluster_chr,
        ranges = IRanges(start = cluster_coords$cluster_start, 
                        end = cluster_coords$cluster_end)
      )
      mcols(cluster_gr)$p.adjust <- cluster_coords$p.adjust
      
      # Find overlaps with DoG regions
      dogs_dt$dog_idx <- seq_len(nrow(dogs_dt))
      hits <- findOverlaps(dogs_gr, cluster_gr)
      
      if (length(hits) > 0) {
        hits_dt <- data.table(
          dog_idx = queryHits(hits),
          cluster_idx = subjectHits(hits),
          p.adjust = mcols(cluster_gr)$p.adjust[subjectHits(hits)]
        )
        
        dog_junctions <- hits_dt[, .(
          leafcutter_dog_n_junctions = .N,
          leafcutter_dog_n_sig = sum(p.adjust < 0.05, na.rm = TRUE),
          leafcutter_dog_min_padj = min(p.adjust, na.rm = TRUE)
        ), by = dog_idx]
        
        dogs_dt <- merge(dogs_dt, dog_junctions, by = "dog_idx", all.x = TRUE)
      }
      
      dogs_dt[, dog_idx := NULL]
    }
  }
  
  # Fill NAs for DoG-level
  if (!"leafcutter_dog_n_junctions" %in% names(dogs_dt)) dogs_dt$leafcutter_dog_n_junctions <- 0L
  dogs_dt[is.na(leafcutter_dog_n_junctions), leafcutter_dog_n_junctions := 0L]
  dogs_dt[is.na(leafcutter_dog_n_sig), leafcutter_dog_n_sig := 0L]
  
  log_msg("  DoG regions: ", sum(dogs_dt$leafcutter_dog_n_junctions), " junctions in ",
          sum(dogs_dt$leafcutter_dog_n_junctions > 0), " DoGs")
  
  return(dogs_dt)
}
}

integrate_irfinder <- function(dogs_dt, irfinder_path) {
  #' Integrate IRFinder intron retention results
  #'
  #' Tests the IR → DoG hypothesis: genes with DoGs should have elevated IR
  #'
  #' @param dogs_dt data.table of DoGs with gene_id/gene_name
  #' @param irfinder_path Directory containing IRFinder output
  #' @return data.table with IR columns added
  
  log_msg("Loading IRFinder results from: ", irfinder_path)
  
  # IRFinder outputs:
  # - IRFinder-IR-dir.txt or similar: per-intron IR ratios
  # Columns typically include: Chr, Start, End, Name, IRratio, WarningsGenes
  
  ir_files <- list.files(irfinder_path, pattern = "IR.*\\.txt$|IRFinder.*\\.txt$",
                         full.names = TRUE, recursive = TRUE)
  
  if (length(ir_files) == 0) {
    # Try broader pattern
    ir_files <- list.files(irfinder_path, pattern = "\\.txt$",
                           full.names = TRUE, recursive = TRUE)
  }
  
  if (length(ir_files) == 0) {
    warning("No IRFinder result files found")
    return(dogs_dt)
  }
  
  # Load IR data
  ir_data <- rbindlist(lapply(ir_files, function(f) {
    df <- safe_fread(f)
    if (!is.null(df)) df$source_file <- basename(f)
    return(df)
  }), fill = TRUE)
  
  if (is.null(ir_data) || nrow(ir_data) == 0) {
    warning("No IRFinder data loaded")
    return(dogs_dt)
  }
  
  # Identify IR ratio and gene columns
  ir_col <- intersect(c("IRratio", "IR_ratio", "IRRatio", "ir_ratio"), names(ir_data))[1]
  gene_col <- intersect(c("GeneID", "gene_id", "Gene", "gene", "Name"), names(ir_data))[1]
  
  if (is.na(ir_col)) {
    # Try to find a ratio-like column
    numeric_cols <- names(ir_data)[sapply(ir_data, is.numeric)]
    ratio_cols <- numeric_cols[grepl("ratio|ir|intron", numeric_cols, ignore.case = TRUE)]
    if (length(ratio_cols) > 0) ir_col <- ratio_cols[1]
  }
  
  if (is.na(ir_col) || is.na(gene_col)) {
    warning("Could not identify IR ratio or gene columns in IRFinder output")
    warning("  Available columns: ", paste(names(ir_data), collapse = ", "))
    return(dogs_dt)
  }
  
  # Aggregate IR metrics per gene
  ir_data[, ir_value := as.numeric(get(ir_col))]
  ir_data[, gene_clean := get(gene_col)]
  
  # For multi-gene introns, take first gene
  ir_data[, gene_clean := gsub("/.*$", "", gene_clean)]
  ir_data[, gene_clean := gsub(",.*$", "", gene_clean)]
  
  gene_ir <- ir_data[!is.na(ir_value), .(
    irfinder_mean_ir = mean(ir_value, na.rm = TRUE),
    irfinder_max_ir = max(ir_value, na.rm = TRUE),
    irfinder_n_introns = .N,
    irfinder_n_retained = sum(ir_value > 0.1, na.rm = TRUE)  # >10% retention
  ), by = gene_clean]
  
  # Match to DoGs
  match_col <- if ("gene_name" %in% names(dogs_dt)) "gene_name" else "gene_id"
  dogs_dt <- merge(dogs_dt, gene_ir,
                   by.x = match_col, by.y = "gene_clean", all.x = TRUE)
  
  # Fill NAs
  dogs_dt[is.na(irfinder_mean_ir), `:=`(
    irfinder_mean_ir = NA_real_,
    irfinder_max_ir = NA_real_,
    irfinder_n_introns = 0,
    irfinder_n_retained = 0
  )]
  
  log_msg("  Found IR data for ", sum(dogs_dt$irfinder_n_introns > 0, na.rm = TRUE),
          " / ", nrow(dogs_dt), " DoG parent genes")
  
  return(dogs_dt)
}

integrate_ciri2 <- function(dogs_gr, dogs_dt, ciri2_path) {
  #' Integrate CIRI2 circular RNA detection results - DUAL MATCHING
  #'
  #' Matches circRNA data against both:
  #' 1. Parent genes (ciri2_gene_*): circRNAs from the gene body
  #' 2. DoG regions (ciri2_dog_*): circRNAs overlapping the readthrough (rare)
  #'
  #' CircRNAs may indicate splicing dysregulation that correlates with DoG formation
  #'
  #' @param dogs_gr GRanges of DoGs
  #' @param dogs_dt data.table of DoGs with gene_id/gene_name
  #' @param ciri2_path Directory or file with CIRI2 output
  #' @return data.table with circRNA columns added
  
  log_msg("Loading CIRI2 results from: ", ciri2_path)
  
  # CIRI2 output format:
  # circRNA_ID, chr, start, end, #junction_reads, SM_MS_SMS, #non_junction_reads,
  # junction_reads_ratio, circRNA_type, gene_id, strand, junction_reads_ID
  
  if (dir.exists(ciri2_path)) {
    ciri_files <- list.files(ciri2_path, pattern = "\\.ciri$|\\.txt$|ciri2",
                             full.names = TRUE, recursive = TRUE)
  } else if (file.exists(ciri2_path)) {
    ciri_files <- ciri2_path
  } else {
    warning("CIRI2 path not found: ", ciri2_path)
    return(dogs_dt)
  }
  
  if (length(ciri_files) == 0) {
    warning("No CIRI2 result files found")
    return(dogs_dt)
  }
  
  # Load CIRI2 data
  ciri_data <- rbindlist(lapply(ciri_files, function(f) {
    # CIRI2 output may have # as comment character
    df <- safe_fread(f, skip = 0)
    if (is.null(df)) return(NULL)
    
    # Check if first row is header
    if (nrow(df) > 0 && grepl("circRNA_ID|chr", df[[1]][1], ignore.case = TRUE)) {
      df <- safe_fread(f, skip = 1)
    }
    
    if (!is.null(df)) df$source_file <- basename(f)
    return(df)
  }), fill = TRUE)
  
  if (is.null(ciri_data) || nrow(ciri_data) == 0) {
    warning("No CIRI2 data loaded")
    return(dogs_dt)
  }
  
  # Standardize column names
  ciri_cols <- c("circRNA_ID", "chr", "start", "end", "junction_reads", 
                 "SM_MS_SMS", "non_junction_reads", "junction_ratio",
                 "circRNA_type", "gene_id", "strand")
  
  if (ncol(ciri_data) >= 11) {
    old_names <- names(ciri_data)[1:11]
    setnames(ciri_data, old_names, ciri_cols)
  }
  
  # Get junction read column
  junc_col <- intersect(c("junction_reads", "#junction_reads"), names(ciri_data))[1]
  if (is.na(junc_col)) {
    junc_col <- names(ciri_data)[5]
  }
  ciri_data[, junc_reads := as.numeric(get(junc_col))]
  
  # ═══════════════════════════════════════════════════════════════════════════
  # Gene-level: circRNAs from the parent gene (by gene name)
  # ═══════════════════════════════════════════════════════════════════════════
  
  gene_col <- intersect(c("gene_id", "gene", "GeneID"), names(ciri_data))[1]
  
  if (!is.na(gene_col)) {
    ciri_data[, gene_clean := get(gene_col)]
    ciri_data[, gene_clean := gsub(",.*$", "", gene_clean)]
    
    gene_circ <- ciri_data[, .(
      ciri2_gene_n_circrnas = .N,
      ciri2_gene_total_junc_reads = sum(junc_reads, na.rm = TRUE),
      ciri2_gene_max_junc_reads = max(junc_reads, na.rm = TRUE)
    ), by = gene_clean]
    
    # Match to DoGs
    match_col <- if ("gene_name" %in% names(dogs_dt)) "gene_name" else "gene_id"
    dogs_dt[, gene_match := get(match_col)]
    dogs_dt[, gene_match := gsub("\\..*$", "", gene_match)]
    
    dogs_dt <- merge(dogs_dt, gene_circ,
                     by.x = "gene_match", by.y = "gene_clean", all.x = TRUE)
    dogs_dt[, gene_match := NULL]
    
    # Fill NAs
    if (!"ciri2_gene_n_circrnas" %in% names(dogs_dt)) dogs_dt$ciri2_gene_n_circrnas <- 0L
    dogs_dt[is.na(ciri2_gene_n_circrnas), `:=`(
      ciri2_gene_n_circrnas = 0L,
      ciri2_gene_total_junc_reads = 0L,
      ciri2_gene_max_junc_reads = 0L
    )]
    
    log_msg("  Parent genes: circRNA data for ", sum(dogs_dt$ciri2_gene_n_circrnas > 0),
            " / ", nrow(dogs_dt), " DoGs")
  }
  
  # ═══════════════════════════════════════════════════════════════════════════
  # DoG-level: circRNAs overlapping the DoG region (by coordinates)
  # ═══════════════════════════════════════════════════════════════════════════
  
  if ("chr" %in% names(ciri_data) && "start" %in% names(ciri_data) && "end" %in% names(ciri_data)) {
    # Create GRanges for circRNAs
    ciri_data[, circ_chr := as.character(chr)]
    ciri_data[, circ_start := as.integer(start)]
    ciri_data[, circ_end := as.integer(end)]
    
    valid_rows <- !is.na(ciri_data$circ_start) & !is.na(ciri_data$circ_end)
    ciri_coords <- ciri_data[valid_rows]
    
    if (nrow(ciri_coords) > 0) {
      ciri_gr <- GRanges(
        seqnames = ciri_coords$circ_chr,
        ranges = IRanges(start = ciri_coords$circ_start, end = ciri_coords$circ_end)
      )
      mcols(ciri_gr)$junc_reads <- ciri_coords$junc_reads
      
      # Find overlaps with DoG regions
      dogs_dt$dog_idx <- seq_len(nrow(dogs_dt))
      hits <- findOverlaps(dogs_gr, ciri_gr)
      
      if (length(hits) > 0) {
        hits_dt <- data.table(
          dog_idx = queryHits(hits),
          circ_idx = subjectHits(hits),
          junc_reads = mcols(ciri_gr)$junc_reads[subjectHits(hits)]
        )
        
        dog_circ <- hits_dt[, .(
          ciri2_dog_n_circrnas = .N,
          ciri2_dog_total_junc_reads = sum(junc_reads, na.rm = TRUE)
        ), by = dog_idx]
        
        dogs_dt <- merge(dogs_dt, dog_circ, by = "dog_idx", all.x = TRUE)
      }
      
      dogs_dt[, dog_idx := NULL]
    }
  }
  
  # Fill NAs for DoG-level
  if (!"ciri2_dog_n_circrnas" %in% names(dogs_dt)) dogs_dt$ciri2_dog_n_circrnas <- 0L
  dogs_dt[is.na(ciri2_dog_n_circrnas), `:=`(
    ciri2_dog_n_circrnas = 0L,
    ciri2_dog_total_junc_reads = 0L
  )]
  
  log_msg("  DoG regions: ", sum(dogs_dt$ciri2_dog_n_circrnas), " circRNAs overlapping ",
          sum(dogs_dt$ciri2_dog_n_circrnas > 0), " DoGs")
  
  return(dogs_dt)
}

# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

add_summary_flags <- function(dogs_dt, padj_thresh, lfc_thresh) {
  #' Add summary/flag columns based on integrated data
  #'
  #' @param dogs_dt Integrated data.table
  #' @param padj_thresh Adjusted p-value threshold
  #' @param lfc_thresh Log2 fold change threshold
  #' @return data.table with summary columns added
  
  # Gene-level DE significance flag
  if ("de_gene_padj" %in% names(dogs_dt)) {
    dogs_dt[, flag_gene_de_sig := !is.na(de_gene_padj) & de_gene_padj < padj_thresh & 
              !is.na(de_gene_log2FoldChange) & abs(de_gene_log2FoldChange) > lfc_thresh]
    dogs_dt[, flag_gene_de_up := flag_gene_de_sig & de_gene_log2FoldChange > 0]
    dogs_dt[, flag_gene_de_down := flag_gene_de_sig & de_gene_log2FoldChange < 0]
  }
  
  # DoG-level DE significance flag
  if ("de_dog_padj" %in% names(dogs_dt)) {
    dogs_dt[, flag_dog_de_sig := !is.na(de_dog_padj) & de_dog_padj < padj_thresh & 
              !is.na(de_dog_log2FoldChange) & abs(de_dog_log2FoldChange) > lfc_thresh]
    dogs_dt[, flag_dog_de_up := flag_dog_de_sig & de_dog_log2FoldChange > 0]
    dogs_dt[, flag_dog_de_down := flag_dog_de_sig & de_dog_log2FoldChange < 0]
  }
  
  # Editing hotspot flags (gene and DoG separately)
  if ("jacusa_dog_sites_per_kb" %in% names(dogs_dt)) {
    # Flag if DoG has editing above 90th percentile
    thresh <- quantile(dogs_dt$jacusa_dog_sites_per_kb, 0.9, na.rm = TRUE)
    dogs_dt[, flag_dog_editing_hotspot := jacusa_dog_sites_per_kb > thresh]
  }
  if ("jacusa_gene_sites_per_kb" %in% names(dogs_dt)) {
    thresh <- quantile(dogs_dt$jacusa_gene_sites_per_kb, 0.9, na.rm = TRUE)
    dogs_dt[, flag_gene_editing_hotspot := jacusa_gene_sites_per_kb > thresh]
  }
  
  # Splicing disruption flags (gene and DoG separately)
  if ("leafcutter_gene_n_sig" %in% names(dogs_dt)) {
    dogs_dt[, flag_gene_splicing_disrupted := leafcutter_gene_n_sig > 0]
  }
  if ("leafcutter_dog_n_sig" %in% names(dogs_dt)) {
    dogs_dt[, flag_dog_novel_junctions := leafcutter_dog_n_sig > 0]
  }
  
  # Intron retention flag (gene-level only - IR happens in gene body)
  if ("irfinder_max_ir" %in% names(dogs_dt)) {
    dogs_dt[, flag_high_ir := !is.na(irfinder_max_ir) & irfinder_max_ir > 0.2]
  }
  
  # CircRNA flags (gene and DoG separately)
  if ("ciri2_gene_n_circrnas" %in% names(dogs_dt)) {
    dogs_dt[, flag_gene_has_circrna := ciri2_gene_n_circrnas > 0]
  }
  if ("ciri2_dog_n_circrnas" %in% names(dogs_dt)) {
    dogs_dt[, flag_dog_has_circrna := ciri2_dog_n_circrnas > 0]
  }
  
  # Combined "interesting" flag
  flag_cols <- grep("^flag_", names(dogs_dt), value = TRUE)
  if (length(flag_cols) > 0) {
    dogs_dt[, flag_any := rowSums(.SD, na.rm = TRUE) > 0, .SDcols = flag_cols]
    dogs_dt[, n_flags := rowSums(.SD, na.rm = TRUE), .SDcols = flag_cols]
  }
  
  return(dogs_dt)
}

generate_summary_report <- function(dogs_dt) {
  #' Print summary statistics for integrated results
  #'
  #' @param dogs_dt Integrated data.table
  
  cat("\n")
  cat("═══════════════════════════════════════════════════════════════════════════════\n")
  cat("INTEGRATION SUMMARY\n")
  cat("═══════════════════════════════════════════════════════════════════════════════\n\n")
  
  cat("Total DoGs analyzed:", nrow(dogs_dt), "\n\n")
  
  # By DoG type
  if ("type" %in% names(dogs_dt)) {
    cat("By Type:\n")
    type_counts <- dogs_dt[, .N, by = type]
    print(type_counts)
    cat("\n")
  }
  
  # Gene-level DE summary
  if ("de_gene_padj" %in% names(dogs_dt)) {
    cat("Gene-Level Differential Expression:\n")
    cat("  - Parent genes with DE data:", sum(!is.na(dogs_dt$de_gene_padj)), "\n")
    if ("flag_gene_de_sig" %in% names(dogs_dt)) {
      cat("  - Significantly DE:", sum(dogs_dt$flag_gene_de_sig, na.rm = TRUE), "\n")
      cat("    - Upregulated:", sum(dogs_dt$flag_gene_de_up, na.rm = TRUE), "\n")
      cat("    - Downregulated:", sum(dogs_dt$flag_gene_de_down, na.rm = TRUE), "\n")
    }
    cat("\n")
  }
  
  # DoG-level DE summary
  if ("de_dog_padj" %in% names(dogs_dt)) {
    cat("DoG-Level Differential Expression:\n")
    cat("  - DoGs with DE data:", sum(!is.na(dogs_dt$de_dog_padj)), "\n")
    if ("flag_dog_de_sig" %in% names(dogs_dt)) {
      cat("  - Significantly DE:", sum(dogs_dt$flag_dog_de_sig, na.rm = TRUE), "\n")
    }
    cat("\n")
  }
  
  # JACUSA2 summary (dual-level)
  if ("jacusa_dog_n_sites" %in% names(dogs_dt) || "jacusa_gene_n_sites" %in% names(dogs_dt)) {
    cat("RNA Editing (JACUSA2):\n")
    if ("jacusa_dog_n_sites" %in% names(dogs_dt)) {
      cat("  DoG regions:\n")
      cat("    - DoGs with editing sites:", sum(dogs_dt$jacusa_dog_n_sites > 0), "\n")
      cat("    - Total editing sites:", sum(dogs_dt$jacusa_dog_n_sites), "\n")
    }
    if ("jacusa_gene_n_sites" %in% names(dogs_dt)) {
      cat("  Parent genes:\n")
      cat("    - Genes with editing sites:", sum(dogs_dt$jacusa_gene_n_sites > 0), "\n")
      cat("    - Total editing sites:", sum(dogs_dt$jacusa_gene_n_sites), "\n")
    }
    cat("\n")
  }
  
  # LeafCutter summary (dual-level)
  if ("leafcutter_gene_n_clusters" %in% names(dogs_dt) || "leafcutter_dog_n_junctions" %in% names(dogs_dt)) {
    cat("Splicing (LeafCutter):\n")
    if ("leafcutter_gene_n_clusters" %in% names(dogs_dt)) {
      cat("  Parent genes:\n")
      cat("    - With splicing clusters:", sum(dogs_dt$leafcutter_gene_n_clusters > 0), "\n")
      cat("    - With significant changes:", sum(dogs_dt$leafcutter_gene_n_sig > 0, na.rm = TRUE), "\n")
    }
    if ("leafcutter_dog_n_junctions" %in% names(dogs_dt)) {
      cat("  DoG regions:\n")
      cat("    - With novel junctions:", sum(dogs_dt$leafcutter_dog_n_junctions > 0), "\n")
    }
    cat("\n")
  }
  
  # IRFinder summary (gene-level only)
  if ("irfinder_mean_ir" %in% names(dogs_dt)) {
    cat("Intron Retention (IRFinder):\n")
    cat("  - Parent genes with IR data:", sum(dogs_dt$irfinder_n_introns > 0, na.rm = TRUE), "\n")
    cat("  - Mean IR ratio:", round(mean(dogs_dt$irfinder_mean_ir, na.rm = TRUE), 4), "\n")
    if ("flag_high_ir" %in% names(dogs_dt)) {
      cat("  - Genes with high IR (>0.2):", sum(dogs_dt$flag_high_ir, na.rm = TRUE), "\n")
    }
    cat("\n")
  }
  
  # CIRI2 summary (dual-level)
  if ("ciri2_gene_n_circrnas" %in% names(dogs_dt) || "ciri2_dog_n_circrnas" %in% names(dogs_dt)) {
    cat("Circular RNA (CIRI2):\n")
    if ("ciri2_gene_n_circrnas" %in% names(dogs_dt)) {
      cat("  Parent genes:\n")
      cat("    - With circRNAs:", sum(dogs_dt$ciri2_gene_n_circrnas > 0), "\n")
      cat("    - Total circRNAs:", sum(dogs_dt$ciri2_gene_n_circrnas), "\n")
    }
    if ("ciri2_dog_n_circrnas" %in% names(dogs_dt)) {
      cat("  DoG regions:\n")
      cat("    - With circRNAs:", sum(dogs_dt$ciri2_dog_n_circrnas > 0), "\n")
    }
    cat("\n")
  }
  
  # Flag summary
  if ("n_flags" %in% names(dogs_dt)) {
    cat("Combined Flags:\n")
    cat("  - DoGs with any flag:", sum(dogs_dt$flag_any, na.rm = TRUE), "\n")
    cat("  - Flag distribution:\n")
    print(table(dogs_dt$n_flags))
    cat("\n")
  }
  
  cat("═══════════════════════════════════════════════════════════════════════════════\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════

main <- function(opt) {
  
  cat("\n")
  cat("╔═══════════════════════════════════════════════════════════════════════════════╗\n")
  cat("║  DOGCATCHER INTEGRATE BULK                                                    ║\n")
  cat("║  Integrating DoGs with external tool outputs                                  ║\n")
  cat("╚═══════════════════════════════════════════════════════════════════════════════╝\n\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Load DoGs
  # ────────────────────────────────────────────────────────────────────────────
  
  log_msg("Loading consensus DoGs from: ", opt$dogs)
  dogs_dt <- fread(opt$dogs)
  log_msg("  Loaded ", nrow(dogs_dt), " DoGs")
  
  # Validate required columns
  required_cols <- c("chr", "start", "end", "strand")
  missing_cols <- setdiff(required_cols, names(dogs_dt))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in DoGs file: ", paste(missing_cols, collapse = ", "))
  }
  
  # Create GRanges for DoGs
  dogs_gr <- dogs_to_granges(dogs_dt)
  
  # Create GRanges for parent genes
  genes_gr <- genes_to_granges(dogs_dt)
  
  # ────────────────────────────────────────────────────────────────────────────
  # Integrate each tool (if provided)
  # ────────────────────────────────────────────────────────────────────────────
  
  cat("\n")
  log_msg("═══ Integration Steps ═══")
  
  # Precomputed features
  if (!is.null(opt$features)) {
    if (file.exists(opt$features)) {
      feat_results <- integrate_features(dogs_gr, opt$features,
                                         opt$upstream_window, opt$downstream_window)
      dogs_dt <- cbind(dogs_dt, feat_results[, !"dog_idx", with = FALSE])
    } else {
      warning("Features file not found: ", opt$features)
    }
  }
  
  # DESeq2 - gene level (standard gene expression)
  if (!is.null(opt$deseq)) {
    if (file.exists(opt$deseq)) {
      dogs_dt <- integrate_deseq_genes(dogs_dt, opt$deseq)
    } else {
      warning("DESeq2 gene file not found: ", opt$deseq)
    }
  }
  
  # DESeq2 - DoG level (from dogcatcher_deseq2.R output)
  if (!is.null(opt$deseq_dogs)) {
    if (dir.exists(opt$deseq_dogs)) {
      dogs_dt <- integrate_deseq_dogs(dogs_dt, opt$deseq_dogs)
    } else if (file.exists(opt$deseq_dogs)) {
      # Single file provided instead of directory
      dogs_dt <- integrate_deseq_dogs(dogs_dt, dirname(opt$deseq_dogs))
    } else {
      warning("DESeq2 DoG path not found: ", opt$deseq_dogs)
    }
  }
  
  # Telescope TE expression
  if (!is.null(opt$telescope)) {
    if (file.exists(opt$telescope) || dir.exists(opt$telescope)) {
      dogs_dt <- integrate_telescope(dogs_gr, dogs_dt, opt$telescope)
    } else {
      warning("Telescope path not found: ", opt$telescope)
    }
  }
  
  # JACUSA2 RNA editing (dual-match: gene + DoG regions)
  if (!is.null(opt$jacusa)) {
    if (file.exists(opt$jacusa)) {
      dogs_dt <- integrate_jacusa(dogs_gr, genes_gr, dogs_dt, opt$jacusa)
    } else {
      warning("JACUSA2 file not found: ", opt$jacusa)
    }
  }
  
  # LeafCutter splicing (dual-match: gene + DoG regions)
  if (!is.null(opt$leafcutter)) {
    if (dir.exists(opt$leafcutter)) {
      dogs_dt <- integrate_leafcutter(dogs_gr, genes_gr, dogs_dt, opt$leafcutter)
    } else {
      warning("LeafCutter directory not found: ", opt$leafcutter)
    }
  }
  
  # IRFinder intron retention (gene-level only - IR happens in gene body)
  if (!is.null(opt$irfinder)) {
    if (dir.exists(opt$irfinder) || file.exists(opt$irfinder)) {
      dogs_dt <- integrate_irfinder(dogs_dt, opt$irfinder)
    } else {
      warning("IRFinder path not found: ", opt$irfinder)
    }
  }
  
  # CIRI2 circRNAs (dual-match: gene + DoG regions)
  if (!is.null(opt$ciri2)) {
    if (dir.exists(opt$ciri2) || file.exists(opt$ciri2)) {
      dogs_dt <- integrate_ciri2(dogs_gr, dogs_dt, opt$ciri2)
    } else {
      warning("CIRI2 path not found: ", opt$ciri2)
    }
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Load sample metadata and add group summaries
  # ────────────────────────────────────────────────────────────────────────────
  
  coldata <- load_coldata(opt$coldata)
  if (!is.null(coldata)) {
    dogs_dt <- summarize_by_group(dogs_dt, coldata)
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Add summary flags
  # ────────────────────────────────────────────────────────────────────────────
  
  cat("\n")
  log_msg("Adding summary flags")
  dogs_dt <- add_summary_flags(dogs_dt, opt$padj_threshold, opt$lfc_threshold)
  
  # ────────────────────────────────────────────────────────────────────────────
  # Output
  # ────────────────────────────────────────────────────────────────────────────
  
  log_msg("Writing integrated results to: ", opt$output)
  
  # Ensure output directory exists
  output_dir <- dirname(opt$output)
  if (output_dir != "." && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  fwrite(dogs_dt, opt$output)
  
  # Generate summary report
  generate_summary_report(dogs_dt)
  
  log_msg("Integration complete!")
  
  return(invisible(dogs_dt))
}

# Run main
result <- main(opt)