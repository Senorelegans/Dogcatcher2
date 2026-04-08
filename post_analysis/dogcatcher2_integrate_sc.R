#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER INTEGRATE SC
#
# Integrates DoG calls with single-cell (pseudobulk) analysis tool outputs
#
# Designed for snRNA-seq/scRNA-seq data processed with cell type-aware tools:
#   - Stellarscope: TE expression per cell type (pseudobulk DESeq2)
#   - JACUSA2: RNA editing on pooled BAMs per cell type
#   - MARVEL: Splicing + intron retention per cell type
#   - CIRI2: CircRNA on pooled BAMs per cell type
#
# Key difference from bulk: results are organized BY CELL TYPE
#
# Output columns use dual-matching (gene-level and DoG-level) with cell type:
#   stellarscope_{celltype}_n_tes, stellarscope_{celltype}_total_counts
#   jacusa_{celltype}_gene_n_sites, jacusa_{celltype}_dog_n_sites
#   marvel_{celltype}_n_events, marvel_{celltype}_psi_change
#   ciri2_{celltype}_gene_n_circrnas, ciri2_{celltype}_dog_n_circrnas
#
# Usage:
#   Rscript dogcatcher_integrate_sc.R \
#     --dogs consensus_results.csv \
#     --output integrated_sc.csv \
#     --cell_types "Astrocyte,Microglia,Neuron,Oligodendrocyte" \
#     --stellarscope stellarscope_out/ \
#     --jacusa jacusa_out/ \
#     --marvel marvel_out/ \
#     --ciri2 ciri2_out/
#
# Directory structure expected:
#   stellarscope_out/
#   ├── Astrocyte/
#   │   └── deseq2_results.csv
#   ├── Microglia/
#   │   └── deseq2_results.csv
#   └── ...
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
              help = "Consensus DoGs CSV from dogcatcher_filter.R [required]"),
  make_option(c("-o", "--output"), type = "character", default = "integrated_sc.csv",
              help = "Output integrated CSV [default: integrated_sc.csv]"),
  
  # Sample/cell metadata
  make_option(c("--coldata"), type = "character", default = NULL,
              help = "Sample metadata CSV with columns: sample, condition, group, cell_type (optional)"),
  
  # Cell type specification
  make_option(c("--cell_types"), type = "character", default = NULL,
              help = "Comma-separated list of cell types to integrate [auto-detect if not specified]"),
  
  # Tool inputs (all optional - process only what's provided)
  make_option(c("--features"), type = "character", default = NULL,
              help = "Precomputed features RDS from dog_genome_precompute_features.R"),
  make_option(c("--deseq_genes"), type = "character", default = NULL,
              help = "Directory with gene-level DESeq2 results (per cell type subdirs)"),
  make_option(c("--deseq_dogs"), type = "character", default = NULL,
              help = "Directory with DoG-level DESeq2 results from dogcatcher_deseq2.R"),
  make_option(c("--stellarscope"), type = "character", default = NULL,
              help = "Directory with Stellarscope TE quantification (per cell type subdirs)"),
  make_option(c("--jacusa"), type = "character", default = NULL,
              help = "Directory with JACUSA2 editing results (per cell type subdirs)"),
  make_option(c("--marvel"), type = "character", default = NULL,
              help = "Directory with MARVEL splicing/IR results (per cell type subdirs)"),
  make_option(c("--ciri2"), type = "character", default = NULL,
              help = "Directory with CIRI2 circRNA results (per cell type subdirs)"),
  
  # Thresholds
  make_option(c("--padj_threshold"), type = "numeric", default = 0.05,
              help = "Adjusted p-value threshold for significance [default: 0.05]"),
  make_option(c("--lfc_threshold"), type = "numeric", default = 0.5,
              help = "Log2 fold change threshold [default: 0.5]"),
  make_option(c("--psi_threshold"), type = "numeric", default = 0.1,
              help = "PSI change threshold for splicing [default: 0.1]"),
  
  # Feature window sizes
  make_option(c("--upstream_window"), type = "integer", default = 5000,
              help = "Window upstream of DoG for feature annotation [default: 5000]"),
  make_option(c("--downstream_window"), type = "integer", default = 5000,
              help = "Window downstream of DoG for feature annotation [default: 5000]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# Validate required args
if (is.null(opt$dogs)) {
  stop("--dogs is required")
}

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

dogs_to_granges <- function(dogs_df) {
  #' Convert DoGs data.frame to GRanges
  gr <- GRanges(
    seqnames = dogs_df$chr,
    ranges = IRanges(start = dogs_df$start, end = dogs_df$end),
    strand = dogs_df$strand
  )
  mcols(gr) <- dogs_df[, !names(dogs_df) %in% c("chr", "start", "end", "strand"), 
                        with = FALSE]
  return(gr)
}

genes_to_granges <- function(dogs_df) {
  #' Convert parent genes from DoGs data.frame to GRanges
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
  tryCatch(
    fread(file, ...),
    error = function(e) {
      warning("Failed to read: ", file, " - ", e$message)
      return(NULL)
    }
  )
}

load_coldata <- function(coldata_file) {
  #' Load sample/cell metadata
  #'
  #' Expected columns for single-cell:
  #'   sample - sample identifier (required)
  #'   cell_type - cell type (optional, can also auto-detect)
  #'   condition - experimental condition (optional)
  #'   group - 6-char group code like CONTRL, ADTDPA (optional)
  #'   n_cells - number of cells (optional, for pseudobulk)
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
  log_msg("  Loaded ", nrow(coldata), " sample/cell-type combinations")
  
  if ("cell_type" %in% names(coldata)) {
    cts <- unique(coldata$cell_type)
    log_msg("  Cell types: ", paste(cts, collapse = ", "))
  }
  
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

summarize_by_group_sc <- function(dogs_dt, coldata, cell_types) {
  #' Add group-level summary columns for single-cell data
  #'
  #' @param dogs_dt Integrated DoG data
  #' @param coldata Sample metadata
  #' @param cell_types Cell types analyzed
  #' @return data.table with group summary columns added
  
  if (is.null(coldata)) {
    return(dogs_dt)
  }
  
  result <- copy(dogs_dt)
  
  # Add metadata info
  if ("group" %in% names(coldata)) {
    groups <- unique(coldata$group)
    result$available_groups <- paste(groups, collapse = ";")
    log_msg("Adding group info: ", paste(groups, collapse = ", "))
  }
  
  if ("condition" %in% names(coldata)) {
    conditions <- unique(coldata$condition)
    result$available_conditions <- paste(conditions, collapse = ";")
  }
  
  # Cell types analyzed
  result$cell_types_analyzed <- paste(cell_types, collapse = ";")
  
  # If coldata has cell_type × condition info, we can calculate sample coverage
  if ("cell_type" %in% names(coldata) && "condition" %in% names(coldata)) {
    coverage <- coldata[, .(n_samples = .N), by = .(cell_type, condition)]
    result$sample_coverage <- paste(
      paste0(coverage$cell_type, ":", coverage$condition, "=", coverage$n_samples),
      collapse = ";"
    )
  }
  
  return(result)
}

detect_cell_types <- function(base_dir) {
  #' Auto-detect cell types from subdirectory names
  if (!dir.exists(base_dir)) return(character(0))
  
  subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)
  # Filter out common non-cell-type directories
  subdirs <- subdirs[!subdirs %in% c("logs", "tmp", "temp", "scripts", "config")]
  return(subdirs)
}

make_colname <- function(base, cell_type) {
  #' Create safe column name with cell type
  #' e.g., "jacusa_dog_n_sites" + "Astrocyte" -> "jacusa_Astrocyte_dog_n_sites"
  paste0(gsub("^([^_]+)_", "\\1_", base), cell_type, "_", gsub("^[^_]+_", "", base))
}

# ══════════════════════════════════════════════════════════════════════════════
# INTEGRATION FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

integrate_features <- function(dogs_gr, features_file, upstream_window, downstream_window) {
  #' Integrate precomputed genomic features (same as bulk version)
  log_msg("Loading precomputed features from: ", features_file)
  
  features <- readRDS(features_file)
  
  if (is.null(features) || length(features) == 0) {
    warning("No features loaded from RDS")
    return(data.table(dog_idx = seq_along(dogs_gr)))
  }
  
  result <- data.table(dog_idx = seq_along(dogs_gr))
  
  # Process each feature type
  for (feat_name in names(features)) {
    feat_gr <- features[[feat_name]]
    
    if (length(feat_gr) == 0) next
    
    # Count overlaps
    hits <- countOverlaps(dogs_gr, feat_gr)
    result[[paste0("feat_", feat_name, "_count")]] <- hits
    result[[paste0("feat_", feat_name, "_present")]] <- hits > 0
  }
  
  log_msg("  Integrated ", length(features), " feature types")
  return(result)
}

integrate_deseq_genes_sc <- function(dogs_dt, deseq_dir, cell_types) {
  #' Integrate gene-level DESeq2 results per cell type
  #'
  #' Expects directory structure:
  #'   deseq_dir/CellType/results.csv
  #'
  #' Adds columns: de_{celltype}_gene_log2FC, de_{celltype}_gene_padj
  
  log_msg("Loading gene-level DESeq2 results from: ", deseq_dir)
  
  result <- copy(dogs_dt)
  
  for (ct in cell_types) {
    ct_dir <- file.path(deseq_dir, ct)
    
    if (!dir.exists(ct_dir)) {
      log_msg("  Skipping ", ct, " - directory not found")
      next
    }
    
    # Find DE result files
    de_files <- list.files(ct_dir, pattern = "\\.csv$|\\.tsv$", full.names = TRUE)
    
    if (length(de_files) == 0) {
      log_msg("  Skipping ", ct, " - no result files")
      next
    }
    
    # Load and combine results
    de_data <- rbindlist(lapply(de_files, safe_fread), fill = TRUE)
    
    if (is.null(de_data) || nrow(de_data) == 0) next
    
    # Identify gene and stat columns
    gene_col <- intersect(c("gene", "gene_name", "gene_id", "GeneID", "Symbol"), 
                          names(de_data))[1]
    lfc_col <- intersect(c("log2FoldChange", "logFC", "log2FC", "lfc"), 
                         names(de_data))[1]
    padj_col <- intersect(c("padj", "FDR", "adj.P.Val", "p.adjust", "qvalue"), 
                          names(de_data))[1]
    
    if (is.na(gene_col) || is.na(lfc_col) || is.na(padj_col)) {
      warning("Could not identify columns in DE results for ", ct)
      next
    }
    
    # Take most significant result per gene
    de_data <- de_data[order(get(padj_col))]
    de_data <- de_data[!duplicated(get(gene_col))]
    
    # Create column names for this cell type
    lfc_colname <- paste0("de_", ct, "_gene_log2FC")
    padj_colname <- paste0("de_", ct, "_gene_padj")
    
    # Prepare for merge
    de_subset <- de_data[, .(
      gene_match = get(gene_col),
      lfc_val = get(lfc_col),
      padj_val = get(padj_col)
    )]
    setnames(de_subset, c("lfc_val", "padj_val"), c(lfc_colname, padj_colname))
    
    # Match by gene_name
    result <- merge(result, de_subset, by.x = "gene_name", by.y = "gene_match", all.x = TRUE)
    
    n_matched <- sum(!is.na(result[[lfc_colname]]))
    log_msg("  ", ct, ": matched ", n_matched, " genes")
  }
  
  return(result)
}

integrate_deseq_dogs_sc <- function(dogs_dt, deseq_dir, cell_types) {
  #' Integrate DoG-level DESeq2 results per cell type
  #'
  #' Expects output from dogcatcher_deseq2.R organized by cell type
  #' Adds columns: de_{celltype}_dog_log2FC, de_{celltype}_dog_padj
  
  log_msg("Loading DoG-level DESeq2 results from: ", deseq_dir)
  
  result <- copy(dogs_dt)
  
  for (ct in cell_types) {
    ct_dir <- file.path(deseq_dir, ct)
    
    if (!dir.exists(ct_dir)) {
      log_msg("  Skipping ", ct, " - directory not found")
      next
    }
    
    # Find DE result files (from dogcatcher_deseq2.R)
    de_files <- list.files(ct_dir, pattern = "_vs_.*\\.csv$", full.names = TRUE)
    
    if (length(de_files) == 0) next
    
    # Load and combine
    de_data <- rbindlist(lapply(de_files, function(f) {
      df <- safe_fread(f)
      if (!is.null(df)) df$source_file <- basename(f)
      return(df)
    }), fill = TRUE)
    
    if (is.null(de_data) || nrow(de_data) == 0) next
    
    # The 'gene' column should be the dog_id (e.g., DOG_TP53)
    id_col <- intersect(c("gene", "gene_id", "GeneID", "dog_id"), names(de_data))[1]
    lfc_col <- intersect(c("log2FoldChange", "logFC", "log2FC"), names(de_data))[1]
    padj_col <- intersect(c("padj", "FDR", "adj.P.Val"), names(de_data))[1]
    
    if (is.na(id_col)) next
    
    # Take most significant per DoG
    de_data <- de_data[order(get(padj_col))]
    de_data <- de_data[!duplicated(get(id_col))]
    
    # Column names
    lfc_colname <- paste0("de_", ct, "_dog_log2FC")
    padj_colname <- paste0("de_", ct, "_dog_padj")
    
    de_subset <- de_data[, .(
      dog_match = get(id_col),
      lfc_val = if (!is.na(lfc_col)) get(lfc_col) else NA_real_,
      padj_val = if (!is.na(padj_col)) get(padj_col) else NA_real_
    )]
    setnames(de_subset, c("lfc_val", "padj_val"), c(lfc_colname, padj_colname))
    
    # Match by dog_id
    result <- merge(result, de_subset, by.x = "dog_id", by.y = "dog_match", all.x = TRUE)
    
    n_matched <- sum(!is.na(result[[lfc_colname]]))
    log_msg("  ", ct, ": matched ", n_matched, " DoGs")
  }
  
  return(result)
}

integrate_stellarscope <- function(dogs_gr, dogs_dt, stellarscope_dir, cell_types) {
  #' Integrate Stellarscope TE expression per cell type
  #'
  #' Stellarscope outputs TE counts per cell type (pseudobulk mode)
  #' We summarize TEs overlapping each DoG
  #'
  #' Adds columns: stellar_{celltype}_n_tes, stellar_{celltype}_total_counts
  
  log_msg("Loading Stellarscope results from: ", stellarscope_dir)
  
  result <- copy(dogs_dt)
  
  for (ct in cell_types) {
    ct_dir <- file.path(stellarscope_dir, ct)
    
    if (!dir.exists(ct_dir)) {
      log_msg("  Skipping ", ct, " - directory not found")
      next
    }
    
    # Find Stellarscope output files
    count_files <- list.files(ct_dir, pattern = "report\\.tsv$|counts\\.tsv$",
                              full.names = TRUE, recursive = TRUE)
    
    if (length(count_files) == 0) {
      log_msg("  Skipping ", ct, " - no count files")
      next
    }
    
    # Load counts
    all_counts <- rbindlist(lapply(count_files, safe_fread), fill = TRUE)
    
    if (is.null(all_counts) || nrow(all_counts) == 0) next
    
    # Stellarscope columns: transcript (TE locus), final_count, etc.
    te_col <- intersect(c("transcript", "locus", "TE"), names(all_counts))[1]
    count_col <- intersect(c("final_count", "count", "est_count"), names(all_counts))[1]
    
    if (is.na(te_col) || is.na(count_col)) {
      warning("Could not identify TE/count columns for ", ct)
      next
    }
    
    # Aggregate counts
    te_summary <- all_counts[, .(
      total_counts = sum(get(count_col), na.rm = TRUE),
      n_tes = sum(get(count_col) > 0, na.rm = TRUE)
    )]
    
    # Add summary stats to result
    result[[paste0("stellar_", ct, "_total_counts")]] <- te_summary$total_counts
    result[[paste0("stellar_", ct, "_n_tes")]] <- te_summary$n_tes
    
    log_msg("  ", ct, ": ", te_summary$n_tes, " TEs, ", 
            round(te_summary$total_counts), " total counts")
  }
  
  # Note: Full integration with DoG overlaps requires TE annotation GTF
  # TODO: Add --te_gtf parameter for coordinate-based TE-DoG overlap
  
  return(result)
}

integrate_jacusa_sc <- function(dogs_gr, genes_gr, dogs_dt, jacusa_dir, cell_types) {
  #' Integrate JACUSA2 RNA editing per cell type - DUAL MATCHING
  #'
  #' JACUSA2 run on pooled BAMs per cell type
  #' Matches editing sites to both DoG regions and parent genes
  #'
  #' Adds columns per cell type:
  #'   jacusa_{ct}_dog_n_sites, jacusa_{ct}_dog_sites_per_kb
  #'   jacusa_{ct}_gene_n_sites, jacusa_{ct}_gene_sites_per_kb
  
  log_msg("Loading JACUSA2 results from: ", jacusa_dir)
  
  result <- copy(dogs_dt)
  result$dog_idx <- seq_len(nrow(result))
  
  for (ct in cell_types) {
    ct_path <- file.path(jacusa_dir, ct)
    
    # Find BED file
    if (dir.exists(ct_path)) {
      bed_files <- list.files(ct_path, pattern = "\\.bed$", full.names = TRUE)
      if (length(bed_files) == 0) next
      jacusa_file <- bed_files[1]
    } else if (file.exists(paste0(ct_path, ".bed"))) {
      jacusa_file <- paste0(ct_path, ".bed")
    } else {
      log_msg("  Skipping ", ct, " - no JACUSA2 file found")
      next
    }
    
    jacusa <- safe_fread(jacusa_file)
    if (is.null(jacusa) || nrow(jacusa) == 0) next
    
    # Parse BED format
    if (ncol(jacusa) >= 6) {
      names(jacusa)[1:6] <- c("chr", "start", "end", "name", "score", "strand")
    } else if (ncol(jacusa) >= 3) {
      names(jacusa)[1:3] <- c("chr", "start", "end")
      jacusa$strand <- "*"
    }
    
    # Convert to GRanges (BED is 0-based)
    jacusa_gr <- GRanges(
      seqnames = jacusa$chr,
      ranges = IRanges(start = jacusa$start + 1, end = jacusa$end),
      strand = jacusa$strand
    )
    
    # ── DoG-level overlap ──
    hits_dog <- findOverlaps(dogs_gr, jacusa_gr)
    
    dog_col <- paste0("jacusa_", ct, "_dog_n_sites")
    result[[dog_col]] <- 0L
    
    if (length(hits_dog) > 0) {
      hit_counts <- table(queryHits(hits_dog))
      result[[dog_col]][as.integer(names(hit_counts))] <- as.integer(hit_counts)
    }
    
    # DoG density
    dog_lengths <- result$end - result$start
    result[[paste0("jacusa_", ct, "_dog_sites_per_kb")]] <- 
      result[[dog_col]] / (dog_lengths / 1000)
    
    # ── Gene-level overlap ──
    hits_gene <- findOverlaps(genes_gr, jacusa_gr)
    
    gene_col <- paste0("jacusa_", ct, "_gene_n_sites")
    result[[gene_col]] <- 0L
    
    if (length(hits_gene) > 0) {
      hit_counts <- table(queryHits(hits_gene))
      result[[gene_col]][as.integer(names(hit_counts))] <- as.integer(hit_counts)
    }
    
    # Gene density
    gene_lengths <- result$gene_end - result$gene_start
    result[[paste0("jacusa_", ct, "_gene_sites_per_kb")]] <- 
      result[[gene_col]] / (gene_lengths / 1000)
    
    log_msg("  ", ct, ": ", sum(result[[dog_col]]), " sites in DoGs, ",
            sum(result[[gene_col]]), " sites in genes")
  }
  
  result[, dog_idx := NULL]
  return(result)
}

integrate_marvel_sc <- function(dogs_gr, genes_gr, dogs_dt, marvel_dir, cell_types) {
  #' Integrate MARVEL splicing + intron retention per cell type - DUAL MATCHING
  #'
  #' MARVEL handles both differential splicing and intron retention
  #' Outputs per cell type comparison
  #'
  #' Adds columns per cell type:
  #'   marvel_{ct}_gene_n_events, marvel_{ct}_gene_n_sig
  #'   marvel_{ct}_gene_mean_psi_change
  #'   marvel_{ct}_dog_n_junctions
  
  log_msg("Loading MARVEL results from: ", marvel_dir)
  
  result <- copy(dogs_dt)
  result$dog_idx <- seq_len(nrow(result))
  
  for (ct in cell_types) {
    ct_dir <- file.path(marvel_dir, ct)
    
    if (!dir.exists(ct_dir)) {
      log_msg("  Skipping ", ct, " - directory not found")
      next
    }
    
    # MARVEL output files
    # Look for differential splicing results
    ds_files <- list.files(ct_dir, pattern = "SplicingDE|differential.*splicing",
                           full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
    
    if (length(ds_files) == 0) {
      # Try generic pattern
      ds_files <- list.files(ct_dir, pattern = "\\.csv$|\\.tsv$|\\.txt$",
                             full.names = TRUE, recursive = TRUE)
    }
    
    if (length(ds_files) == 0) {
      log_msg("  Skipping ", ct, " - no MARVEL output files")
      next
    }
    
    # Load splicing data
    splice_data <- rbindlist(lapply(ds_files, function(f) {
      df <- safe_fread(f)
      if (!is.null(df)) df$source <- basename(f)
      return(df)
    }), fill = TRUE)
    
    if (is.null(splice_data) || nrow(splice_data) == 0) next
    
    # Identify columns
    # MARVEL typically has: gene_id, tran_id, event_type, psi_*, p.val, etc.
    gene_col <- intersect(c("gene_id", "gene_short_name", "gene_name", "gene"),
                          names(splice_data))[1]
    pval_col <- intersect(c("p.val", "pvalue", "p_value", "pval"),
                          names(splice_data))[1]
    psi_col <- intersect(c("delta_psi", "deltaPSI", "psi_diff", "mean_diff"),
                         names(splice_data))[1]
    
    # Coordinate columns for junction-level matching
    chr_col <- intersect(c("chr", "seqnames", "chromosome"), names(splice_data))[1]
    start_col <- intersect(c("start", "coord_start"), names(splice_data))[1]
    end_col <- intersect(c("end", "coord_end"), names(splice_data))[1]
    
    # ── Gene-level aggregation ──
    if (!is.na(gene_col)) {
      splice_data[, gene_clean := get(gene_col)]
      splice_data[, gene_clean := gsub("\\..*$", "", gene_clean)]
      
      # Aggregate per gene
      gene_stats <- splice_data[, .(
        n_events = .N,
        n_sig = if (!is.na(pval_col)) sum(get(pval_col) < 0.05, na.rm = TRUE) else 0L,
        mean_psi_change = if (!is.na(psi_col)) mean(abs(get(psi_col)), na.rm = TRUE) else NA_real_
      ), by = gene_clean]
      
      # Column names
      n_events_col <- paste0("marvel_", ct, "_gene_n_events")
      n_sig_col <- paste0("marvel_", ct, "_gene_n_sig")
      psi_col_name <- paste0("marvel_", ct, "_gene_mean_psi_change")
      
      setnames(gene_stats, c("n_events", "n_sig", "mean_psi_change"),
               c(n_events_col, n_sig_col, psi_col_name))
      
      result <- merge(result, gene_stats, by.x = "gene_name", by.y = "gene_clean", all.x = TRUE)
      
      # Fill NAs
      result[is.na(get(n_events_col)), (n_events_col) := 0L]
      result[is.na(get(n_sig_col)), (n_sig_col) := 0L]
      
      log_msg("  ", ct, ": matched ", sum(result[[n_events_col]] > 0), " genes with splicing events")
    }
    
    # ── DoG-level junction overlap ──
    if (!is.na(chr_col) && !is.na(start_col) && !is.na(end_col)) {
      # Create GRanges for splice junctions
      splice_data[, c("j_chr", "j_start", "j_end") := .(
        as.character(get(chr_col)),
        as.integer(get(start_col)),
        as.integer(get(end_col))
      )]
      
      valid_rows <- !is.na(splice_data$j_start) & !is.na(splice_data$j_end)
      splice_coords <- splice_data[valid_rows]
      
      if (nrow(splice_coords) > 0) {
        splice_gr <- GRanges(
          seqnames = splice_coords$j_chr,
          ranges = IRanges(start = splice_coords$j_start, end = splice_coords$j_end)
        )
        
        hits <- findOverlaps(dogs_gr, splice_gr)
        
        junc_col <- paste0("marvel_", ct, "_dog_n_junctions")
        result[[junc_col]] <- 0L
        
        if (length(hits) > 0) {
          hit_counts <- table(queryHits(hits))
          result[[junc_col]][as.integer(names(hit_counts))] <- as.integer(hit_counts)
        }
        
        log_msg("  ", ct, ": ", sum(result[[junc_col]]), " junctions in DoG regions")
      }
    }
  }
  
  result[, dog_idx := NULL]
  return(result)
}

integrate_ciri2_sc <- function(dogs_gr, dogs_dt, ciri2_dir, cell_types) {
  #' Integrate CIRI2 circRNA per cell type - DUAL MATCHING
  #'
  #' CIRI2 run on pooled BAMs per cell type
  #'
  #' Adds columns per cell type:
  #'   ciri2_{ct}_gene_n_circrnas, ciri2_{ct}_gene_total_junc
  #'   ciri2_{ct}_dog_n_circrnas
  
  log_msg("Loading CIRI2 results from: ", ciri2_dir)
  
  result <- copy(dogs_dt)
  result$dog_idx <- seq_len(nrow(result))
  
  for (ct in cell_types) {
    ct_path <- file.path(ciri2_dir, ct)
    
    # Find CIRI2 output
    if (dir.exists(ct_path)) {
      ciri_files <- list.files(ct_path, pattern = "\\.ciri$|\\.txt$",
                               full.names = TRUE, recursive = TRUE)
      if (length(ciri_files) == 0) next
    } else if (file.exists(ct_path)) {
      ciri_files <- ct_path
    } else {
      log_msg("  Skipping ", ct, " - no CIRI2 files found")
      next
    }
    
    # Load CIRI2 data
    ciri_data <- rbindlist(lapply(ciri_files, function(f) {
      df <- safe_fread(f, skip = 0)
      if (is.null(df)) return(NULL)
      # Skip header if present
      if (nrow(df) > 0 && grepl("circRNA_ID|chr", df[[1]][1], ignore.case = TRUE)) {
        df <- safe_fread(f, skip = 1)
      }
      return(df)
    }), fill = TRUE)
    
    if (is.null(ciri_data) || nrow(ciri_data) == 0) next
    
    # Standardize columns
    ciri_cols <- c("circRNA_ID", "chr", "start", "end", "junction_reads",
                   "SM_MS_SMS", "non_junction_reads", "junction_ratio",
                   "circRNA_type", "gene_id", "strand")
    
    if (ncol(ciri_data) >= 11) {
      setnames(ciri_data, names(ciri_data)[1:11], ciri_cols)
    }
    
    # Get junction reads
    junc_col <- intersect(c("junction_reads", "#junction_reads"), names(ciri_data))[1]
    if (is.na(junc_col)) junc_col <- names(ciri_data)[5]
    ciri_data[, junc_reads := as.numeric(get(junc_col))]
    
    # ── Gene-level aggregation ──
    gene_col <- intersect(c("gene_id", "gene"), names(ciri_data))[1]
    
    if (!is.na(gene_col)) {
      ciri_data[, gene_clean := gsub(",.*$", "", get(gene_col))]
      
      gene_circ <- ciri_data[, .(
        n_circrnas = .N,
        total_junc = sum(junc_reads, na.rm = TRUE)
      ), by = gene_clean]
      
      n_circ_col <- paste0("ciri2_", ct, "_gene_n_circrnas")
      junc_col_name <- paste0("ciri2_", ct, "_gene_total_junc")
      
      setnames(gene_circ, c("n_circrnas", "total_junc"), c(n_circ_col, junc_col_name))
      
      # Match by gene_name
      result[, gene_match := gsub("\\..*$", "", gene_name)]
      result <- merge(result, gene_circ, by.x = "gene_match", by.y = "gene_clean", all.x = TRUE)
      result[, gene_match := NULL]
      
      result[is.na(get(n_circ_col)), (n_circ_col) := 0L]
      result[is.na(get(junc_col_name)), (junc_col_name) := 0L]
      
      log_msg("  ", ct, " genes: ", sum(result[[n_circ_col]] > 0), " with circRNAs")
    }
    
    # ── DoG-level coordinate overlap ──
    if ("chr" %in% names(ciri_data) && "start" %in% names(ciri_data)) {
      ciri_data[, c("c_chr", "c_start", "c_end") := .(
        as.character(chr),
        as.integer(start),
        as.integer(end)
      )]
      
      valid_rows <- !is.na(ciri_data$c_start) & !is.na(ciri_data$c_end)
      ciri_coords <- ciri_data[valid_rows]
      
      if (nrow(ciri_coords) > 0) {
        ciri_gr <- GRanges(
          seqnames = ciri_coords$c_chr,
          ranges = IRanges(start = ciri_coords$c_start, end = ciri_coords$c_end)
        )
        
        hits <- findOverlaps(dogs_gr, ciri_gr)
        
        dog_circ_col <- paste0("ciri2_", ct, "_dog_n_circrnas")
        result[[dog_circ_col]] <- 0L
        
        if (length(hits) > 0) {
          hit_counts <- table(queryHits(hits))
          result[[dog_circ_col]][as.integer(names(hit_counts))] <- as.integer(hit_counts)
        }
        
        log_msg("  ", ct, " DoGs: ", sum(result[[dog_circ_col]]), " circRNAs overlapping")
      }
    }
  }
  
  result[, dog_idx := NULL]
  return(result)
}

# ══════════════════════════════════════════════════════════════════════════════
# SUMMARY FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

add_summary_flags_sc <- function(dogs_dt, cell_types, padj_thresh, lfc_thresh, psi_thresh) {
  #' Add summary flags per cell type and combined
  
  result <- copy(dogs_dt)
  
  for (ct in cell_types) {
    # Gene DE flag
    padj_col <- paste0("de_", ct, "_gene_padj")
    lfc_col <- paste0("de_", ct, "_gene_log2FC")
    if (padj_col %in% names(result) && lfc_col %in% names(result)) {
      flag_col <- paste0("flag_", ct, "_gene_de_sig")
      result[[flag_col]] <- !is.na(result[[padj_col]]) & 
                            result[[padj_col]] < padj_thresh &
                            !is.na(result[[lfc_col]]) & 
                            abs(result[[lfc_col]]) > lfc_thresh
    }
    
    # DoG DE flag
    padj_col <- paste0("de_", ct, "_dog_padj")
    lfc_col <- paste0("de_", ct, "_dog_log2FC")
    if (padj_col %in% names(result) && lfc_col %in% names(result)) {
      flag_col <- paste0("flag_", ct, "_dog_de_sig")
      result[[flag_col]] <- !is.na(result[[padj_col]]) & 
                            result[[padj_col]] < padj_thresh &
                            !is.na(result[[lfc_col]]) & 
                            abs(result[[lfc_col]]) > lfc_thresh
    }
    
    # Splicing flag
    sig_col <- paste0("marvel_", ct, "_gene_n_sig")
    if (sig_col %in% names(result)) {
      flag_col <- paste0("flag_", ct, "_splicing_sig")
      result[[flag_col]] <- !is.na(result[[sig_col]]) & result[[sig_col]] > 0
    }
    
    # Editing hotspot flag (top 10% per cell type)
    edit_col <- paste0("jacusa_", ct, "_dog_sites_per_kb")
    if (edit_col %in% names(result)) {
      thresh <- quantile(result[[edit_col]], 0.9, na.rm = TRUE)
      flag_col <- paste0("flag_", ct, "_editing_hotspot")
      result[[flag_col]] <- !is.na(result[[edit_col]]) & result[[edit_col]] > thresh
    }
    
    # CircRNA flag
    circ_col <- paste0("ciri2_", ct, "_gene_n_circrnas")
    if (circ_col %in% names(result)) {
      flag_col <- paste0("flag_", ct, "_has_circrna")
      result[[flag_col]] <- !is.na(result[[circ_col]]) & result[[circ_col]] > 0
    }
  }
  
  # Combined flags across all cell types
  flag_cols <- grep("^flag_", names(result), value = TRUE)
  if (length(flag_cols) > 0) {
    result[, flag_any := rowSums(.SD, na.rm = TRUE) > 0, .SDcols = flag_cols]
    result[, n_flags := rowSums(.SD, na.rm = TRUE), .SDcols = flag_cols]
    result[, n_celltypes_flagged := rowSums(.SD, na.rm = TRUE), 
           .SDcols = grep("^flag_.*_de_sig$", names(result), value = TRUE)]
  }
  
  return(result)
}

generate_summary_report_sc <- function(dogs_dt, cell_types) {
  #' Print summary by cell type
  
  cat("\n")
  cat("═══════════════════════════════════════════════════════════════════════════════\n")
  cat("SINGLE-CELL INTEGRATION SUMMARY\n")
  cat("═══════════════════════════════════════════════════════════════════════════════\n\n")
  
  cat("Total DoGs analyzed:", nrow(dogs_dt), "\n")
  cat("Cell types:", paste(cell_types, collapse = ", "), "\n\n")
  
  # Summary per cell type
  for (ct in cell_types) {
    cat("────────────────────────────────────────────────────────────────────────────────\n")
    cat("Cell Type: ", ct, "\n")
    cat("────────────────────────────────────────────────────────────────────────────────\n")
    
    # Gene DE
    padj_col <- paste0("de_", ct, "_gene_padj")
    if (padj_col %in% names(dogs_dt)) {
      n_tested <- sum(!is.na(dogs_dt[[padj_col]]))
      flag_col <- paste0("flag_", ct, "_gene_de_sig")
      n_sig <- if (flag_col %in% names(dogs_dt)) sum(dogs_dt[[flag_col]], na.rm = TRUE) else 0
      cat("  Gene DE: ", n_tested, " tested, ", n_sig, " significant\n")
    }
    
    # DoG DE
    padj_col <- paste0("de_", ct, "_dog_padj")
    if (padj_col %in% names(dogs_dt)) {
      n_tested <- sum(!is.na(dogs_dt[[padj_col]]))
      flag_col <- paste0("flag_", ct, "_dog_de_sig")
      n_sig <- if (flag_col %in% names(dogs_dt)) sum(dogs_dt[[flag_col]], na.rm = TRUE) else 0
      cat("  DoG DE: ", n_tested, " tested, ", n_sig, " significant\n")
    }
    
    # JACUSA2
    dog_col <- paste0("jacusa_", ct, "_dog_n_sites")
    gene_col <- paste0("jacusa_", ct, "_gene_n_sites")
    if (dog_col %in% names(dogs_dt)) {
      cat("  Editing: ", sum(dogs_dt[[dog_col]], na.rm = TRUE), " sites in DoGs, ",
          sum(dogs_dt[[gene_col]], na.rm = TRUE), " sites in genes\n")
    }
    
    # MARVEL
    events_col <- paste0("marvel_", ct, "_gene_n_events")
    sig_col <- paste0("marvel_", ct, "_gene_n_sig")
    if (events_col %in% names(dogs_dt)) {
      cat("  Splicing: ", sum(dogs_dt[[events_col]] > 0, na.rm = TRUE), " genes with events, ",
          sum(dogs_dt[[sig_col]] > 0, na.rm = TRUE), " with significant changes\n")
    }
    
    # CIRI2
    gene_circ <- paste0("ciri2_", ct, "_gene_n_circrnas")
    dog_circ <- paste0("ciri2_", ct, "_dog_n_circrnas")
    if (gene_circ %in% names(dogs_dt)) {
      cat("  CircRNA: ", sum(dogs_dt[[gene_circ]] > 0, na.rm = TRUE), " genes, ",
          sum(dogs_dt[[dog_circ]] > 0, na.rm = TRUE), " DoG overlaps\n")
    }
    
    cat("\n")
  }
  
  # Combined summary
  if ("n_flags" %in% names(dogs_dt)) {
    cat("═══════════════════════════════════════════════════════════════════════════════\n")
    cat("COMBINED SUMMARY\n")
    cat("═══════════════════════════════════════════════════════════════════════════════\n")
    cat("  DoGs with any flag:", sum(dogs_dt$flag_any, na.rm = TRUE), "\n")
    cat("  Flag distribution:\n")
    print(table(dogs_dt$n_flags))
    
    if ("n_celltypes_flagged" %in% names(dogs_dt)) {
      cat("\n  Cell types with DE per DoG:\n")
      print(table(dogs_dt$n_celltypes_flagged))
    }
  }
  
  cat("═══════════════════════════════════════════════════════════════════════════════\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════

main <- function(opt) {
  
  cat("\n")
  cat("╔═══════════════════════════════════════════════════════════════════════════════╗\n")
  cat("║  DOGCATCHER INTEGRATE SC                                                      ║\n")
  cat("║  Single-Cell (Pseudobulk) Integration                                         ║\n")
  cat("╚═══════════════════════════════════════════════════════════════════════════════╝\n\n")
  
  # ────────────────────────────────────────────────────────────────────────────
  # Load DoGs
  # ────────────────────────────────────────────────────────────────────────────
  
  log_msg("Loading consensus DoGs from: ", opt$dogs)
  dogs_dt <- fread(opt$dogs)
  log_msg("  Loaded ", nrow(dogs_dt), " DoGs")
  
  # Validate required columns
  required_cols <- c("chr", "start", "end", "strand", "gene_name")
  missing_cols <- setdiff(required_cols, names(dogs_dt))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  # Create GRanges
  dogs_gr <- dogs_to_granges(dogs_dt)
  genes_gr <- genes_to_granges(dogs_dt)
  
  # ────────────────────────────────────────────────────────────────────────────
  # Determine cell types
  # ────────────────────────────────────────────────────────────────────────────
  
  if (!is.null(opt$cell_types)) {
    cell_types <- trimws(strsplit(opt$cell_types, ",")[[1]])
    log_msg("Using specified cell types: ", paste(cell_types, collapse = ", "))
  } else {
    # Auto-detect from first available tool directory
    detect_dirs <- c(opt$deseq_genes, opt$deseq_dogs, opt$stellarscope, 
                     opt$jacusa, opt$marvel, opt$ciri2)
    detect_dirs <- detect_dirs[!is.null(detect_dirs) & dir.exists(detect_dirs)]
    
    if (length(detect_dirs) > 0) {
      cell_types <- detect_cell_types(detect_dirs[1])
      log_msg("Auto-detected cell types: ", paste(cell_types, collapse = ", "))
    } else {
      stop("No cell types specified and could not auto-detect from directories")
    }
  }
  
  if (length(cell_types) == 0) {
    stop("No cell types to process")
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Integrate each tool
  # ────────────────────────────────────────────────────────────────────────────
  
  cat("\n")
  log_msg("═══ Integration Steps ═══")
  
  # Precomputed features (not cell-type specific)
  if (!is.null(opt$features) && file.exists(opt$features)) {
    feat_results <- integrate_features(dogs_gr, opt$features,
                                       opt$upstream_window, opt$downstream_window)
    dogs_dt <- cbind(dogs_dt, feat_results[, !"dog_idx", with = FALSE])
  }
  
  # Gene-level DESeq2 per cell type
  if (!is.null(opt$deseq_genes) && dir.exists(opt$deseq_genes)) {
    dogs_dt <- integrate_deseq_genes_sc(dogs_dt, opt$deseq_genes, cell_types)
  }
  
  # DoG-level DESeq2 per cell type
  if (!is.null(opt$deseq_dogs) && dir.exists(opt$deseq_dogs)) {
    dogs_dt <- integrate_deseq_dogs_sc(dogs_dt, opt$deseq_dogs, cell_types)
  }
  
  # Stellarscope TE expression per cell type
  if (!is.null(opt$stellarscope) && dir.exists(opt$stellarscope)) {
    dogs_dt <- integrate_stellarscope(dogs_gr, dogs_dt, opt$stellarscope, cell_types)
  }
  
  # JACUSA2 RNA editing per cell type
  if (!is.null(opt$jacusa) && dir.exists(opt$jacusa)) {
    dogs_dt <- integrate_jacusa_sc(dogs_gr, genes_gr, dogs_dt, opt$jacusa, cell_types)
  }
  
  # MARVEL splicing/IR per cell type
  if (!is.null(opt$marvel) && dir.exists(opt$marvel)) {
    dogs_dt <- integrate_marvel_sc(dogs_gr, genes_gr, dogs_dt, opt$marvel, cell_types)
  }
  
  # CIRI2 circRNAs per cell type
  if (!is.null(opt$ciri2) && dir.exists(opt$ciri2)) {
    dogs_dt <- integrate_ciri2_sc(dogs_gr, dogs_dt, opt$ciri2, cell_types)
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Load sample metadata and add group summaries
  # ────────────────────────────────────────────────────────────────────────────
  
  coldata <- load_coldata(opt$coldata)
  if (!is.null(coldata)) {
    dogs_dt <- summarize_by_group_sc(dogs_dt, coldata, cell_types)
  }
  
  # ────────────────────────────────────────────────────────────────────────────
  # Add summary flags
  # ────────────────────────────────────────────────────────────────────────────
  
  cat("\n")
  log_msg("Adding summary flags")
  dogs_dt <- add_summary_flags_sc(dogs_dt, cell_types, 
                                   opt$padj_threshold, opt$lfc_threshold, opt$psi_threshold)
  
  # ────────────────────────────────────────────────────────────────────────────
  # Output
  # ────────────────────────────────────────────────────────────────────────────
  
  log_msg("Writing integrated results to: ", opt$output)
  
  output_dir <- dirname(opt$output)
  if (output_dir != "." && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  fwrite(dogs_dt, opt$output)
  
  # Generate summary
  generate_summary_report_sc(dogs_dt, cell_types)
  
  log_msg("Integration complete!")
  
  return(invisible(dogs_dt))
}

# Run main
result <- main(opt)