#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER R - QUANTIFICATION AND DESEQ2
#
# Quantifies DoG/ADoG regions across samples using Rsubread featureCounts
# and runs DESeq2 for differential analysis
#
# Usage:
#   Rscript dogcatcher_deseq2.R \
#     --bam_dir /path/to/split/bams \
#     --contigs_dir /path/to/dogcatcher/contigs \
#     --output_dir /path/to/output \
#     --mode family \
#     --threads 8
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(Rsubread)
  library(DESeq2)
  library(data.table)
  library(optparse)
})

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════

option_list <- list(
  make_option(c("-b", "--bam_dir"), type = "character",
              default = "/scratch/alpine/mame5141/MAYO/scidentification",
              help = "Directory containing split BAM files"),
  make_option(c("-c", "--contigs_dir"), type = "character",
              default = "/scratch/alpine/mame5141/MAYO/dogcatcher/consensus/family",
              help = "Directory containing consensus GTFs from dogcatcher_filter.R"),
  make_option(c("-g", "--gtf"), type = "character",
              default = "/projects/mame5141/references/hg38/gencode_genes.gtf",
              help = "Gene annotation GTF for normalization (genes included in DESeq2 for proper size factors, then removed from results) [default: gencode_genes.gtf]"),
  make_option(c("-o", "--output_dir"), type = "character",
              default = "/scratch/alpine/mame5141/MAYO/dogcatcher/deseq2",
              help = "Output directory for DESeq2 results"),
  make_option(c("-m", "--mode"), type = "character", default = "family",
              help = "Mode: 'family' or 'celltype' [default: family]"),
  make_option(c("-t", "--threads"), type = "integer", default = 8,
              help = "Number of threads [default: 8]"),
  make_option(c("--padj"), type = "numeric", default = 0.05,
              help = "Adjusted p-value threshold [default: 0.05]"),
  make_option(c("--beds_only"), action = "store_true", default = FALSE,
              help = "Skip featureCounts/DESeq2, only regenerate BED files from existing CSVs")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ══════════════════════════════════════════════════════════════════════════════
# SAMPLE METADATA
# ══════════════════════════════════════════════════════════════════════════════

# Sample metadata (adjust as needed for your study)
sample_metadata <- data.frame(
  sample_id = c(
    "LP00479_ADNOTD_F_63", "LP00481_ADTDPA_F_91", "LP00482_ADTDPB_F_79",
    "LP00483_FTTDPA_F_79", "LP00484_FTTDPB_F_66", "LP00485_CONTRL_F_93",
    "LP00487_ADNOTD_F_95", "LP00489_CONTRL_F_85", "LP00491_FTTDPA_F_84",
    "LP00492_FTTDPB_F_71", "LP00493_ADTDPA_F_90", "LP00494_ADTDPB_F_91",
    "LP00457_CONTRL_M_80", "LP00495_ADNOTD_M_63", "LP00497_ADTDPA_M_78",
    "LP00498_ADTDPB_F_87", "LP00499_FTTDPA_M_71", "LP00500_FTTDPB_M_72",
    "LP00502_ADNOTD_M_62", "LP00504_ADTDPA_M_84", "LP00505_ADTDPB_M_84",
    "LP00506_FTTDPA_M_77", "LP00507_FTTDPB_M_55", "LP00508_CONTRL_M_89"
  ),
  stringsAsFactors = FALSE
)

# Parse sample info
sample_metadata$lp_number <- sapply(strsplit(sample_metadata$sample_id, "_"), `[`, 1)
sample_metadata$condition <- sapply(strsplit(sample_metadata$sample_id, "_"), `[`, 2)
sample_metadata$sex <- sapply(strsplit(sample_metadata$sample_id, "_"), `[`, 3)
sample_metadata$age <- as.integer(sapply(strsplit(sample_metadata$sample_id, "_"), `[`, 4))

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

find_bams_for_celltype <- function(bam_dir, mode, cell_type) {
  #' Find all BAM files for a specific cell type across samples
  
  pattern <- paste0("_", mode, "-", cell_type, "\\.bam$")
  bam_files <- list.files(bam_dir, pattern = pattern, full.names = TRUE)
  
  return(bam_files)
}

run_featurecounts <- function(bam_files, gtf_file, strandedness, threads) {
  #' Run Rsubread featureCounts
  #'
  #' @param bam_files Vector of BAM file paths
  #' @param gtf_file GTF annotation file
  #' @param strandedness 0=unstranded, 1=sense, 2=antisense
  #' @param threads Number of threads
  
  fc <- featureCounts(
    files = bam_files,
    annot.ext = gtf_file,
    isGTFAnnotationFile = TRUE,
    GTF.attrType = "gene_id",
    GTF.featureType = "gene",
    allowMultiOverlap = TRUE,
    isPairedEnd = FALSE,  # 10x Chromium 3' BAMs are single-end (R1=barcode/UMI, R2=cDNA)
    nthreads = threads,
    strandSpecific = strandedness
  )
  
  return(fc)
}

run_deseq2 <- function(counts, metadata, design_formula = ~ condition) {
  #' Run DESeq2 differential expression analysis
  #'
  #' @param counts Count matrix (genes x samples)
  #' @param metadata Sample metadata data.frame
  #' @param design_formula DESeq2 design formula
  
  # Ensure column order matches
  counts <- counts[, rownames(metadata), drop = FALSE]
  
  # Create DESeq2 dataset
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = design_formula
  )
  
  # Filter low counts
  dds <- dds[rowSums(counts(dds)) > 10, ]
  
  if (nrow(dds) == 0) {
    return(NULL)
  }
  
  # Run DESeq2
  dds <- DESeq(dds)
  
  return(dds)
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════

cat("════════════════════════════════════════════════════════════════════════════\n")
cat("DOGCATCHER R - QUANTIFICATION AND DESEQ2\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
cat("BAM dir:     ", opt$bam_dir, "\n")
cat("Contigs dir: ", opt$contigs_dir, "\n")
cat("Gene GTF:    ", opt$gtf, "\n")
cat("Output:      ", opt$output_dir, "\n")
cat("Mode:        ", opt$mode, "\n")
cat("Threads:     ", opt$threads, "\n")
if (opt$beds_only) cat("*** BEDS ONLY MODE ***\n")
cat("────────────────────────────────────────────────────────────────────────────\n\n")

# Create output directory
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# BEDS-ONLY MODE: skip to BED export using existing CSVs
# ══════════════════════════════════════════════════════════════════════════════

if (opt$beds_only) {
  cat("Skipping featureCounts/DESeq2 (--beds_only), jumping to BED export...\n\n")

  # Load GTFs
  gtf_files <- list(
    sense = list(path = file.path(opt$contigs_dir, "consensus_sense.gtf")),
    antisense = list(path = file.path(opt$contigs_dir, "consensus_antisense.gtf"))
  )

  # Find existing DESeq2 CSVs (exclude DOG_only and output subdirs)
  deseq_files <- list.files(opt$output_dir, pattern = "_vs_CONTRL\\.csv$",
                            recursive = TRUE, full.names = TRUE)
  deseq_files <- deseq_files[!grepl("DOG_only|_DOG_only\\.csv$|/all/|/DOG_only/", deseq_files)]
  cat("Found", length(deseq_files), "existing DESeq2 result files\n")

  if (length(deseq_files) == 0) {
    stop("No DESeq2 result files found in: ", opt$output_dir,
         "\nRun without --beds_only first.")
  }

} else {

# ══════════════════════════════════════════════════════════════════════════════
# FIND CELL TYPES
# ══════════════════════════════════════════════════════════════════════════════

cat("[1/5] Finding cell types...\n")

# Get unique cell types from BAM filenames
bam_pattern <- paste0("_", opt$mode, "-.*\\.bam$")
all_bams <- list.files(opt$bam_dir, pattern = bam_pattern)

# Extract cell types
cell_types <- unique(gsub(paste0(".*_", opt$mode, "-(.+)\\.bam$"), "\\1", all_bams))
cell_types <- cell_types[!grepl("\\.", cell_types)]  # Remove index files

cat("  Found", length(cell_types), "cell types:\n")
for (ct in cell_types) {
  cat("    -", ct, "\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# LOAD CONSENSUS GTFS (from dogcatcher_filter.R)
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[2/5] Loading consensus GTFs...\n")

# Sense GTF (DOG + POG) → featureCounts strandSpecific=1
# Antisense GTF (ADOG + APOG) → featureCounts strandSpecific=2
gtf_files <- list(
  sense = list(
    path = file.path(opt$contigs_dir, "consensus_sense.gtf"),
    strandedness = 1
  ),
  antisense = list(
    path = file.path(opt$contigs_dir, "consensus_antisense.gtf"),
    strandedness = 2
  )
)

# Check which exist
for (name in names(gtf_files)) {
  if (file.exists(gtf_files[[name]]$path)) {
    n_features <- length(readLines(gtf_files[[name]]$path))
    cat("  ", name, ": ", n_features, " features (strandSpecific=",
        gtf_files[[name]]$strandedness, ")\n", sep = "")
  } else {
    cat("  ", name, ": NOT FOUND (", gtf_files[[name]]$path, ")\n", sep = "")
    gtf_files[[name]] <- NULL
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# PROCESS EACH CELL TYPE
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[3/5] Quantifying DoGs for each cell type...\n")

# Check if gene GTF exists for normalization
has_gene_gtf <- file.exists(opt$gtf)
if (has_gene_gtf) {
  cat("  Gene GTF found: will include genes for DESeq2 normalization\n")
  cat("  (genes provide stable size factors; only DoG regions reported in results)\n")
} else {
  cat("  WARNING: Gene GTF not found at:", opt$gtf, "\n")
  cat("  DESeq2 will normalize using DoG counts only — size factors may be unreliable!\n")
  cat("  Provide --gtf to fix this.\n")
}

all_results <- list()

for (cell_type in cell_types) {
  cat("\n────────────────────────────────────────────────────────────────────────────\n")
  cat("Processing:", cell_type, "\n")
  cat("────────────────────────────────────────────────────────────────────────────\n")

  # Find BAMs for this cell type
  bam_files <- find_bams_for_celltype(opt$bam_dir, opt$mode, cell_type)

  if (length(bam_files) < 3) {
    cat("  Skipping: Only", length(bam_files), "samples (need >= 3)\n")
    next
  }

  cat("  Found", length(bam_files), "samples\n")

  # Create metadata for these samples
  bam_samples <- gsub(paste0("_", opt$mode, "-.*$"), "", basename(bam_files))
  ct_metadata <- sample_metadata[sample_metadata$sample_id %in% bam_samples, ]
  rownames(ct_metadata) <- ct_metadata$sample_id

  # Reorder to match BAM files
  ct_metadata <- ct_metadata[bam_samples, ]

  cat("  Conditions:", table(ct_metadata$condition), "\n")

  # ── Run featureCounts for each GTF ──
  ct_output_dir <- file.path(opt$output_dir, cell_type)
  dir.create(ct_output_dir, recursive = TRUE, showWarnings = FALSE)

  # Collect counts from both DoG GTFs for combined DESeq2
  all_counts_list <- list()

  for (gtf_name in names(gtf_files)) {
    if (is.null(gtf_files[[gtf_name]])) next

    gtf_path <- gtf_files[[gtf_name]]$path
    strandedness <- gtf_files[[gtf_name]]$strandedness

    cat("\n  Counting:", gtf_name, "(strandSpecific=", strandedness, ")\n")

    tryCatch({
      fc <- run_featurecounts(bam_files, gtf_path, strandedness, opt$threads)

      # Save counts
      counts_file <- file.path(ct_output_dir, paste0(gtf_name, "_counts.txt"))
      write.table(
        data.frame(GeneID = rownames(fc$counts), Length = fc$annotation$Length, fc$counts),
        counts_file, sep = "\t", quote = FALSE, row.names = FALSE
      )
      cat("    Saved counts:", basename(counts_file),
          "(", nrow(fc$counts), "features x", ncol(fc$counts), "samples )\n")

      # Store for combined DESeq2
      counts_matrix <- fc$counts
      colnames(counts_matrix) <- ct_metadata$sample_id
      all_counts_list[[gtf_name]] <- counts_matrix

    }, error = function(e) {
      cat("    Error:", e$message, "\n")
    })
  }

  # ── Count sense genes for normalization (stranded) ──
  # Use strandSpecific=1 (sense) to match the DoG counting and avoid
  # antisense noise. Sense gene counts provide stable size factors
  # so DESeq2 can properly normalize DoG counts across samples.
  gene_counts <- NULL
  if (has_gene_gtf && length(all_counts_list) > 0) {
    cat("\n  Counting: sense genes (for normalization, strandSpecific=1)\n")

    tryCatch({
      fc_genes <- featureCounts(
        files = bam_files,
        annot.ext = opt$gtf,
        isGTFAnnotationFile = TRUE,
        GTF.attrType = "gene_id",
        GTF.featureType = "gene",
        allowMultiOverlap = FALSE,
        isPairedEnd = FALSE,
        nthreads = opt$threads,
        strandSpecific = 1  # sense strand — matches 10x 3' stranded protocol
      )

      gene_counts <- fc_genes$counts
      colnames(gene_counts) <- ct_metadata$sample_id

      # Prefix gene rownames with GENE_ to avoid collisions with DoG IDs
      rownames(gene_counts) <- paste0("GENE_", rownames(gene_counts))

      # Save gene counts
      counts_file <- file.path(ct_output_dir, "gene_counts.txt")
      write.table(
        data.frame(GeneID = rownames(fc_genes$counts), Length = fc_genes$annotation$Length, fc_genes$counts),
        counts_file, sep = "\t", quote = FALSE, row.names = FALSE
      )
      cat("    Saved gene counts:", nrow(gene_counts), "genes x", ncol(gene_counts), "samples\n")

    }, error = function(e) {
      cat("    Error counting genes:", e$message, "\n")
      cat("    Falling back to DoG-only normalization\n")
    })
  }

  # ── Read-in correction: subtract upstream readthrough from gene counts ──
  # For genes where a global DoG extends into them, the gene's raw counts
  # include readthrough signal from the upstream gene. We estimate and subtract
  # this contribution before DESeq2 to avoid inflated expression and false DE.
  # Similar to ARTDeco's gene expression deconvolution (Roth et al., 2020).
  if (!is.null(gene_counts) && nrow(dog_counts_raw <- do.call(rbind, all_counts_list)) > 0) {
    # Find global DoGs from the consensus results
    consensus_csv <- file.path(opt$contigs_dir, "consensus_results.csv")
    if (file.exists(consensus_csv)) {
      consensus <- fread(consensus_csv)
      global_dogs <- consensus[type == "DOG" & global == TRUE &
                                !is.na(read_in_gene_id)]

      if (nrow(global_dogs) > 0) {
        cat("\n  Read-in correction: ", nrow(global_dogs), " global DoGs with read-in genes\n")

        n_corrected <- 0
        for (ri in seq_len(nrow(global_dogs))) {
          dog <- global_dogs[ri]
          # Find the read-in gene in the gene count matrix
          # Gene rows are prefixed with GENE_ in our matrix
          ri_gene_row <- paste0("GENE_", dog$read_in_gene_id)

          if (ri_gene_row %in% rownames(gene_counts)) {
            # Find the DoG row to estimate readthrough signal
            dog_row <- dog$dog_id
            if (dog_row %in% rownames(dog_counts_raw)) {
              # Estimate readthrough contribution to gene counts:
              # Scale DoG counts by the fraction of the gene body that the DoG overlaps
              dog_signal <- dog_counts_raw[dog_row, ]

              # Subtract from gene counts (floor at 0)
              original <- gene_counts[ri_gene_row, ]
              corrected <- pmax(0, original - dog_signal)
              gene_counts[ri_gene_row, ] <- corrected

              if (any(original != corrected)) n_corrected <- n_corrected + 1
            }
          }
        }
        cat("  Corrected counts for", n_corrected, "read-in genes\n")
      }
    }
  }

  # ── Run DESeq2 on combined gene + DoG counts ──
  # Strategy: include genes for proper size factor estimation, then
  # subset results to DoG/PoG/ADoG/APoG regions only
  if (length(all_counts_list) > 0) {
    dog_counts <- do.call(rbind, all_counts_list)

    # Combine genes + DoGs for normalization
    if (!is.null(gene_counts)) {
      combined_counts <- rbind(gene_counts, dog_counts)
      cat("\n  Combined count matrix:", nrow(gene_counts), "genes +",
          nrow(dog_counts), "DoG regions =", nrow(combined_counts), "total features x",
          ncol(combined_counts), "samples\n")
      cat("  (genes used for size factor estimation only — removed from results)\n")
      cat("  (read-in gene counts corrected for upstream readthrough)\n")
    } else {
      combined_counts <- dog_counts
      cat("\n  DoG-only count matrix:", nrow(combined_counts), "features x",
          ncol(combined_counts), "samples\n")
      cat("  WARNING: no gene counts for normalization\n")
    }

    # Track which rows are DoG regions (not genes)
    dog_row_ids <- rownames(dog_counts)

    # Only run DESeq2 if we have at least 2 conditions with 2+ samples each
    condition_counts <- table(ct_metadata$condition)
    if (sum(condition_counts >= 2) >= 2) {

      dds <- run_deseq2(combined_counts, ct_metadata)

      if (!is.null(dds)) {
        n_genes_kept <- sum(grepl("^GENE_", rownames(dds)))
        n_dogs_kept <- sum(!grepl("^GENE_", rownames(dds)))
        cat("    After low-count filter:", n_dogs_kept, "DoG regions +",
            n_genes_kept, "genes (for normalization)\n")

        # Get all pairwise contrasts vs CONTRL
        for (cond in unique(ct_metadata$condition)) {
          if (cond == "CONTRL") next

          tryCatch({
            res <- results(dds, contrast = c("condition", cond, "CONTRL"))
            res_df <- as.data.frame(res)
            res_df$gene_id <- rownames(res_df)

            # ── Split into gene rows and DOG rows ──
            gene_df <- res_df[grepl("^GENE_", res_df$gene_id), ]
            dog_df <- res_df[!grepl("^GENE_", res_df$gene_id), ]

            # Clean gene IDs (strip GENE_ prefix)
            gene_df$gene_id <- sub("^GENE_", "", gene_df$gene_id)

            # Parse the type from the gene_id prefix (DOG_, POG_, ADOG_, APOG_)
            dog_df$type <- sub("_.*", "", dog_df$gene_id)

            # ── Save DOG results (all types: DOG + POG + ADOG + APOG) ──
            write.csv(dog_df, file.path(ct_output_dir, paste0(cond, "_vs_CONTRL.csv")),
                      row.names = FALSE)

            # ── Save DOG-only results ──
            dog_only_df <- dog_df[dog_df$type == "DOG", ]
            if (nrow(dog_only_df) > 0) {
              write.csv(dog_only_df, file.path(ct_output_dir, paste0(cond, "_vs_CONTRL_DOG_only.csv")),
                        row.names = FALSE)
            }

            # ── Save gene results separately (for immune post-analysis) ──
            gene_out_dir <- file.path(ct_output_dir, "genes")
            dir.create(gene_out_dir, recursive = TRUE, showWarnings = FALSE)
            write.csv(gene_df, file.path(gene_out_dir, paste0(cond, "_vs_CONTRL_genes.csv")),
                      row.names = FALSE)
            cat("      Saved", nrow(gene_df), "gene results to genes/\n")

            # Count significant by type
            sig <- dog_df[!is.na(dog_df$padj) & dog_df$padj < opt$padj, ]
            n_sig <- nrow(sig)
            cat("      ", cond, "vs CONTRL:", n_sig, "significant")
            if (n_sig > 0) {
              type_counts <- table(sig$type)
              cat(" (", paste(names(type_counts), type_counts, sep = "=", collapse = ", "), ")")
            }
            cat("\n")

          }, error = function(e) {
            cat("      Warning:", cond, "vs CONTRL failed:", e$message, "\n")
          })
        }
      }
    } else {
      cat("    Skipping DESeq2: insufficient replicates\n")
    }
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# AGGREGATE ACROSS CELL TYPES
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[4/5] Creating summary tables...\n")

# Find all DESeq2 results (exclude DOG_only CSVs and output subdirs)
deseq_files <- list.files(opt$output_dir, pattern = "_vs_CONTRL\\.csv$",
                          recursive = TRUE, full.names = TRUE)
deseq_files <- deseq_files[!grepl("DOG_only|_DOG_only\\.csv$|/all/|/DOG_only/", deseq_files)]

if (length(deseq_files) > 0) {
  cat("  Found", length(deseq_files), "DESeq2 result files\n")

  # Create summary - one row per cell type x condition x region type
  summary_list <- lapply(deseq_files, function(f) {
    df <- read.csv(f)
    path_parts <- strsplit(f, "/")[[1]]
    cell_type <- path_parts[length(path_parts) - 1]

    # Parse filename: ADNOTD_vs_CONTRL.csv
    condition <- gsub("_vs_CONTRL.csv$", "", basename(f))

    # Summarize by type (DOG, POG, ADOG, APOG) within each file
    if (!"type" %in% names(df)) {
      df$type <- sub("_.*", "", df$gene_id)
    }

    type_summaries <- lapply(split(df, df$type), function(type_df) {
      data.frame(
        cell_type = cell_type,
        condition = condition,
        region_type = type_df$type[1],
        n_tested = nrow(type_df),
        n_sig_up = sum(type_df$padj < opt$padj & type_df$log2FoldChange > 0, na.rm = TRUE),
        n_sig_down = sum(type_df$padj < opt$padj & type_df$log2FoldChange < 0, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })

    do.call(rbind, type_summaries)
  })

  summary_df <- do.call(rbind, summary_list)
  summary_file <- file.path(opt$output_dir, "deseq2_summary.csv")
  write.csv(summary_df, summary_file, row.names = FALSE)
  cat("  Saved summary:", summary_file, "\n")

  # Print summary table
  cat("\n  Summary:\n")
  for (ct in unique(summary_df$cell_type)) {
    cat("  ", ct, ":\n")
    ct_df <- summary_df[summary_df$cell_type == ct, ]
    for (i in seq_len(nrow(ct_df))) {
      row <- ct_df[i, ]
      cat("    ", row$condition, " vs CONTRL | ", row$region_type, ": ",
          row$n_sig_up, " up, ", row$n_sig_down, " down (of ", row$n_tested, ")\n", sep = "")
    }
  }
}

} # end of if (!opt$beds_only)

# ══════════════════════════════════════════════════════════════════════════════
# EXPORT ALL BED FILES (full consensus coordinates + DESeq2 stats)
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[5/5] Exporting BED files with DESeq2 stats...\n")

load_gtf_coords <- function(gtf_file) {
  if (!file.exists(gtf_file)) return(NULL)
  lines <- readLines(gtf_file)
  if (length(lines) == 0) return(NULL)
  parsed <- do.call(rbind, lapply(lines, function(line) {
    fields <- strsplit(line, "\t")[[1]]
    attrs <- fields[9]
    data.frame(
      chr = fields[1], start = as.integer(fields[4]), end = as.integer(fields[5]),
      strand = fields[7],
      dog_id = sub('.*?gene_id "([^"]+)".*', "\\1", attrs, perl = TRUE),
      gene_name = sub('.*gene_name "([^"]+)".*', "\\1", attrs),
      region_type = sub('.*\\btype "([^"]+)".*', "\\1", attrs, perl = TRUE),
      global = sub('.*global "([^"]+)".*', "\\1", attrs),
      stringsAsFactors = FALSE
    )
  }))
  return(parsed)
}

BED_COLORS <- list(
  DOG_local = "0,0,255", DOG_global = "255,0,0",
  POG_local = "0,200,0", POG_global = "0,100,0",
  ADOG_local = "255,165,0", ADOG_global = "255,100,0",
  APOG_local = "128,0,128", APOG_global = "75,0,75"
)

coords <- NULL
for (gtf_name in names(gtf_files)) {
  if (is.null(gtf_files[[gtf_name]])) next
  gtf_coords <- load_gtf_coords(gtf_files[[gtf_name]]$path)
  if (!is.null(gtf_coords)) coords <- rbind(coords, gtf_coords)
}

# Helper: write a BED file from a merged data.frame
write_bed <- function(merged_df, bed_file, track_name) {
  writeLines(paste0('track name="', track_name, '" itemRgb="On"'), bed_file)
  bed <- data.frame(
    chr = merged_df$chr,
    start = merged_df$start - 1,
    end = merged_df$end,
    name = merged_df$bed_name,
    score = 0,
    strand = merged_df$strand,
    thickStart = merged_df$start - 1,
    thickEnd = merged_df$end,
    itemRgb = merged_df$color
  )
  bed <- bed[order(bed$chr, bed$start), ]
  write.table(bed, bed_file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE, append = TRUE)
  return(nrow(bed))
}

if (!is.null(coords) && nrow(coords) > 0) {
  cat("  Loaded", nrow(coords), "region coordinates\n")

  # Output dirs: all/, DOG_only/, genes/ — each with beds/ and csv/ subdirs
  for (subset_name in c("all", "DOG_only", "genes")) {
    dir.create(file.path(opt$output_dir, subset_name, "beds"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(opt$output_dir, subset_name, "csv"), recursive = TRUE, showWarnings = FALSE)
  }

  # ── Load gene coordinates from GTF for gene-level BEDs ──
  gene_coords <- NULL
  if (has_gene_gtf) {
    cat("  Loading gene coordinates from GTF for gene BEDs...\n")
    tryCatch({
      gtf_lines <- readLines(opt$gtf)
      gtf_lines <- gtf_lines[!grepl("^#", gtf_lines)]
      gene_lines <- gtf_lines[grepl("\tgene\t", gtf_lines)]
      if (length(gene_lines) > 0) {
        gene_coords <- do.call(rbind, lapply(gene_lines, function(line) {
          fields <- strsplit(line, "\t")[[1]]
          attrs <- fields[9]
          data.frame(
            chr = fields[1],
            start = as.integer(fields[4]),
            end = as.integer(fields[5]),
            strand = fields[7],
            gene_id = sub('.*gene_id "([^"]+)".*', "\\1", attrs, perl = TRUE),
            gene_name = sub('.*gene_name "([^"]+)".*', "\\1", attrs, perl = TRUE),
            stringsAsFactors = FALSE
          )
        }))
        cat("  Loaded", nrow(gene_coords), "gene coordinates\n")
      }
    }, error = function(e) {
      cat("  Warning: could not parse gene GTF for coordinates:", e$message, "\n")
    })
  }

  for (f in deseq_files) {
    df <- read.csv(f)
    path_parts <- strsplit(f, "/")[[1]]
    cell_type <- path_parts[length(path_parts) - 1]
    condition <- gsub("_vs_CONTRL.csv$", "", basename(f))

    # ── DOG/POG/ADOG/APOG BEDs ──
    merged <- merge(df, coords, by.x = "gene_id", by.y = "dog_id", all.x = TRUE)
    merged <- merged[!is.na(merged$chr), ]

    if (nrow(merged) > 0) {
      # Assign colors by type
      merged$color <- mapply(function(tp, gl) {
        key <- paste0(tp, "_", ifelse(gl == "true", "global", "local"))
        if (key %in% names(BED_COLORS)) BED_COLORS[[key]] else "0,0,0"
      }, merged$region_type, merged$global)

      # BED name includes padj and lfc
      merged$bed_name <- paste0(
        merged$gene_id, "|lfc=",
        round(merged$log2FoldChange, 2), "|padj=",
        ifelse(is.na(merged$padj), "NA", formatC(merged$padj, format = "e", digits = 1))
      )

      merged_sig <- merged[!is.na(merged$padj) & merged$padj < opt$padj, ]
      merged_dog <- merged[merged$region_type == "DOG", ]
      merged_dog_sig <- merged_dog[!is.na(merged_dog$padj) & merged_dog$padj < opt$padj, ]

      # Write DOG sets: {all, DOG_only} x {all, sig}
      dog_sets <- list(
        list(data = merged,         dir = "all",      suffix = "all",     label = "all types"),
        list(data = merged_sig,     dir = "all",      suffix = "sig",     label = "all types sig"),
        list(data = merged_dog,     dir = "DOG_only", suffix = "all",     label = "DOG only"),
        list(data = merged_dog_sig, dir = "DOG_only", suffix = "sig",     label = "DOG only sig")
      )

      for (s in dog_sets) {
        if (nrow(s$data) == 0) next

        ct_beds_dir <- file.path(opt$output_dir, s$dir, "beds", cell_type)
        dir.create(ct_beds_dir, recursive = TRUE, showWarnings = FALSE)
        bed_file <- file.path(ct_beds_dir, paste0(condition, "_vs_CONTRL_", s$suffix, ".bed"))
        track_name <- paste0(cell_type, "_", condition, "_vs_CONTRL_", s$suffix)
        n <- write_bed(s$data, bed_file, track_name)

        ct_csv_dir <- file.path(opt$output_dir, s$dir, "csv", cell_type)
        dir.create(ct_csv_dir, recursive = TRUE, showWarnings = FALSE)
        csv_file <- file.path(ct_csv_dir, paste0(condition, "_vs_CONTRL_", s$suffix, ".csv"))
        write.csv(s$data[, !names(s$data) %in% c("color", "bed_name")],
                  csv_file, row.names = FALSE)

        cat("    ", cell_type, "/", condition, " [", s$label, "]: ",
            n, " regions\n", sep = "")
      }
    }

    # ── Gene-level BEDs + CSVs ──
    gene_file <- file.path(opt$output_dir, cell_type, "genes",
                           paste0(condition, "_vs_CONTRL_genes.csv"))
    if (file.exists(gene_file) && !is.null(gene_coords)) {
      gene_df <- read.csv(gene_file)

      # Merge with gene coordinates (match on gene_id or gene_name)
      gene_merged <- merge(gene_df, gene_coords, by = "gene_id", all.x = TRUE)
      # Try gene_name if gene_id didn't match
      unmatched <- is.na(gene_merged$chr)
      if (any(unmatched) && "gene_name" %in% names(gene_coords)) {
        gene_merged2 <- merge(gene_df[unmatched, ], gene_coords,
                              by.x = "gene_id", by.y = "gene_name", all.x = TRUE)
        if (nrow(gene_merged2) > 0) {
          gene_merged[unmatched, names(gene_merged2)] <- gene_merged2
        }
      }

      gene_merged <- gene_merged[!is.na(gene_merged$chr), ]

      if (nrow(gene_merged) > 0) {
        gene_merged$color <- "50,50,50"  # Grey for genes
        gene_merged$region_type <- "GENE"
        gene_merged$global <- "false"
        gene_merged$bed_name <- paste0(
          gene_merged$gene_id, "|lfc=",
          round(gene_merged$log2FoldChange, 2), "|padj=",
          ifelse(is.na(gene_merged$padj), "NA", formatC(gene_merged$padj, format = "e", digits = 1))
        )

        gene_sig <- gene_merged[!is.na(gene_merged$padj) & gene_merged$padj < opt$padj, ]

        gene_sets <- list(
          list(data = gene_merged, suffix = "all", label = "genes all"),
          list(data = gene_sig,    suffix = "sig", label = "genes sig")
        )

        for (s in gene_sets) {
          if (nrow(s$data) == 0) next

          ct_beds_dir <- file.path(opt$output_dir, "genes", "beds", cell_type)
          dir.create(ct_beds_dir, recursive = TRUE, showWarnings = FALSE)
          bed_file <- file.path(ct_beds_dir, paste0(condition, "_vs_CONTRL_", s$suffix, ".bed"))
          track_name <- paste0(cell_type, "_", condition, "_genes_", s$suffix)
          n <- write_bed(s$data, bed_file, track_name)

          ct_csv_dir <- file.path(opt$output_dir, "genes", "csv", cell_type)
          dir.create(ct_csv_dir, recursive = TRUE, showWarnings = FALSE)
          csv_file <- file.path(ct_csv_dir, paste0(condition, "_vs_CONTRL_", s$suffix, ".csv"))
          write.csv(s$data[, !names(s$data) %in% c("color", "bed_name")],
                    csv_file, row.names = FALSE)

          cat("    ", cell_type, "/", condition, " [", s$label, "]: ",
              n, " genes\n", sep = "")
        }
      }
    }
  }
} else {
  cat("  No GTF coordinates found, skipping BED/CSV export\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ══════════════════════════════════════════════════════════════════════════════

cat("\n════════════════════════════════════════════════════════════════════════════\n")
cat("DOGCATCHER DESEQ2 COMPLETE\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
cat("\nOutput structure:\n")
cat("  ", opt$output_dir, "/\n")
cat("  ├── {CellType}/\n")
cat("  │   ├── sense_counts.txt              (DOG+POG featureCounts)\n")
cat("  │   ├── antisense_counts.txt          (ADOG+APOG featureCounts)\n")
cat("  │   ├── gene_counts.txt               (gene featureCounts)\n")
cat("  │   ├── {COND}_vs_CONTRL.csv          (DESeq2, all DOG types)\n")
cat("  │   ├── {COND}_vs_CONTRL_DOG_only.csv (DESeq2, DOGs only)\n")
cat("  │   └── genes/\n")
cat("  │       └── {COND}_vs_CONTRL_genes.csv (DESeq2, genes only)\n")
cat("  ├── all/                              (all DOG types: DOG+POG+ADOG+APOG)\n")
cat("  │   ├── beds/{CellType}/              (IGV-ready BEDs)\n")
cat("  │   │   ├── {COND}_vs_CONTRL_all.bed\n")
cat("  │   │   └── {COND}_vs_CONTRL_sig.bed\n")
cat("  │   └── csv/{CellType}/\n")
cat("  │       ├── {COND}_vs_CONTRL_all.csv\n")
cat("  │       └── {COND}_vs_CONTRL_sig.csv\n")
cat("  ├── DOG_only/                         (DOGs only)\n")
cat("  │   ├── beds/{CellType}/\n")
cat("  │   │   ├── {COND}_vs_CONTRL_all.bed\n")
cat("  │   │   └── {COND}_vs_CONTRL_sig.bed\n")
cat("  │   └── csv/{CellType}/\n")
cat("  │       ├── {COND}_vs_CONTRL_all.csv\n")
cat("  │       └── {COND}_vs_CONTRL_sig.csv\n")
cat("  ├── genes/                            (gene-level results)\n")
cat("  │   ├── beds/{CellType}/\n")
cat("  │   │   ├── {COND}_vs_CONTRL_all.bed\n")
cat("  │   │   └── {COND}_vs_CONTRL_sig.bed\n")
cat("  │   └── csv/{CellType}/\n")
cat("  │       ├── {COND}_vs_CONTRL_all.csv\n")
cat("  │       └── {COND}_vs_CONTRL_sig.csv\n")
cat("  └── deseq2_summary.csv\n")
cat("\nNormalization: genes included in DESeq2 for size factors\n")
cat("\nNext:\n")
cat("  Rscript dogcatcher_post_analysis.R --input_dir ", opt$output_dir, "\n", sep = "")
cat("  Rscript dogcatcher_immune_post_analysis.R --input_dir ", opt$output_dir, "\n", sep = "")
cat("\nDone!\n")
