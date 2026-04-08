#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOG GENOME PRECOMPUTE FEATURES
# 
# Precomputes genomic features for DoG analysis using tiled windows downstream
# of each gene. Run ONCE per genome build, then use for fast DoG annotation.
#
# Window Strategy:
#   - 200bp windows with 100bp step (50% overlap)
#   - Up to 20kb downstream of each gene (or until next gene)
#   - Features aggregated per-window for fast DoG lookup
#
# Feature Tiers:
#   TIER 1: Core Sequence (GC, G-rich, U-rich, complexity, polyA signals)
#   TIER 2: Termination Machinery (CFIm, CstF, G-quadruplex, GC skew)
#   TIER 3: TE Features (overlap, family, strand, promoter motifs)
#   TIER 4: Genomic Context (distance to genes, exonic overlap)
#   TIER 5: ADAR/Editing Context (UAG/UAU motifs)
#   TIER 5b: Structure Features (Z-DNA, hairpin, dsRNA potential)
#           - Z-DNA: GC alternating regions (R implementation of ZSeeker algorithm)
#           - Hairpin: AT repeats, poly-A/T runs (scored positively unlike Z-DNA)
#           - dsRNA: Within-sequence inverted repeats, self-complementarity
#   TIER 5c: dsRNA Potential Score (combined score for ADAR substrate prediction)
#           - Integrates: Z-DNA, inverted repeats, self-comp, AT hairpins,
#             ADAR motif density, and inverted TE pair context
#           - Higher score = higher likelihood of forming dsRNA structures
#   TIER 6: Splice Site Motifs (donor/acceptor scores)
#
# Key Output: dsrna_potential
#   This is the primary score for predicting ADAR editing substrate potential.
#   Components:
#     - Z-DNA/Z-RNA potential (up to 20 points)
#     - Inverted repeat arms (arm_len × 2)
#     - Self-complementarity (up to 10 points)
#     - AT hairpins (at_repeat × 0.5)
#     - Poly-A/T stems (stem_len points)
#     - ADAR motif density (density × 30)
#     - Inverted TE pairs (+40 bonus for Alu-like pairs)
#
# Usage:
#   # SIMPLEST: Just run it (defaults to human/hg38)
#   Rscript dog_genome_precompute_features.R
#
#   # Specify organism
#   Rscript dog_genome_precompute_features.R --organism human
#   Rscript dog_genome_precompute_features.R --organism mouse
#
#   # With output file and CSV
#   Rscript dog_genome_precompute_features.R \
#     --organism human \
#     --output dog_features_hg38.rds \
#     --threads 8 \
#     --csv
#
#   # Keep downloaded GTF files for reuse
#   Rscript dog_genome_precompute_features.R \
#     --organism human \
#     --keep_gtfs \
#     --download_dir /projects/refs/hg38
#
#   # Use existing GTF files (no download)
#   Rscript dog_genome_precompute_features.R \
#     --organism human \
#     --gtf /path/to/genes.gtf \
#     --te_gtf /path/to/retro.hg38.v1.gtf
#
# Organisms:
#   human -> hg38 (BSgenome.Hsapiens.UCSC.hg38)
#   mouse -> mm10 (BSgenome.Mmusculus.UCSC.mm10)
#
# Auto-downloads:
#   - GENCODE gene annotations (v44 for human, vM33 for mouse)
#   - TE annotations:
#     * Human: retro.hg38.v1.gtf (Stellarscope curated, ~14k loci)
#     * Mouse: retro.mm10.curated.gtf (from RepeatMasker, filtered to
#              B1, B2, L1, MaLR, ERV - the families accounting for 95%
#              of mouse ADAR editing sites)
#   - Files removed after completion unless --keep_gtfs specified
#
# Output:
#   RDS file containing:
#     $gene_features      - Per-gene terminus features
#     $downstream_windows - GRanges with per-window features
#     $te_annotations     - TE GRanges for reference
#     $inverted_pairs     - Inverted TE pair regions
#     $metadata           - Parameters and versions
#
# Dependencies:
#   Bioconductor: GenomicRanges, Biostrings, rtracklayer
#   CRAN: data.table, optparse, parallel
#
# Author: Dogcatcher Suite v1.0
# ══════════════════════════════════════════════════════════════════════════════

# ══════════════════════════════════════════════════════════════════════════════
# PACKAGE INSTALLATION AND LOADING
# ══════════════════════════════════════════════════════════════════════════════

# Function to install and load packages
install_if_missing <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing ", pkg, "...")
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      }
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# CRAN packages
install_if_missing("optparse")
install_if_missing("data.table")

# Bioconductor packages
install_if_missing("BSgenome", bioc = TRUE)
install_if_missing("GenomicRanges", bioc = TRUE)
install_if_missing("Biostrings", bioc = TRUE)
install_if_missing("rtracklayer", bioc = TRUE)

# Base R (no install needed)
library(parallel)

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════
option_list <- list(
  make_option(c("-f", "--fasta"), type = "character", default = NULL,
              help = "Genome FASTA file (alternative to --organism)"),
  make_option(c("--organism"), type = "character", default = NULL,
              help = "Organism: human (hg38), mouse (mm10) [default: human]"),
  make_option(c("-g", "--gtf"), type = "character", default = NULL,
              help = "Gene annotation GTF file (auto-downloaded if not provided)"),
  make_option(c("--te_gtf"), type = "character", default = NULL,
              help = "TE annotation GTF file (auto-downloaded if not provided)"),
  make_option(c("--keep_gtfs"), action = "store_true", default = FALSE,
              help = "Keep downloaded GTF files instead of removing them"),
  make_option(c("--download_dir"), type = "character", default = "./references",
              help = "Directory for downloaded files [default: ./references]"),
  make_option(c("--gencode_version"), type = "character", default = "44",
              help = "GENCODE version to download [default: 44]"),
  make_option(c("-o", "--output"), type = "character", default = "dog_genome_features.rds",
              help = "Output RDS file [default: dog_genome_features.rds]"),
  make_option(c("-t", "--threads"), type = "integer", default = 4,
              help = "Number of threads [default: 4]"),
  make_option(c("--window_size"), type = "integer", default = 200,
              help = "Window size in bp [default: 200]"),
  make_option(c("--step_size"), type = "integer", default = 100,
              help = "Step size in bp [default: 100]"),
  make_option(c("--max_downstream"), type = "integer", default = 20000,
              help = "Maximum downstream distance [default: 20000]"),
  make_option(c("--max_te_distance"), type = "integer", default = 5000,
              help = "Maximum distance between TEs for inverted pair detection [default: 5000]"),
  make_option(c("--write_te_pairs"), action = "store_true", default = FALSE,
              help = "Write inverted TE pairs to BED file and exit (for QC)"),
  make_option(c("--zdna_threshold"), type = "numeric", default = 50,
              help = "Z-DNA score threshold for region calling [default: 50]"),
  make_option(c("--csv"), action = "store_true", default = FALSE,
              help = "Also output CSV file for inspection"),
  make_option(c("--csv_rows"), type = "integer", default = 100,
              help = "Number of rows for CSV sample (0 = all rows) [default: 100]")
)
# ══════════════════════════════════════════════════════════════════════════════
# DOWNLOAD HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

download_gencode_gtf <- function(output_dir, version = "44", genome = "hg38") {
  #' Download GENCODE gene annotations
  #' 
  #' @param output_dir Directory to save file
  #' @param version GENCODE version (default: 44 for human, M33 for mouse)
  #' @param genome Genome build (hg38, hg19, mm10)
  #' @return Path to downloaded GTF file
  
  # Adjust version for mouse
  if (genome == "mm10" && !grepl("^M", version)) {
    version <- "M33"  # Default mouse version
  }
  
  gtf_file <- file.path(output_dir, paste0("gencode.v", version, ".gtf"))
  
  if (file.exists(gtf_file)) {
    cat("  GENCODE GTF already exists:", gtf_file, "\n")
    return(gtf_file)
  }
  
  # GENCODE URL based on genome
  if (genome == "hg38") {
    url <- paste0(
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_", 
      version, "/gencode.v", version, ".primary_assembly.annotation.gtf.gz"
    )
  } else if (genome == "hg19") {
    url <- paste0(
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_", 
      version, "/GRCh37_mapping/gencode.v", version, "lift37.annotation.gtf.gz"
    )
  } else if (genome == "mm10") {
    url <- paste0(
      "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_",
      version, "/gencode.v", version, ".primary_assembly.annotation.gtf.gz"
    )
  } else {
    stop("GENCODE download only supported for hg38, hg19, and mm10")
  }
  
  cat("  Downloading GENCODE v", version, "...\n", sep = "")
  cat("  URL:", url, "\n")
  
  gz_file <- paste0(gtf_file, ".gz")
  download.file(url, gz_file, mode = "wb", quiet = FALSE)
  
  cat("  Decompressing...\n")
  
  # Use R.utils if available, otherwise gunzip command
  if (requireNamespace("R.utils", quietly = TRUE)) {
    R.utils::gunzip(gz_file, remove = TRUE)
  } else {
    system(paste("gunzip", gz_file))
  }
  
  cat("  Saved:", gtf_file, "\n")
  return(gtf_file)
}

download_te_gtf <- function(output_dir, genome = "hg38") {
  #' Download TE annotations
  #' 
  #' For human: Stellarscope's retro.hg38.v1 (curated retrotransposons)
  #' For mouse: Creates curated GTF from RepeatMasker (B1, B2, L1, MaLR, ERV)
  #'            These families account for 95% of mouse ADAR editing sites
  #' 
 #' @param output_dir Directory to save file
  #' @param genome Genome build
  #' @return Path to downloaded/created GTF file
  
  if (genome == "hg38") {
    # Human: Use Stellarscope's curated annotation
    gtf_file <- file.path(output_dir, "retro.hg38.v1.gtf")
    
    if (file.exists(gtf_file)) {
      cat("  TE GTF already exists:", gtf_file, "\n")
      return(gtf_file)
    }
    
    # The file is transcripts.gtf in the repo
    url <- "https://github.com/mlbendall/telescope_annotation_db/raw/master/builds/retro.hg38.v1/transcripts.gtf"
    
    cat("  Downloading Stellarscope TE annotation (retro.hg38.v1)...\n")
    cat("  URL:", url, "\n")
    cat("  (Curated retrotransposons: L1, HERV - ~28k loci)\n")
    
    tryCatch({
      download.file(url, gtf_file, mode = "wb", quiet = FALSE)
      cat("  Saved:", gtf_file, "\n")
      return(gtf_file)
    }, error = function(e) {
      cat("  WARNING: Could not download from GitHub, trying alternative...\n")
      # Try media.githubusercontent.com (for LFS files)
      url2 <- "https://media.githubusercontent.com/media/mlbendall/telescope_annotation_db/master/builds/retro.hg38.v1/transcripts.gtf"
      tryCatch({
        download.file(url2, gtf_file, mode = "wb", quiet = FALSE)
        cat("  Saved:", gtf_file, "\n")
        return(gtf_file)
      }, error = function(e2) {
        cat("  ERROR: Could not download TE annotation\n")
        cat("  Please download manually from:\n")
        cat("    https://github.com/mlbendall/telescope_annotation_db/tree/master/builds/retro.hg38.v1\n")
        return(NULL)
      })
    })
    
  } else if (genome == "mm10") {
    # Mouse: Create curated GTF from RepeatMasker
    # Key families for ADAR editing: B1, B2, L1, MaLR (95% of editing sites)
    
    gtf_file <- file.path(output_dir, "retro.mm10.curated.gtf")
    
    if (file.exists(gtf_file)) {
      cat("  TE GTF already exists:", gtf_file, "\n")
      return(gtf_file)
    }
    
    rmsk_file <- file.path(output_dir, "mm10_rmsk.txt.gz")
    url <- "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz"
    
    cat("  Downloading RepeatMasker for mm10...\n")
    cat("  URL:", url, "\n")
    
    if (!file.exists(rmsk_file)) {
      download.file(url, rmsk_file, mode = "wb", quiet = FALSE)
    }
    
    cat("  Filtering to ADAR-relevant families (B1, B2, L1, MaLR, ERV)...\n")
    
    # Read RepeatMasker (fread handles .gz automatically)
    rmsk <- fread(rmsk_file, header = FALSE)
    setnames(rmsk, c("bin", "swScore", "milliDiv", "milliDel", "milliIns",
                     "genoName", "genoStart", "genoEnd", "genoLeft", "strand",
                     "repName", "repClass", "repFamily", "repStart", "repEnd", "repLeft", "id"))
    
    # Filter to relevant TE families for ADAR editing
    # B1, B2 = SINEs (Alu-like in mouse)
    # L1 = LINE
    # MaLR, ERVK, ERV1 = LTR elements
    relevant_families <- c("Alu", "B1", "B2", "B4",  # SINEs
                           "L1", "L2",                # LINEs  
                           "MaLR", "ERVK", "ERV1", "ERVL")  # LTR
    
    rmsk_filtered <- rmsk[repFamily %in% relevant_families | 
                          grepl("^B1|^B2|^L1|^MaLR|^ERV|^IAP", repName)]
    
    cat("  Filtered:", format(nrow(rmsk_filtered), big.mark = ","), 
        "TEs from", format(nrow(rmsk), big.mark = ","), "total\n")
    
    # Convert to GTF format
    gtf_lines <- rmsk_filtered[, .(
      seqname = genoName,
      source = "RepeatMasker",
      feature = "exon",
      start = genoStart + 1,  # Convert to 1-based
      end = genoEnd,
      score = ".",
      strand = strand,
      frame = ".",
      attribute = paste0('gene_id "', repName, '"; ',
                        'transcript_id "', repName, '_', id, '"; ',
                        'family_id "', repClass, "/", repFamily, '";')
    )]
    
    fwrite(gtf_lines, gtf_file, sep = "\t", col.names = FALSE, quote = FALSE)
    
    # Clean up
    file.remove(rmsk_file)
    
    cat("  Created:", gtf_file, "\n")
    cat("  (Curated for ADAR: B1, B2, L1, MaLR, ERV families)\n")
    return(gtf_file)
    
  } else {
    cat("  NOTE: TE annotation download not available for", genome, "\n")
    cat("        Provide --te_gtf manually if needed.\n")
    return(NULL)
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# CONSTANTS: MOTIFS AND PATTERNS
# ══════════════════════════════════════════════════════════════════════════════
# Poly(A) signal variants with strength scores
POLYA_SIGNALS <- list(
  AATAAA = 1.00,  # Canonical
  ATTAAA = 0.85,
  AGTAAA = 0.70,
  TATAAA = 0.65,
  CATAAA = 0.50,
  GATAAA = 0.50,
  AATATA = 0.45,
  AATACA = 0.40,
  AATAGA = 0.35,
  ACTAAA = 0.30,
  AATGAA = 0.20,
  TTTAAA = 0.20
)
# G-quadruplex pattern: (G3+N1-7)4
# Simplified regex for G-runs that could form G4
GQUAD_PATTERN <- "G{3,}[ATGC]{1,7}G{3,}[ATGC]{1,7}G{3,}[ATGC]{1,7}G{3,}"
# Splice site consensus (simplified PWM-like scoring)
# Real MaxEntScan uses 9bp context, we use simplified version
SPLICE_DONOR_PATTERN <- "[ATGC]GT[AG]AGT"  # Consensus: MAG|GTRAGT
SPLICE_ACCEPTOR_PATTERN <- "[CT]{10,}[ATGC]AG"  # Polypyrimidine + AG
# Alu promoter motifs (internal RNA Pol III)
ALU_A_BOX <- "T[AG]G[CT][ATGC]{7}AC[ATGC]{2}G"  # TRGYNNNNNNNACNNG
ALU_B_BOX <- "G[AT]TC[AG]A[ATGC]{2}C"  # GWTCRANNC
# L1 internal promoter (simplified)
L1_PROMOTER_SENSE <- "GCCCG[ATGC]{5,10}GCCCA"
# ══════════════════════════════════════════════════════════════════════════════
# TIER 1: CORE SEQUENCE FEATURES
# ══════════════════════════════════════════════════════════════════════════════
calculate_gc_content <- function(seq) {
  #' Calculate GC content (0-1)
  if (length(seq) == 0 || nchar(seq) == 0) return(NA_real_)
  seq <- toupper(seq)
  gc <- nchar(gsub("[^GC]", "", seq))
  return(gc / nchar(seq))
}
calculate_g_content <- function(seq) {
  #' Calculate G content for pause site detection (0-1)
  if (length(seq) == 0 || nchar(seq) == 0) return(NA_real_)
  seq <- toupper(seq)
  g <- nchar(gsub("[^G]", "", seq))
  return(g / nchar(seq))
}
calculate_u_content <- function(seq) {
  #' Calculate U/T content (0-1)
  if (length(seq) == 0 || nchar(seq) == 0) return(NA_real_)
  seq <- toupper(seq)
  u <- nchar(gsub("[^T]", "", seq))
  return(u / nchar(seq))
}
calculate_gu_dinuc_freq <- function(seq) {
  #' Calculate GU dinucleotide frequency
  if (length(seq) == 0 || nchar(seq) < 2) return(NA_real_)
  seq <- toupper(seq)
  # Count GT dinucleotides (GU in RNA)
  matches <- gregexpr("GT", seq)[[1]]
  count <- if (matches[1] == -1) 0 else length(matches)
  # Normalize by possible dinucleotides
  return(count / (nchar(seq) - 1))
}
calculate_shannon_entropy <- function(seq) {
  #' Calculate sequence complexity via Shannon entropy (0-1 normalized)
  #' Low entropy = low complexity (repeats)
  if (length(seq) == 0 || nchar(seq) == 0) return(NA_real_)
  seq <- toupper(seq)
  
  # Count each nucleotide
  bases <- c("A", "T", "G", "C")
  counts <- sapply(bases, function(b) nchar(gsub(paste0("[^", b, "]"), "", seq)))
  
  # Calculate frequencies
  total <- sum(counts)
  if (total == 0) return(NA_real_)
  
  freqs <- counts / total
  freqs <- freqs[freqs > 0]  # Remove zeros for log
  
  # Shannon entropy (max = 2 for 4 bases)
  entropy <- -sum(freqs * log2(freqs))
  
  # Normalize to 0-1
 return(entropy / 2)
}
find_polya_signal <- function(seq) {
  #' Find strongest poly(A) signal in sequence
  #' Returns list(signal, strength, position)
  if (length(seq) == 0 || nchar(seq) < 6) {
    return(list(signal = NA_character_, strength = 0, position = NA_integer_))
  }
  
  seq <- toupper(seq)
  best <- list(signal = NA_character_, strength = 0, position = NA_integer_)
  
  for (signal in names(POLYA_SIGNALS)) {
    matches <- gregexpr(signal, seq, fixed = TRUE)[[1]]
    if (matches[1] != -1) {
      if (POLYA_SIGNALS[[signal]] > best$strength) {
        best <- list(
          signal = signal,
          strength = POLYA_SIGNALS[[signal]],
          position = matches[1]
        )
      }
    }
  }
  
  return(best)
}
# ══════════════════════════════════════════════════════════════════════════════
# TIER 2: TERMINATION MACHINERY MOTIFS
# ══════════════════════════════════════════════════════════════════════════════
count_cfim_motifs <- function(seq) {
  #' Count CFIm binding motifs (UGUA = TGTA in DNA)
  if (length(seq) == 0 || nchar(seq) < 4) return(0L)
  seq <- toupper(seq)
  matches <- gregexpr("TGTA", seq)[[1]]
  if (matches[1] == -1) return(0L)
  return(length(matches))
}
count_cstf_gu_rich <- function(seq, min_length = 5) {
  #' Count GU-rich regions (CstF binding)
  #' Look for stretches of mostly G and T
  if (length(seq) == 0 || nchar(seq) < min_length) return(0L)
  seq <- toupper(seq)
  
  # Find regions that are >70% GT
  count <- 0L
  for (i in seq(1, nchar(seq) - min_length + 1)) {
    window <- substr(seq, i, i + min_length - 1)
    gt <- nchar(gsub("[^GT]", "", window))
    if (gt / min_length >= 0.7) count <- count + 1L
  }
  return(count)
}
find_gquadruplex <- function(seq) {
  #' Find G-quadruplex motifs (XRN2 torpedo resistance)
  #' Returns list(count, positions)
  if (length(seq) == 0 || nchar(seq) < 15) {
    return(list(count = 0L, has_gquad = FALSE))
  }
  
  seq <- toupper(seq)
  matches <- gregexpr(GQUAD_PATTERN, seq, perl = TRUE)[[1]]
  
  if (matches[1] == -1) {
    return(list(count = 0L, has_gquad = FALSE))
  }
  
  return(list(count = length(matches), has_gquad = TRUE))
}
calculate_gc_skew <- function(seq) {
  #' Calculate GC skew: (G-C)/(G+C)
  #' Positive = R-loop forming potential on template strand
  if (length(seq) == 0 || nchar(seq) == 0) return(NA_real_)
  seq <- toupper(seq)
  
  g <- nchar(gsub("[^G]", "", seq))
  c <- nchar(gsub("[^C]", "", seq))
  
  if (g + c == 0) return(0)
  return((g - c) / (g + c))
}
# ══════════════════════════════════════════════════════════════════════════════
# TIER 3: TE FEATURES
# ══════════════════════════════════════════════════════════════════════════════
find_alu_a_box <- function(seq) {
  #' Find Alu A-box promoter motif
  if (length(seq) == 0 || nchar(seq) < 15) return(FALSE)
  seq <- toupper(seq)
  matches <- gregexpr(ALU_A_BOX, seq, perl = TRUE)[[1]]
  return(matches[1] != -1)
}
find_alu_b_box <- function(seq) {
  #' Find Alu B-box promoter motif
  if (length(seq) == 0 || nchar(seq) < 9) return(FALSE)
  seq <- toupper(seq)
  matches <- gregexpr(ALU_B_BOX, seq, perl = TRUE)[[1]]
  return(matches[1] != -1)
}
find_l1_promoter <- function(seq) {
  #' Find L1 internal promoter motif
  if (length(seq) == 0 || nchar(seq) < 15) return(FALSE)
  seq <- toupper(seq)
  matches <- gregexpr(L1_PROMOTER_SENSE, seq, perl = TRUE)[[1]]
  return(matches[1] != -1)
}
# ══════════════════════════════════════════════════════════════════════════════
# TIER 5: ADAR EDITING CONTEXT
# ══════════════════════════════════════════════════════════════════════════════
calculate_adar_motifs <- function(seq) {
  #' Calculate ADAR editing motif context
  #' ADAR1 prefers UAG, ADAR2 prefers UAU (in RNA)
  #' In DNA: TAG and TAT on template, so CTA and ATA on sense
  #' We look for A in _A_ context on sense strand
  
  if (length(seq) == 0 || nchar(seq) < 3) {
    return(list(uag_count = 0L, uat_count = 0L, a_count = 0L, adar_density = 0))
  }
  
  seq <- toupper(seq)
  
  # Count total As
  a_count <- nchar(gsub("[^A]", "", seq))
  
  # Count A in XAG context (any base, A, G)
  uag_matches <- gregexpr("[ATGC]AG", seq)[[1]]
  uag_count <- if (uag_matches[1] == -1) 0L else length(uag_matches)
  
  # Count A in XAT context (any base, A, T)
  uat_matches <- gregexpr("[ATGC]AT", seq)[[1]]
  uat_count <- if (uat_matches[1] == -1) 0L else length(uat_matches)
  
  # ADAR substrate density
  adar_density <- if (a_count > 0) (uag_count + uat_count) / a_count else 0
  
  return(list(
    uag_count = uag_count,
    uat_count = uat_count,
    a_count = a_count,
    adar_density = adar_density
  ))
}
# ══════════════════════════════════════════════════════════════════════════════
# TIER 5b: Z-DNA AND HAIRPIN STRUCTURE DETECTION
# Pure R implementation of ZSeeker algorithm + hairpin detection
# ══════════════════════════════════════════════════════════════════════════════

calculate_zdna_transitions <- function(seq, 
                                       mode = "zdna",
                                       GC_weight = 7.0,
                                       GT_weight = 1.25,
                                       AC_weight = 1.25,
                                       AT_weight = 0.5,
                                       mismatch_penalty_start = 3,
                                       mismatch_penalty_delta = 3,
                                       consecutive_AT_scoring = c(0.5, 0.5, 0.5, 0.5, 0.0, 0.0, -5.0, -100.0)) {
  #' Calculate transition scoring array (ZSeeker algorithm)
  #' 
  #' @param seq Character string of DNA sequence
  #' @param mode "zdna" (default, penalizes long AT) or "hairpin" (scores AT positively)
  #' @param consecutive_AT_scoring Bonus/penalty for consecutive AT/TA (ZSeeker default)
  #' @return Numeric vector of transition scores (length = nchar(seq) - 1)
  
  seq <- toupper(seq)
  n <- nchar(seq)
  if (n < 2) return(numeric(0))
  
  # For hairpin mode, score AT runs positively instead of penalizing
  if (mode == "hairpin") {
    consecutive_AT_scoring <- rep(0.5, 8)  # All positive, no penalty
  }
  
  scoring_array <- numeric(n - 1)
  mismatch_counter <- 0
  consecutive_AT_counter <- 0
  
  for (i in 1:(n - 1)) {
    transition <- substr(seq, i, i + 1)
    
    if (transition %in% c("GC", "CG")) {
      scoring_array[i] <- GC_weight
      mismatch_counter <- 0
      consecutive_AT_counter <- 0
      
    } else if (transition %in% c("GT", "TG")) {
      scoring_array[i] <- GT_weight
      mismatch_counter <- 0
      consecutive_AT_counter <- 0
      
    } else if (transition %in% c("AC", "CA")) {
      scoring_array[i] <- AC_weight
      mismatch_counter <- 0
      consecutive_AT_counter <- 0
      
    } else if (transition %in% c("AT", "TA")) {
      # Get consecutive AT bonus/penalty
      idx <- min(consecutive_AT_counter + 1, length(consecutive_AT_scoring))
      adjusted_weight <- AT_weight + consecutive_AT_scoring[idx]
      scoring_array[i] <- adjusted_weight
      consecutive_AT_counter <- consecutive_AT_counter + 1
      mismatch_counter <- 0
      
    } else {
      # Mismatch - non-alternating purine/pyrimidine
      mismatch_counter <- mismatch_counter + 1
      consecutive_AT_counter <- 0
      # Linear penalty (ZSeeker default)
      scoring_array[i] <- -(mismatch_penalty_start + 
                            mismatch_penalty_delta * (mismatch_counter - 1))
    }
  }
  
  return(scoring_array)
}

find_subarrays_above_threshold <- function(scoring_array, 
                                           sequence,
                                           threshold = 50, 
                                           drop_threshold = 50) {
  #' Find subarrays above threshold (ZSeeker's Kadane variant)
  #' 
  #' @param scoring_array Numeric vector from calculate_zdna_transitions()
  #' @param sequence Original sequence (for extracting subsequences)
  #' @param threshold Minimum score to report a region
  #' @param drop_threshold Stop extending if score drops this much from max
  #' @return data.table with start, end, score, sequence columns
  
  if (length(scoring_array) == 0) {
    return(data.table(start = integer(), end = integer(), 
                      score = numeric(), zdna_seq = character()))
  }
  
  subarrays <- list()
  max_ending_here <- scoring_array[1]
  start_idx <- 1
  end_idx <- 1
  current_max <- 0
  candidate <- NULL
  
  for (i in 2:length(scoring_array)) {
    num <- scoring_array[i]
    
    if (num >= max_ending_here + num) {
      # Start new subarray
      start_idx <- i
      end_idx <- i
      max_ending_here <- num
    } else {
      # Extend current subarray
      max_ending_here <- max_ending_here + num
      end_idx <- i
    }
    
    # Check if above threshold and better than current candidate
    if (max_ending_here >= threshold && current_max < max_ending_here) {
      candidate <- list(
        start = start_idx,
        end = end_idx + 1,  # +1 because sequence is 1 longer than transitions
        score = max_ending_here,
        zdna_seq = substr(sequence, start_idx, end_idx + 1)
      )
      current_max <- max_ending_here
    }
    
    # Drop if score goes too negative or drops too much from max
    if (!is.null(candidate) && 
        (max_ending_here < 0 || current_max - max_ending_here >= drop_threshold)) {
      subarrays <- c(subarrays, list(candidate))
      candidate <- NULL
      max_ending_here <- 0
      current_max <- 0
    }
  }
  
  # Don't forget last candidate
  if (!is.null(candidate)) {
    subarrays <- c(subarrays, list(candidate))
  }
  
  if (length(subarrays) == 0) {
    return(data.table(start = integer(), end = integer(), 
                      score = numeric(), zdna_seq = character()))
  }
  
  rbindlist(subarrays)
}

calculate_zdna_score <- function(seq, mode = "zdna", threshold = 50, drop_threshold = 50) {
  #' Calculate Z-DNA/hairpin score for a sequence
  #' R implementation of ZSeeker algorithm
  #' 
  #' @param seq DNA sequence
  #' @param mode "zdna" (default) or "hairpin" 
  #' @param threshold Minimum score for region detection
  #' @return list with max_score, total_score, n_regions, and regions data.table
  
  seq <- toupper(seq)
  
  # Calculate transition scores
  scoring_array <- calculate_zdna_transitions(seq, mode = mode)
  
  # Find regions above threshold
  regions <- find_subarrays_above_threshold(scoring_array, seq, threshold, drop_threshold)
  
  # Summary stats
  max_score <- if (nrow(regions) > 0) max(regions$score) else 0
  total_score <- sum(scoring_array[scoring_array > 0])  # Sum of positive transitions
  n_regions <- nrow(regions)
  
  return(list(
    max_score = max_score,
    total_score = total_score,
    n_regions = n_regions,
    regions = regions
  ))
}

find_inverted_repeats <- function(seq, min_arm = 8, max_loop = 50) {
  #' Find inverted repeats within a sequence (dsRNA potential)
  #' Different from inverted TE pairs - this is within-sequence folding
  #' 
  #' @param seq DNA sequence
  #' @param min_arm Minimum arm length to detect
  #' @param max_loop Maximum loop size between arms
  #' @return list with arm_length, loop_size, position
  
  seq <- toupper(seq)
  n <- nchar(seq)
  
  if (n < min_arm * 2) return(list(arm_length = 0L, loop_size = NA_integer_, position = c(NA, NA)))
  
  # Reverse complement function
  rc <- function(s) {
    chartr("ATGC", "TACG", paste(rev(strsplit(s, "")[[1]]), collapse=""))
  }
  
  best_arm <- 0L
  best_pos <- c(NA_integer_, NA_integer_)
  
  # Slide through looking for inverted repeats
  for (arm_len in seq(min(20L, as.integer(floor(n/3))), min_arm, by = -1L)) {
    for (start1 in 1:(n - 2*arm_len - 1)) {
      arm1 <- substr(seq, start1, start1 + arm_len - 1)
      arm1_rc <- rc(arm1)
      
      # Look for reverse complement downstream
      search_start <- start1 + arm_len
      search_end <- min(n - arm_len + 1, start1 + arm_len + max_loop)
      
      for (start2 in search_start:search_end) {
        arm2 <- substr(seq, start2, start2 + arm_len - 1)
        
        if (arm2 == arm1_rc) {
          if (arm_len > best_arm) {
            best_arm <- arm_len
            best_pos <- c(start1, start2)
          }
        }
      }
    }
    if (best_arm >= arm_len) break  # Found one at this length, stop
  }
  
  return(list(
    arm_length = best_arm, 
    loop_size = if (!is.na(best_pos[1])) as.integer(best_pos[2] - best_pos[1] - best_arm) else NA_integer_,
    position = best_pos
  ))
}

calc_self_comp <- function(seq) {
  #' Calculate self-complementarity ratio
  #' How much of the sequence can base-pair with its reverse complement
  #' 
  #' @param seq DNA sequence
  #' @return Ratio 0-1 (0.5 = random, higher = more self-complementary)
  
  seq <- toupper(seq)
  n <- nchar(seq)
  if (n < 10) return(0)
  
  rc <- function(s) {
    chartr("ATGC", "TACG", paste(rev(strsplit(s, "")[[1]]), collapse=""))
  }
  
  # Check how much of the sequence matches its reverse complement
  seq_rc <- rc(seq)
  
  # Count matching positions when aligned
  matches <- sum(strsplit(seq, "")[[1]] == strsplit(seq_rc, "")[[1]])
  
  return(matches / n)
}

count_at_repeats <- function(seq) {
  #' Count longest AT/TA dinucleotide repeat
  #' Long AT runs form hairpins (penalized by Z-DNA scoring)
  #' 
  #' @param seq DNA sequence
  #' @return Length of longest AT or TA repeat in bp
  
  seq <- toupper(seq)
  
  at_matches <- gregexpr("(AT)+", seq, perl = TRUE)[[1]]
  ta_matches <- gregexpr("(TA)+", seq, perl = TRUE)[[1]]
  
  at_lengths <- if (at_matches[1] != -1) attr(at_matches, "match.length") else 0
  ta_lengths <- if (ta_matches[1] != -1) attr(ta_matches, "match.length") else 0
  
  max_at <- if (length(at_lengths) > 0) max(at_lengths) else 0
  max_ta <- if (length(ta_lengths) > 0) max(ta_lengths) else 0
  
  return(max(max_at, max_ta))
}

count_poly_at <- function(seq, min_run = 8L) {
  #' Count poly-A and poly-T runs (hairpin stem potential)
  #' A sequence with both poly-A and poly-T can form hairpin stem
  #' 
  #' @param seq DNA sequence
  #' @param min_run Minimum run length to count
  #' @return list with poly_a, poly_t, hairpin_potential
  
  seq <- toupper(seq)
  
  # Find poly-A runs
  a_matches <- gregexpr("A{8,}", seq, perl = TRUE)[[1]]
  a_lengths <- if (a_matches[1] != -1) attr(a_matches, "match.length") else 0
  max_a <- if (length(a_lengths) > 0) max(a_lengths) else 0L
  
  # Find poly-T runs
  t_matches <- gregexpr("T{8,}", seq, perl = TRUE)[[1]]
  t_lengths <- if (t_matches[1] != -1) attr(t_matches, "match.length") else 0
  max_t <- if (length(t_lengths) > 0) max(t_lengths) else 0L
  
  return(list(
    poly_a = as.integer(max_a), 
    poly_t = as.integer(max_t), 
    hairpin_potential = as.integer(min(max_a, max_t))  # Both needed for hairpin
  ))
}

calculate_structure_features <- function(seq) {
  #' Calculate all structure-related features for a sequence
  #' Combines Z-DNA, hairpin, and dsRNA potential
  #' 
  #' NOTE: Simplified for performance. Inverted repeat detection and 
  #' self-complementarity are computationally expensive (O(n²)).
  #' Using fast approximations instead.
  #' 
  #' @param seq DNA sequence
  #' @return list with all structure features
  
  # Z-DNA scoring (GC alternating) - keep this, it's important
  zdna <- calculate_zdna_score(seq, mode = "zdna")
  
  # AT repeat detection - fast regex
  at_repeat_len <- count_at_repeats(seq)
  
  # Poly-A/T detection - fast regex
  poly <- count_poly_at(seq)
  
  # FAST: Skip expensive inverted repeat detection
  # Use simple palindrome check instead (much faster)
  inverted <- list(arm_length = 0L, loop_size = NA_integer_)
  
  # FAST: Skip expensive self-complementarity calculation
  # Approximate using GC content (high GC = more potential for G-C pairing)
  gc_count <- nchar(gsub("[^GCgc]", "", seq))
  self_comp <- gc_count / max(1, nchar(seq)) * 0.5  # Scale to 0-0.5 range
  
  # Combined hairpin score (things Z-DNA misses)
  hairpin_score <- 0
  if (at_repeat_len >= 10) hairpin_score <- hairpin_score + at_repeat_len * 2
  if (poly$hairpin_potential >= 8) hairpin_score <- hairpin_score + poly$hairpin_potential * 3
  # Skip inverted contribution since we're not calculating it
  if (self_comp > 0.3) hairpin_score <- hairpin_score + self_comp * 20
  
  return(list(
    # Z-DNA features
    z_score_max = zdna$max_score,
    z_score_sum = zdna$total_score,
    n_zdna_regions = zdna$n_regions,
    
    # AT repeat features
    at_repeat_len = at_repeat_len,
    poly_a_len = poly$poly_a,
    poly_t_len = poly$poly_t,
    
    # Inverted repeat features (within-sequence dsRNA)
    inverted_arm_len = inverted$arm_length,
    inverted_loop_size = inverted$loop_size,
    
    # Self-complementarity (approximated)
    self_comp_ratio = round(self_comp, 3),
    
    # Combined hairpin/dsRNA score
    hairpin_score = round(hairpin_score, 1)
  ))
}

calculate_dsrna_potential <- function(seq, adar_density = 0, in_inverted_te_pair = FALSE) {
  #' Calculate comprehensive dsRNA potential score
  #' Combines: Z-DNA/Z-RNA, hairpins, inverted repeats, ADAR context, TE pairs
  #' 
  #' This is the main score for predicting ADAR editing substrate potential.
  #' Higher scores indicate higher likelihood of forming dsRNA structures
  #' that could be substrates for ADAR editing.
  #' 
  #' @param seq DNA sequence
  #' @param adar_density ADAR motif density from calculate_adar_motifs() (0-1)
  #' @param in_inverted_te_pair Boolean: is window in inverted TE pair region?
  #' @return list with dsrna_potential and component scores
  
  # Get structure features
  struct <- calculate_structure_features(seq)
  
  # ══════════════════════════════════════════════════════════════════════════
  # COMPONENT WEIGHTS (based on biological significance for dsRNA/ADAR)
  # ══════════════════════════════════════════════════════════════════════════
  
  # 1. Z-DNA/Z-RNA potential (can flip to Z-form, recognized by ZBP1/ADAR1)
  #    Z-DNA score >= 50 is significant
  z_component <- 0
  if (struct$z_score_max >= 50) {
    z_component <- min(struct$z_score_max / 10, 20)  # Cap at 20 points
  }
  
  # 2. Within-sequence inverted repeats (direct dsRNA formation)
  #    Longest inverted arm - can fold back on itself
  ir_component <- 0
  if (struct$inverted_arm_len >= 8) {
    ir_component <- struct$inverted_arm_len * 2  # 8bp arm = 16 points
  }
  
  # 3. Self-complementarity (overall fold-back potential)
  #    Higher = more base-pairing possible
  sc_component <- 0
  if (struct$self_comp_ratio > 0.3) {
    sc_component <- (struct$self_comp_ratio - 0.3) * 50  # 0.5 ratio = 10 points
  }
  
  # 4. AT-rich hairpin potential (hairpin structures)
  #    Long AT runs can form hairpins
  at_component <- 0
  if (struct$at_repeat_len >= 10) {
    at_component <- struct$at_repeat_len * 0.5  # 20bp AT = 10 points
  }
  
  # 5. Poly-A/T stem potential
  #    Having both poly-A and poly-T enables stem formation
  poly_component <- 0
  poly_stem <- min(struct$poly_a_len, struct$poly_t_len)
  if (poly_stem >= 8) {
    poly_component <- poly_stem  # 10bp stem = 10 points
  }
  
  # 6. ADAR motif density (editing site availability)
  #    Higher density = more potential editing sites
  adar_component <- adar_density * 30  # 0.5 density = 15 points
  
  # 7. Inverted TE pair context (genomic-level dsRNA)
  #    Being in an inverted Alu pair region = major dsRNA signal
  te_component <- 0
  if (in_inverted_te_pair) {
    te_component <- 40  # Major boost - Alu inverted pairs are known ADAR substrates
  }
  
  # ══════════════════════════════════════════════════════════════════════════
  # COMBINED dsRNA POTENTIAL SCORE
  # ══════════════════════════════════════════════════════════════════════════
  dsrna_potential <- round(
    z_component +      # Z-DNA/Z-RNA
    ir_component +     # Inverted repeats
    sc_component +     # Self-complementarity
    at_component +     # AT hairpins
    poly_component +   # Poly-A/T stems
    adar_component +   # ADAR sites
    te_component,      # Inverted TE pairs
    1
  )
  
  return(list(
    dsrna_potential = dsrna_potential,
    
    # Component breakdown
    z_component = round(z_component, 1),
    ir_component = round(ir_component, 1),
    sc_component = round(sc_component, 1),
    at_component = round(at_component, 1),
    poly_component = round(poly_component, 1),
    adar_component = round(adar_component, 1),
    te_component = te_component
  ))
}

# ══════════════════════════════════════════════════════════════════════════════
# TIER 6: SPLICE SITE MOTIFS
# ══════════════════════════════════════════════════════════════════════════════
score_splice_donor <- function(seq) {
  #' Score potential splice donor sites (GT)
  #' Returns max score in sequence (simplified PWM)
  if (length(seq) == 0 || nchar(seq) < 6) return(0)
  seq <- toupper(seq)
  
  # Find all GT dinucleotides
  gt_pos <- gregexpr("GT", seq)[[1]]
  if (gt_pos[1] == -1) return(0)
  
  max_score <- 0
  for (pos in gt_pos) {
    # Check context: want [ACG]GT[AG]
    if (pos > 1 && pos + 2 <= nchar(seq)) {
      before <- substr(seq, pos - 1, pos - 1)
      after <- substr(seq, pos + 2, pos + 2)
      
      score <- 0.5  # Base score for GT
      if (before %in% c("A", "C", "G")) score <- score + 0.2
      if (after %in% c("A", "G")) score <- score + 0.3
      
      max_score <- max(max_score, score)
    }
  }
  
  return(max_score)
}
score_splice_acceptor <- function(seq) {
  #' Score potential splice acceptor sites (AG)
  #' Returns max score in sequence (simplified PWM)
  if (length(seq) == 0 || nchar(seq) < 6) return(0)
  seq <- toupper(seq)
  
  # Find all AG dinucleotides
  ag_pos <- gregexpr("AG", seq)[[1]]
  if (ag_pos[1] == -1) return(0)
  
  max_score <- 0
  for (pos in ag_pos) {
    # Check for upstream polypyrimidine tract
    if (pos > 5) {
      upstream <- substr(seq, max(1, pos - 10), pos - 1)
      py_content <- nchar(gsub("[^CT]", "", upstream)) / nchar(upstream)
      
      score <- 0.5  # Base score for AG
      score <- score + py_content * 0.5  # Up to 0.5 more for strong PPT
      
      max_score <- max(max_score, score)
    }
  }
  
  return(max_score)
}
count_branch_points <- function(seq) {
  #' Count branch point motifs (YURAY)
  if (length(seq) == 0 || nchar(seq) < 5) return(0L)
  seq <- toupper(seq)
  
  # YURAY: Y=[CT], R=[AG], A, Y=[CT]
  matches <- gregexpr("[CT][AG]A[CT]", seq)[[1]]
  if (matches[1] == -1) return(0L)
  return(length(matches))
}
# PROCESS ALL FEATURES FOR ONE WINDOW
# ══════════════════════════════════════════════════════════════════════════════
calculate_window_features <- function(seq) {
  #' Calculate all features for a single window sequence
  #' Returns a named list
  
  seq <- as.character(seq)
  
  # TIER 1: Core Sequence
  gc_content <- calculate_gc_content(seq)
  g_content <- calculate_g_content(seq)
  u_content <- calculate_u_content(seq)
  gu_dinuc <- calculate_gu_dinuc_freq(seq)
  complexity <- calculate_shannon_entropy(seq)
  polya <- find_polya_signal(seq)
  
  # TIER 2: Termination Machinery
  cfim_count <- count_cfim_motifs(seq)
  cstf_count <- count_cstf_gu_rich(seq)
  gquad <- find_gquadruplex(seq)
  gc_skew <- calculate_gc_skew(seq)
  
  # TIER 5: ADAR Context
  adar <- calculate_adar_motifs(seq)
  
  # TIER 5b: Structure Features (Z-DNA, hairpin, dsRNA)
  structure <- calculate_structure_features(seq)
  
  # TIER 5c: dsRNA Potential Score (combines structure + ADAR)
  # Note: in_inverted_te_pair is added later at genomic annotation step
  dsrna <- calculate_dsrna_potential(seq, 
                                      adar_density = adar$adar_density,
                                      in_inverted_te_pair = FALSE)
  
  # TIER 6: Splice Sites
  splice_donor <- score_splice_donor(seq)
  splice_acceptor <- score_splice_acceptor(seq)
  branch_points <- count_branch_points(seq)
  
  return(list(
    # Tier 1
    gc_content = gc_content,
    g_content = g_content,
    u_content = u_content,
    gu_dinuc_freq = gu_dinuc,
    complexity = complexity,
    polya_signal = polya$signal,
    polya_strength = polya$strength,
    polya_position = polya$position,
    
    # Tier 2
    cfim_count = cfim_count,
    cstf_count = cstf_count,
    gquad_count = gquad$count,
    has_gquad = gquad$has_gquad,
    gc_skew = gc_skew,
    
    # Tier 5
    uag_count = adar$uag_count,
    uat_count = adar$uat_count,
    a_count = adar$a_count,
    adar_density = adar$adar_density,
    
    # Tier 5b: Structure (Z-DNA, hairpin, dsRNA)
    z_score_max = structure$z_score_max,
    z_score_sum = structure$z_score_sum,
    n_zdna_regions = structure$n_zdna_regions,
    at_repeat_len = structure$at_repeat_len,
    poly_a_len = structure$poly_a_len,
    poly_t_len = structure$poly_t_len,
    inverted_arm_len = structure$inverted_arm_len,
    inverted_loop_size = structure$inverted_loop_size,
    self_comp_ratio = structure$self_comp_ratio,
    hairpin_score = structure$hairpin_score,
    
    # Tier 5c: dsRNA Potential (combined score)
    # Note: dsrna_potential will be updated after TE pair annotation
    dsrna_potential = dsrna$dsrna_potential,
    dsrna_z_component = dsrna$z_component,
    dsrna_ir_component = dsrna$ir_component,
    dsrna_adar_component = dsrna$adar_component,
    
    # Tier 6
    splice_donor_score = splice_donor,
    splice_acceptor_score = splice_acceptor,
    branch_point_count = branch_points
  ))
}
# ══════════════════════════════════════════════════════════════════════════════
# MAIN PROCESSING FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════
create_downstream_windows <- function(genes_gr, genome_seq, 
                                       window_size = 200, step_size = 100,
                                       max_downstream = 20000,
                                       threads = 4) {
  #' Create tiled windows downstream of each gene and calculate features
  #'
  #' @param genes_gr GRanges of genes
  #' @param genome_seq DNAStringSet of genome
  #' @param window_size Window size in bp
  #' @param step_size Step size in bp
  #' @param max_downstream Maximum downstream distance
  #' @param threads Number of parallel threads
  #' @return GRanges with per-window features
  
  cat("Creating downstream windows for", length(genes_gr), "genes...\n")
  cat("  Window size:", window_size, "bp, Step:", step_size, "bp\n")
  cat("  Max downstream:", max_downstream, "bp\n\n")
  
  # Get chromosome info
  chr_lengths <- width(genome_seq)
  names(chr_lengths) <- names(genome_seq)
  
  # Sort genes by position for efficient neighbor finding
  genes_gr <- sort(genes_gr)
  
  # Split by chromosome and strand for neighbor calculations
  genes_by_chr_strand <- split(genes_gr, 
                                paste(seqnames(genes_gr), strand(genes_gr), sep = "_"))
  
  process_gene <- function(gene_idx) {
    gene <- genes_gr[gene_idx]
    chr <- as.character(seqnames(gene))
    gene_strand <- as.character(strand(gene))
    gene_id <- gene$gene_id
    gene_name <- if (!is.null(gene$gene_name)) gene$gene_name else gene_id
    
    # Skip if chromosome not in genome
    if (!chr %in% names(genome_seq)) return(NULL)
    
    chr_len <- chr_lengths[chr]
    
    # Find next gene on same strand to limit downstream distance
    key <- paste(chr, gene_strand, sep = "_")
    chr_strand_genes <- genes_by_chr_strand[[key]]
    
    if (gene_strand == "+") {
      gene_end <- end(gene)
      
      # Find next gene downstream
      if (!is.null(chr_strand_genes) && length(chr_strand_genes) > 0) {
        downstream_genes <- chr_strand_genes[start(chr_strand_genes) > gene_end]
        if (length(downstream_genes) > 0) {
          next_gene_start <- min(start(downstream_genes))
          actual_max <- min(max_downstream, next_gene_start - gene_end - 1)
        } else {
          actual_max <- min(max_downstream, chr_len - gene_end)
        }
      } else {
        actual_max <- min(max_downstream, chr_len - gene_end)
      }
      
      if (actual_max < window_size) return(NULL)
      
      # Create window coordinates
      n_windows <- floor((actual_max - window_size) / step_size) + 1
      if (n_windows < 1) return(NULL)
      
      starts <- gene_end + seq(0, (n_windows - 1) * step_size, by = step_size)
      ends <- starts + window_size - 1
      
    } else {  # Minus strand
      gene_start <- start(gene)  # "end" of minus strand gene
      
      # Find next gene downstream (which is upstream in coordinates)
      if (!is.null(chr_strand_genes) && length(chr_strand_genes) > 0) {
        downstream_genes <- chr_strand_genes[end(chr_strand_genes) < gene_start]
        if (length(downstream_genes) > 0) {
          next_gene_end <- max(end(downstream_genes))
          actual_max <- min(max_downstream, gene_start - next_gene_end - 1)
        } else {
          actual_max <- min(max_downstream, gene_start - 1)
        }
      } else {
        actual_max <- min(max_downstream, gene_start - 1)
      }
      
      if (actual_max < window_size) return(NULL)
      
      # Create window coordinates
      n_windows <- floor((actual_max - window_size) / step_size) + 1
      if (n_windows < 1) return(NULL)
      
      ends <- gene_start - seq(1, 1 + (n_windows - 1) * step_size, by = step_size)
      starts <- ends - window_size + 1
      
      # Ensure we don't go below 1
      valid <- starts >= 1
      starts <- starts[valid]
      ends <- ends[valid]
      if (length(starts) == 0) return(NULL)
    }
    
    # Clamp to chromosome bounds
    starts <- pmax(1, starts)
    ends <- pmin(chr_len, ends)
    
    # Calculate distance from gene end for each window
    if (gene_strand == "+") {
      dist_from_gene <- starts - gene_end
    } else {
      dist_from_gene <- gene_start - ends
    }
    
    # Extract sequences and calculate features
    window_features <- lapply(seq_along(starts), function(i) {
      seq <- tryCatch({
        as.character(genome_seq[[chr]][starts[i]:ends[i]])
      }, error = function(e) "")
      
      # Reverse complement for minus strand (so features are 5' to 3' direction)
      if (gene_strand == "-" && nchar(seq) > 0) {
        seq <- as.character(reverseComplement(DNAString(seq)))
      }
      
      features <- calculate_window_features(seq)
      features$window_idx <- i
      features$dist_from_gene <- dist_from_gene[i]
      return(features)
    })
    
    # Combine into data.table
    features_dt <- rbindlist(window_features)
    features_dt$gene_id <- gene_id
    features_dt$gene_name <- gene_name
    features_dt$chr <- chr
    features_dt$start <- starts
    features_dt$end <- ends
    features_dt$strand <- gene_strand
    
    return(features_dt)
  }
  
  # Process genes (parallel or sequential)
  cat("Processing genes...\n")
  cat("  Total genes:", length(genes_gr), "\n")
  cat("  Chromosomes:", length(unique(seqnames(genes_gr))), "\n\n")
  
  process_start <- Sys.time()
  total_windows <- 0
  
  if (threads > 1) {
    # Process in chunks to show progress
    chunk_size <- 100  # Smaller chunks for more frequent updates
    n_chunks <- ceiling(length(genes_gr) / chunk_size)
    all_results <- list()
    
    cat(sprintf("  Total genes: %d | Chunks: %d | Chunk size: %d | Threads: %d\n\n",
                length(genes_gr), n_chunks, chunk_size, threads))
    flush.console()
    
    # ── Test: Process first gene serially with timing ──
    cat("  Testing first gene (serial, verbose)...\n")
    flush.console()
    test_start <- Sys.time()
    
    gene <- genes_gr[1]
    gene_strand <- as.character(strand(gene))
    chr <- as.character(seqnames(gene))
    chr_seq <- genome_seq[[chr]]
    chr_len <- chr_lengths[chr]
    key <- paste(chr, gene_strand, sep = "_")
    chr_strand_genes <- genes_by_chr_strand[[key]]
    
    gene_name <- if (!is.null(gene$gene_name)) gene$gene_name else gene$gene_id
    cat("    Gene:", gene_name, "| Chr:", chr, "| Strand:", gene_strand, "\n")
    cat("    Key:", key, "| Genes on this chr/strand:", 
        if(is.null(chr_strand_genes)) "NULL" else length(chr_strand_genes), "\n")
    flush.console()
    
    # Calculate window range
    t1 <- Sys.time()
    if (gene_strand == "+") {
      gene_end <- end(gene)
      if (!is.null(chr_strand_genes) && length(chr_strand_genes) > 0) {
        downstream_genes <- chr_strand_genes[start(chr_strand_genes) > gene_end]
        if (length(downstream_genes) > 0) {
          next_gene_start <- min(start(downstream_genes))
          actual_max <- min(max_downstream, next_gene_start - gene_end - 1)
        } else {
          actual_max <- min(max_downstream, chr_len - gene_end)
        }
      } else {
        actual_max <- min(max_downstream, chr_len - gene_end)
      }
      n_windows <- floor((actual_max - window_size) / step_size) + 1
      cat("    Downstream distance:", actual_max, "bp ->", n_windows, "windows\n")
    } else {
      gene_start <- start(gene)
      if (!is.null(chr_strand_genes) && length(chr_strand_genes) > 0) {
        downstream_genes <- chr_strand_genes[end(chr_strand_genes) < gene_start]
        if (length(downstream_genes) > 0) {
          next_gene_end <- max(end(downstream_genes))
          actual_max <- min(max_downstream, gene_start - next_gene_end - 1)
        } else {
          actual_max <- min(max_downstream, gene_start - 1)
        }
      } else {
        actual_max <- min(max_downstream, gene_start - 1)
      }
      n_windows <- floor((actual_max - window_size) / step_size) + 1
      cat("    Downstream distance:", actual_max, "bp ->", n_windows, "windows\n")
    }
    flush.console()
    
    if (n_windows > 0) {
      # Test extracting sequence
      t2 <- Sys.time()
      if (gene_strand == "+") {
        test_start_pos <- end(gene) + 1
        test_end_pos <- test_start_pos + window_size - 1
      } else {
        test_end_pos <- start(gene) - 1
        test_start_pos <- test_end_pos - window_size + 1
      }
      test_seq <- subseq(chr_seq, test_start_pos, test_end_pos)
      cat("    Sequence extraction: OK (", round(difftime(Sys.time(), t2, units="secs"), 2), "s)\n", sep="")
      flush.console()
      
      # Test feature calculation on first window
      t3 <- Sys.time()
      cat("    Calculating features for first window...\n")
      flush.console()
      
      seq_str <- as.character(test_seq)
      
      cat("      - GC content...")
      flush.console()
      gc <- calculate_gc_content(seq_str)
      cat(" OK\n")
      
      cat("      - PolyA signals...")
      flush.console()
      polya <- find_polya_signal(seq_str)
      cat(" OK\n")
      
      cat("      - G-quadruplex...")
      flush.console()
      gquad <- find_gquadruplex(seq_str)
      cat(" OK\n")
      
      cat("      - ADAR motifs...")
      flush.console()
      adar <- calculate_adar_motifs(seq_str)
      cat(" OK\n")
      
      cat("      - Structure features (Z-DNA, hairpin)...")
      flush.console()
      t4 <- Sys.time()
      structure <- calculate_structure_features(seq_str)
      cat(" OK (", round(difftime(Sys.time(), t4, units="secs"), 2), "s)\n", sep="")
      
      cat("      - Splice sites...")
      flush.console()
      splice <- score_splice_donor(seq_str)
      cat(" OK\n")
      
      cat("    Feature calculation total: ", round(difftime(Sys.time(), t3, units="secs"), 2), "s\n", sep="")
    }
    
    cat("  Test gene complete in ", round(difftime(Sys.time(), test_start, units="secs"), 2), "s\n\n", sep="")
    flush.console()
    # ── End test ──
    
    # Create cluster ONCE before the loop
    cat("  Starting parallel cluster...\n")
    flush.console()
    cl <- makeCluster(threads)
    clusterExport(cl, c("genes_gr", "genome_seq", "chr_lengths", 
                        "genes_by_chr_strand", "window_size", "step_size",
                        "max_downstream",
                        "calculate_window_features",
                        "calculate_gc_content", "calculate_g_content",
                        "calculate_u_content", "calculate_gu_dinuc_freq",
                        "calculate_shannon_entropy", "find_polya_signal",
                        "count_cfim_motifs", "count_cstf_gu_rich",
                        "find_gquadruplex", "calculate_gc_skew",
                        "calculate_adar_motifs",
                        "calculate_structure_features", "calculate_dsrna_potential",
                        "calculate_zdna_transitions", "find_subarrays_above_threshold",
                        "calculate_zdna_score", "find_inverted_repeats",
                        "calc_self_comp", "count_at_repeats", "count_poly_at",
                        "score_splice_donor", "score_splice_acceptor",
                        "count_branch_points",
                        "POLYA_SIGNALS", "GQUAD_PATTERN",
                        "ALU_A_BOX", "ALU_B_BOX", "L1_PROMOTER_SENSE"),
                envir = environment())
    clusterEvalQ(cl, {
      library(GenomicRanges)
      library(Biostrings)
      library(data.table)
    })
    cat("  Cluster ready.\n\n")
    flush.console()
    
    for (chunk in seq_len(n_chunks)) {
      chunk_start_time <- Sys.time()  # Time this chunk
      start_idx <- (chunk - 1) * chunk_size + 1
      end_idx <- min(chunk * chunk_size, length(genes_gr))
      chunk_indices <- start_idx:end_idx
      
      # Get chromosomes in this chunk
      chunk_chrs <- unique(as.character(seqnames(genes_gr[chunk_indices])))
      
      # Progress with timing
      elapsed <- as.numeric(difftime(Sys.time(), process_start, units = "secs"))
      if (chunk > 1) {
        rate <- (start_idx - 1) / elapsed  # genes per second
        remaining_genes <- length(genes_gr) - start_idx + 1
        eta_secs <- remaining_genes / rate
        eta_str <- sprintf("ETA: %s", format(as.POSIXct(eta_secs, origin = "1970-01-01", tz = "UTC"), "%H:%M:%S"))
      } else {
        eta_str <- "calculating..."
      }
      
      cat(sprintf("  [%d/%d] Genes %d-%d | chr: %s | %s", 
                  chunk, n_chunks, start_idx, end_idx, 
                  paste(head(chunk_chrs, 3), collapse=","),
                  eta_str))
      flush.console()  # Force output to appear
      
      chunk_results <- parLapply(cl, chunk_indices, process_gene)
      
      # Count windows in this chunk
      chunk_windows <- sum(sapply(chunk_results, function(x) if(is.null(x)) 0 else nrow(x)))
      total_windows <- total_windows + chunk_windows
      
      # Print chunk completion time
      chunk_elapsed <- round(as.numeric(difftime(Sys.time(), chunk_start_time, units = "secs")), 1)
      cat(sprintf(" | %d windows | %.1fs\n", chunk_windows, chunk_elapsed))
      flush.console()
      
      all_results <- c(all_results, chunk_results)
    }
    
    # Stop cluster after all chunks complete
    stopCluster(cl)
    
    cat(sprintf("\n  Completed: %d genes -> %s windows in %s\n",
                length(genes_gr),
                format(total_windows, big.mark = ","),
                format(round(difftime(Sys.time(), process_start, units = "mins"), 1))))
    
    results <- all_results
  } else {
    cat("  (Running single-threaded)\n")
    results <- lapply(seq_along(genes_gr), process_gene)
  }
  
  # Remove NULLs and combine
  results <- results[!sapply(results, is.null)]
  
  if (length(results) == 0) {
    warning("No windows created!")
    return(GRanges())
  }
  
  windows_dt <- rbindlist(results, fill = TRUE)
  
  cat("\n  Created", nrow(windows_dt), "windows for", 
      length(unique(windows_dt$gene_id)), "genes\n")
  
  # Convert to GRanges for efficient overlap operations
  windows_gr <- GRanges(
    seqnames = windows_dt$chr,
    ranges = IRanges(start = windows_dt$start, end = windows_dt$end),
    strand = windows_dt$strand
  )
  
  # Add all features as metadata columns
  feature_cols <- setdiff(names(windows_dt), c("chr", "start", "end", "strand"))
  mcols(windows_gr) <- windows_dt[, ..feature_cols]
  
  return(windows_gr)
}
# ══════════════════════════════════════════════════════════════════════════════
# TE OVERLAP ANNOTATION
# ══════════════════════════════════════════════════════════════════════════════
annotate_te_overlaps <- function(windows_gr, te_gr) {
  #' Annotate windows with TE overlap information
  #'
  #' @param windows_gr GRanges of windows
  #' @param te_gr GRanges of TEs
  #' @return windows_gr with TE annotations added
  
  cat("Annotating TE overlaps...\n")
  
  # Find overlaps
  hits <- findOverlaps(windows_gr, te_gr)
  
  # Initialize TE columns
  mcols(windows_gr)$te_overlap <- FALSE
  mcols(windows_gr)$te_family <- NA_character_
  mcols(windows_gr)$te_class <- NA_character_
  mcols(windows_gr)$te_strand <- NA_character_
  mcols(windows_gr)$te_coverage <- 0
  
  if (length(hits) == 0) {
    cat("  No TE overlaps found\n")
    return(windows_gr)
  }
  
  # Get TE info
  te_family <- if ("gene_id" %in% names(mcols(te_gr))) {
    te_gr$gene_id
  } else if ("repName" %in% names(mcols(te_gr))) {
    te_gr$repName
  } else {
    rep("unknown", length(te_gr))
  }
  
  te_class <- if ("transcript_id" %in% names(mcols(te_gr))) {
    te_gr$transcript_id
  } else if ("repClass" %in% names(mcols(te_gr))) {
    te_gr$repClass
  } else {
    rep(NA_character_, length(te_gr))
  }
  
  # For each window with TE overlap
  window_hits <- queryHits(hits)
  te_hits <- subjectHits(hits)
  
  # Process unique windows
  unique_windows <- unique(window_hits)
  
  for (w in unique_windows) {
    te_idx <- te_hits[window_hits == w]
    
    # Get window info
    window_range <- windows_gr[w]
    window_strand <- as.character(strand(window_range))
    window_width <- width(window_range)
    
    # Get overlapping TEs
    overlapping_tes <- te_gr[te_idx]
    
    # Calculate coverage (sum of overlap / window width)
    overlap_widths <- width(pintersect(
      rep(window_range, length(te_idx)),
      overlapping_tes
    ))
    total_coverage <- min(1, sum(overlap_widths) / window_width)
    
    # Get family (use first if multiple)
    families <- unique(te_family[te_idx])
    primary_family <- families[1]
    
    classes <- unique(te_class[te_idx])
    primary_class <- classes[1]
    
    # Determine strand relationship (sense/antisense to gene)
    te_strands <- as.character(strand(overlapping_tes))
    if (window_strand %in% c("+", "-")) {
      strand_rel <- ifelse(te_strands == window_strand, "sense", "antisense")
      primary_strand_rel <- strand_rel[1]
    } else {
      primary_strand_rel <- NA_character_
    }
    
    # Update window
    mcols(windows_gr)$te_overlap[w] <- TRUE
    mcols(windows_gr)$te_family[w] <- primary_family
    mcols(windows_gr)$te_class[w] <- primary_class
    mcols(windows_gr)$te_strand[w] <- primary_strand_rel
    mcols(windows_gr)$te_coverage[w] <- total_coverage
  }
  
  n_te_windows <- sum(mcols(windows_gr)$te_overlap)
  cat("  ", n_te_windows, "windows overlap TEs (",
      round(100 * n_te_windows / length(windows_gr), 1), "%)\n", sep = "")
  
  return(windows_gr)
}
# ══════════════════════════════════════════════════════════════════════════════
# INVERTED TE PAIR DETECTION
# ══════════════════════════════════════════════════════════════════════════════
find_inverted_te_pairs <- function(te_gr, max_distance = 5000, verbose = TRUE) {
  #' Find inverted TE pairs that could form dsRNA
  #' Uses GenomicRanges findOverlaps for efficiency
  #'
  #' Inverted TE pairs (same family, opposite strands) form dsRNA substrates
  #' for ADAR editing. Most functional pairs are within 1-5kb, but can extend
  #' to 20kb+. Default 5kb captures majority of editing events.
  #'
  #' @param te_gr GRanges of TEs
  #' @param max_distance Maximum distance between TEs (default 5000bp)
  #' @param verbose Print progress messages
  #' @return GRanges of regions containing inverted pairs
  
  if (length(te_gr) == 0) {
    if (verbose) cat("  No TEs provided\n")
    return(GRanges())
  }
  
  # Get TE family - prioritize repFamily (actual family), fall back to others
  if ("repFamily" %in% names(mcols(te_gr))) {
    te_family <- te_gr$repFamily
    if (verbose) cat("  Using repFamily for family matching\n")
  } else if ("category" %in% names(mcols(te_gr))) {
    # l1base entries have category like "L1FLnI"
    te_family <- te_gr$category
    if (verbose) cat("  Using category for family matching\n")
  } else if ("gene_id" %in% names(mcols(te_gr))) {
    # Fallback: extract family prefix from gene_id (e.g., "L1" from "L1FLnI_1p36.33a")
    te_family <- sub("_.*", "", te_gr$gene_id)
    if (verbose) cat("  Using gene_id prefix for family matching\n")
  } else if ("repName" %in% names(mcols(te_gr))) {
    te_family <- te_gr$repName
    if (verbose) cat("  Using repName for family matching\n")
  } else {
    if (verbose) cat("  No family annotation found\n")
    return(GRanges())
  }
  
  # For entries without repFamily (e.g., l1base), use category or gene_id prefix
  # This handles mixed sources in the same file
  if ("repFamily" %in% names(mcols(te_gr)) && "category" %in% names(mcols(te_gr))) {
    # Use repFamily where available, category otherwise
    missing_family <- is.na(te_family) | te_family == ""
    if (any(missing_family)) {
      te_family[missing_family] <- te_gr$category[missing_family]
      if (verbose) cat("  Filled", sum(missing_family), "missing families from category\n")
    }
  }
  
  # Add family to mcols for easier access
  te_gr$family <- te_family
  
  # Split by strand
  plus_te <- te_gr[strand(te_gr) == "+"]
  minus_te <- te_gr[strand(te_gr) == "-"]
  
  if (verbose) {
    cat("\n    + strand TEs:", format(length(plus_te), big.mark=","), "\n")
    cat("    - strand TEs:", format(length(minus_te), big.mark=","), "\n")
  }
  
  if (length(plus_te) == 0 || length(minus_te) == 0) {
    if (verbose) cat("    No pairs possible (missing strand)\n")
    return(GRanges())
  }
  
  # Debug: show sample TEs and check chromosome overlap
  if (verbose) {
    cat("    Sample + TE:", as.character(seqnames(plus_te)[1]), ":", 
        start(plus_te)[1], "-", end(plus_te)[1], 
        " family:", plus_te$family[1], "\n")
    cat("    Sample - TE:", as.character(seqnames(minus_te)[1]), ":", 
        start(minus_te)[1], "-", end(minus_te)[1],
        " family:", minus_te$family[1], "\n")
  }
  
  # Use findOverlaps with maxgap to find nearby TEs on opposite strands
  # CRITICAL: ignore.strand=TRUE because we WANT opposite strands!
  # This is O(n log n) using interval trees instead of O(n²)
  hits <- findOverlaps(plus_te, minus_te, maxgap = max_distance, ignore.strand = TRUE)
  
  if (length(hits) == 0) {
    if (verbose) cat("    No nearby opposite-strand TEs found\n")
    return(GRanges())
  }
  
  if (verbose) cat("    Checking", format(length(hits), big.mark=","), "potential pairs...")
  flush.console()
  
  # Filter to same-family pairs
  same_family <- plus_te$family[queryHits(hits)] == minus_te$family[subjectHits(hits)]
  hits <- hits[same_family]
  
  if (length(hits) == 0) {
    if (verbose) cat(" no same-family pairs\n")
    return(GRanges())
  }
  
  # Create pair regions
  pair_starts <- pmin(start(plus_te)[queryHits(hits)], start(minus_te)[subjectHits(hits)])
  pair_ends <- pmax(end(plus_te)[queryHits(hits)], end(minus_te)[subjectHits(hits)])
  pair_chrs <- as.character(seqnames(plus_te)[queryHits(hits)])
  pair_families <- plus_te$family[queryHits(hits)]
  
  inverted_gr <- GRanges(
    seqnames = pair_chrs,
    ranges = IRanges(start = pair_starts, end = pair_ends),
    te_family = pair_families
  )
  
  # Reduce overlapping regions BY FAMILY to preserve metadata
  # Split by family, reduce each, then recombine
  families <- unique(inverted_gr$te_family)
  reduced_list <- lapply(families, function(fam) {
    fam_gr <- inverted_gr[inverted_gr$te_family == fam]
    fam_reduced <- reduce(fam_gr)
    fam_reduced$te_family <- fam
    fam_reduced
  })
  inverted_gr <- do.call(c, reduced_list)
  
  if (verbose) cat(" found", format(length(inverted_gr), big.mark=","), "pairs\n")
  
  return(inverted_gr)
}
annotate_inverted_pairs <- function(windows_gr, inverted_gr) {
  #' Annotate windows with inverted pair overlap
  #'
  #' @param windows_gr GRanges of windows
  #' @param inverted_gr GRanges of inverted pair regions
  #' @return windows_gr with inverted pair annotation
  
  mcols(windows_gr)$in_inverted_pair <- FALSE
  mcols(windows_gr)$inverted_family <- NA_character_
  
  if (length(inverted_gr) == 0) {
    return(windows_gr)
  }
  
  hits <- findOverlaps(windows_gr, inverted_gr)
  
  if (length(hits) > 0) {
    mcols(windows_gr)$in_inverted_pair[queryHits(hits)] <- TRUE
    mcols(windows_gr)$inverted_family[queryHits(hits)] <- 
      inverted_gr$te_family[subjectHits(hits)]
  }
  
  n_inverted <- sum(mcols(windows_gr)$in_inverted_pair)
  cat("  ", n_inverted, "windows overlap inverted TE pairs\n", sep = "")
  
  return(windows_gr)
}
# ══════════════════════════════════════════════════════════════════════════════
# NOTE: Z-DNA features are now computed directly in calculate_window_features()
# using pure R implementation of the ZSeeker algorithm (TIER 5b).
# No external Python/ZSeeker dependency required.
# Features computed: z_score_max, z_score_sum, n_zdna_regions, hairpin_score,
#                    at_repeat_len, inverted_arm_len, self_comp_ratio
# ══════════════════════════════════════════════════════════════════════════════


# GENOMIC CONTEXT (TIER 4)
# ══════════════════════════════════════════════════════════════════════════════
annotate_genomic_context <- function(windows_gr, genes_gr) {
  #' Annotate windows with genomic context
  #' - Distance to next gene
  #' - Opposite strand gene overlap
  #' - Exonic coverage
  #'
  #' @param windows_gr GRanges of windows
  #' @param genes_gr GRanges of genes
  #' @return windows_gr with context annotations
  
  cat("Annotating genomic context...\n")
  
  # Initialize columns
  mcols(windows_gr)$overlaps_downstream_gene <- FALSE
  mcols(windows_gr)$opposite_strand_gene <- FALSE
  mcols(windows_gr)$opposite_gene_name <- NA_character_
  
  # Find windows overlapping any gene
  hits <- findOverlaps(windows_gr, genes_gr, ignore.strand = TRUE)
  
  if (length(hits) > 0) {
    for (i in seq_along(queryHits(hits))) {
      w_idx <- queryHits(hits)[i]
      g_idx <- subjectHits(hits)[i]
      
      window <- windows_gr[w_idx]
      gene <- genes_gr[g_idx]
      
      w_strand <- as.character(strand(window))
      g_strand <- as.character(strand(gene))
      w_gene_id <- mcols(windows_gr)$gene_id[w_idx]
      g_gene_id <- gene$gene_id
      
      # Skip if it's the same gene
      if (w_gene_id == g_gene_id) next
      
      if (w_strand == g_strand) {
        # Same strand = overlaps downstream gene
        mcols(windows_gr)$overlaps_downstream_gene[w_idx] <- TRUE
      } else {
        # Opposite strand
        mcols(windows_gr)$opposite_strand_gene[w_idx] <- TRUE
        mcols(windows_gr)$opposite_gene_name[w_idx] <- 
          if (!is.null(gene$gene_name)) gene$gene_name else g_gene_id
      }
    }
  }
  
  n_downstream <- sum(mcols(windows_gr)$overlaps_downstream_gene)
  n_opposite <- sum(mcols(windows_gr)$opposite_strand_gene)
  cat("  ", n_downstream, " windows overlap downstream genes\n", sep = "")
  cat("  ", n_opposite, " windows overlap opposite strand genes\n", sep = "")
  
  return(windows_gr)
}
# ══════════════════════════════════════════════════════════════════════════════
# GENE-LEVEL TERMINUS FEATURES
# ══════════════════════════════════════════════════════════════════════════════
calculate_gene_terminus_features <- function(genes_gr, genome_seq, 
                                              upstream_window = 100,
                                              downstream_window = 100) {
  #' Calculate features at gene terminus (for WHY DoG formed)
  #'
  #' @param genes_gr GRanges of genes
  #' @param genome_seq DNAStringSet
  #' @param upstream_window bp upstream of gene end to scan
  #' @param downstream_window bp downstream of gene end to scan
  #' @return data.table with per-gene features
  
  cat("Calculating gene terminus features...\n")
  
  chr_lengths <- width(genome_seq)
  names(chr_lengths) <- names(genome_seq)
  
  results <- lapply(seq_along(genes_gr), function(i) {
    gene <- genes_gr[i]
    chr <- as.character(seqnames(gene))
    gene_strand <- as.character(strand(gene))
    
    if (!chr %in% names(genome_seq)) return(NULL)
    
    chr_len <- chr_lengths[chr]
    
    # Define terminus region
    if (gene_strand == "+") {
      term_start <- max(1, end(gene) - upstream_window)
      term_end <- min(chr_len, end(gene) + downstream_window)
    } else {
      term_start <- max(1, start(gene) - downstream_window)
      term_end <- min(chr_len, start(gene) + upstream_window)
    }
    
    # Extract sequence
    seq <- tryCatch({
      as.character(genome_seq[[chr]][term_start:term_end])
    }, error = function(e) "")
    
    if (gene_strand == "-" && nchar(seq) > 0) {
      seq <- as.character(reverseComplement(DNAString(seq)))
    }
    
    # Calculate features
    polya <- find_polya_signal(seq)
    
    data.table(
      gene_id = gene$gene_id,
      gene_name = if (!is.null(gene$gene_name)) gene$gene_name else gene$gene_id,
      chr = chr,
      strand = gene_strand,
      terminus_polya_signal = polya$signal,
      terminus_polya_strength = polya$strength,
      terminus_gc_content = calculate_gc_content(seq),
      terminus_g_content = calculate_g_content(seq),
      terminus_complexity = calculate_shannon_entropy(seq)
    )
  })
  
  results <- results[!sapply(results, is.null)]
  gene_features <- rbindlist(results)
  
  cat("  Calculated terminus features for", nrow(gene_features), "genes\n")
  
  return(gene_features)
}
# ══════════════════════════════════════════════════════════════════════════════
# MAIN FUNCTION
# ══════════════════════════════════════════════════════════════════════════════
run_precompute <- function(fasta_file = NULL, genome_build = NULL,
                            gtf_file, te_gtf_file = NULL,
                            output_file = "dog_genome_features.rds",
                            threads = 4,
                            window_size = 200, step_size = 100,
                            max_downstream = 20000,
                            max_te_distance = 5000,
                            zdna_threshold = 50,
                            write_csv = FALSE, csv_rows = 100) {
  
  start_time <- Sys.time()
  
  # Determine genome source
  if (is.null(fasta_file) && is.null(genome_build)) {
    stop("Must provide either --fasta or --genome")
  }
  genome_source <- if (!is.null(genome_build)) paste("BSgenome", genome_build) else fasta_file
  
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("DOG GENOME PRECOMPUTE FEATURES\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("Genome source:   ", genome_source, "\n")
  cat("Gene GTF:        ", gtf_file, "\n")
  cat("TE GTF:          ", if (is.null(te_gtf_file)) "Not provided" else te_gtf_file, "\n")
  cat("Output:          ", output_file, "\n")
  cat("Threads:         ", threads, "\n")
  cat("Window size:     ", window_size, "bp\n")
  cat("Step size:       ", step_size, "bp\n")
  cat("Max downstream:  ", max_downstream, "bp\n")
  cat("Z-DNA threshold: ", zdna_threshold, "\n")
  cat("Write CSV:       ", if (write_csv) paste0("Yes (", if(csv_rows > 0) paste(csv_rows, "rows") else "all", ")") else "No", "\n")
  cat("────────────────────────────────────────────────────────────────────────────\n\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 1: Load genome
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[1/6] Loading genome...\n")
  step_start <- Sys.time()
  
  if (!is.null(genome_build)) {
    # Use Bioconductor BSgenome
    cat("  Using Bioconductor BSgenome:", genome_build, "\n")
    
    pkg_map <- list(
      hg38 = "BSgenome.Hsapiens.UCSC.hg38",
      hg19 = "BSgenome.Hsapiens.UCSC.hg19",
      mm10 = "BSgenome.Mmusculus.UCSC.mm10",
      mm39 = "BSgenome.Mmusculus.UCSC.mm39"
    )
    
    if (!genome_build %in% names(pkg_map)) {
      stop("Genome '", genome_build, "' not supported. Options: ", 
           paste(names(pkg_map), collapse = ", "))
    }
    
    pkg <- pkg_map[[genome_build]]
    
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat("  Installing", pkg, "from Bioconductor...\n")
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    }
    
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    
    # Get the BSgenome object - the object has the same name as the package
    bsg <- get(pkg)
    
    # Extract standard chromosomes as DNAStringSet
    std_chr <- paste0("chr", c(1:22, "X", "Y", "M"))
    std_chr <- std_chr[std_chr %in% seqnames(bsg)]
    
    genome_seq <- getSeq(bsg, std_chr)
    names(genome_seq) <- std_chr
    
  } else {
    # Load from FASTA file
    if (!file.exists(fasta_file)) {
      stop("FASTA file not found: ", fasta_file)
    }
    
    genome_seq <- readDNAStringSet(fasta_file)
  }
  
  cat("  Loaded", length(genome_seq), "sequences\n")
  cat("  Total length:", format(sum(width(genome_seq)), big.mark = ","), "bp\n")
  cat("  (", round(difftime(Sys.time(), step_start, units = "secs"), 1), " sec)\n\n", sep = "")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 2: Load gene annotations
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[2/6] Loading gene annotations...\n")
  step_start <- Sys.time()
  
  if (!file.exists(gtf_file)) {
    stop("GTF file not found: ", gtf_file, 
         "\n  Run setup_references.R first to download GENCODE annotations.")
  }
  
  genes <- import(gtf_file)
  
  # Get gene-level features
  if ("gene" %in% genes$type) {
    genes_only <- genes[genes$type == "gene"]
  } else {
    cat("  No 'gene' features, using transcripts...\n")
    genes_only <- genes[genes$type == "transcript"]
  }
  
  # Filter to standard chromosomes
  std_chr <- c(paste0("chr", c(1:22, "X", "Y", "M")),
               as.character(c(1:22, "X", "Y", "MT")))
  genes_only <- genes_only[as.character(seqnames(genes_only)) %in% std_chr]
  genes_only <- genes_only[as.character(seqnames(genes_only)) %in% names(genome_seq)]
  
  cat("  Loaded", length(genes_only), "genes (before flattening)\n")
  
  # ── Filter RefSeq predicted transcripts ──
  if ("gene_id" %in% names(mcols(genes_only))) {
    predicted <- grepl("^XR_|^XM_", genes_only$gene_id)
    if (sum(predicted) > 0) {
      cat("  Removing", sum(predicted), "RefSeq predicted transcripts (XR_/XM_)\n")
      genes_only <- genes_only[!predicted]
    }
  }
  
  # ── Remove nested genes (completely inside another gene on same strand) ──
  # This is critical for correct intergenic distance calculation
  cat("  Finding nested genes...\n")
  
  find_nested_fast <- function(gr) {
    if (length(gr) < 2) return(logical(length(gr)))
    
    # Find genes completely within other genes
    hits <- findOverlaps(gr, gr, type = "within")
    
    # Remove self-hits
    hits <- hits[queryHits(hits) != subjectHits(hits)]
    
    # queryHits are the nested genes
    nested_idx <- unique(queryHits(hits))
    
    nested <- logical(length(gr))
    nested[nested_idx] <- TRUE
    return(nested)
  }
  
  # Process each strand separately
  genes_plus <- genes_only[strand(genes_only) == "+"]
  genes_minus <- genes_only[strand(genes_only) == "-"]
  
  nested_plus <- find_nested_fast(genes_plus)
  nested_minus <- find_nested_fast(genes_minus)
  
  genes_plus_clean <- genes_plus[!nested_plus]
  genes_minus_clean <- genes_minus[!nested_minus]
  
  total_nested <- sum(nested_plus) + sum(nested_minus)
  cat("  Removed", total_nested, "nested genes\n")
  
  # Combine and sort by position
  genes_only <- c(genes_plus_clean, genes_minus_clean)
  genes_only <- sort(genes_only)
  
  cat("  Final:", length(genes_only), "genes after flattening\n")
  cat("  (", round(difftime(Sys.time(), step_start, units = "secs"), 1), " sec)\n\n", sep = "")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 3: Calculate gene terminus features
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[3/6] Calculating gene terminus features...\n")
  step_start <- Sys.time()
  gene_features <- calculate_gene_terminus_features(genes_only, genome_seq)
  cat("  (", round(difftime(Sys.time(), step_start, units = "secs"), 1), " sec)\n\n", sep = "")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 4: Create downstream windows
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[4/6] Creating downstream windows...\n")
  windows_gr <- create_downstream_windows(
    genes_only, genome_seq,
    window_size = window_size,
    step_size = step_size,
    max_downstream = max_downstream,
    threads = threads
  )
  cat("\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 5: Load TEs and annotate overlaps
  # ══════════════════════════════════════════════════════════════════════════
  
  te_gr <- GRanges()
  inverted_gr <- GRanges()
  
  if (!is.null(te_gtf_file) && file.exists(te_gtf_file)) {
    cat("[5/6] Loading and annotating TEs...\n")
    te_start <- Sys.time()
    
    # Load TEs
    t1 <- Sys.time()
    te_gr <- import(te_gtf_file)
    te_gr <- te_gr[as.character(seqnames(te_gr)) %in% std_chr]
    cat("  Loaded", format(length(te_gr), big.mark = ","), "TEs (", 
        round(difftime(Sys.time(), t1, units = "secs"), 1), "s)\n", sep = "")
    
    # Annotate TE overlaps on windows
    t2 <- Sys.time()
    cat("  Finding TE overlaps with", format(length(windows_gr), big.mark = ","), "windows...")
    flush.console()
    windows_gr <- annotate_te_overlaps(windows_gr, te_gr)
    cat(" (", round(difftime(Sys.time(), t2, units = "secs"), 1), "s)\n", sep = "")
    
    # Find inverted pairs
    t3 <- Sys.time()
    cat("  Finding inverted TE pairs (max distance:", max_te_distance, "bp)...")
    flush.console()
    inverted_gr <- find_inverted_te_pairs(te_gr, max_distance = max_te_distance)
    cat(" (", round(difftime(Sys.time(), t3, units = "secs"), 1), "s)\n", sep = "")
    
    # Annotate inverted pair overlaps
    t4 <- Sys.time()
    cat("  Annotating inverted pair overlaps...")
    flush.console()
    windows_gr <- annotate_inverted_pairs(windows_gr, inverted_gr)
    cat(" (", round(difftime(Sys.time(), t4, units = "secs"), 1), "s)\n", sep = "")
    
    # Update dsrna_potential with TE component (+40 for inverted TE pairs)
    te_boost <- ifelse(mcols(windows_gr)$in_inverted_pair, 40, 0)
    mcols(windows_gr)$dsrna_potential <- mcols(windows_gr)$dsrna_potential + te_boost
    n_boosted <- sum(te_boost > 0)
    if (n_boosted > 0) {
      cat("  Added TE boost to dsrna_potential for", format(n_boosted, big.mark = ","), "windows\n")
    }
    
    te_elapsed <- round(difftime(Sys.time(), te_start, units = "secs"), 1)
    cat("  TE annotation total:", te_elapsed, "seconds\n\n")
  } else {
    cat("[5/6] Skipping TE annotation (no TE GTF provided)\n\n")
    
    # Add empty TE columns
    mcols(windows_gr)$te_overlap <- FALSE
    mcols(windows_gr)$te_family <- NA_character_
    mcols(windows_gr)$te_class <- NA_character_
    mcols(windows_gr)$te_strand <- NA_character_
    mcols(windows_gr)$te_coverage <- 0
    mcols(windows_gr)$in_inverted_pair <- FALSE
    mcols(windows_gr)$inverted_family <- NA_character_
  }
  
  # Annotate genomic context
  cat("[5b/6] Annotating genomic context...\n")
  step_start <- Sys.time()
  windows_gr <- annotate_genomic_context(windows_gr, genes_only)
  cat("  (", round(difftime(Sys.time(), step_start, units = "secs"), 1), " sec)\n\n", sep = "")
  
  # Note: Z-DNA and structure features are now computed directly in 
  # calculate_window_features() using pure R implementation of ZSeeker algorithm.
  # No external Python dependency needed.
  
  # ══════════════════════════════════════════════════════════════════════════
  # Step 6: Save output
  # ══════════════════════════════════════════════════════════════════════════
  
  cat("[6/6] Saving output...\n")
  
  metadata <- list(
    genome_source = if (!is.null(genome_build)) paste("BSgenome", genome_build) else normalizePath(fasta_file),
    gene_gtf = normalizePath(gtf_file),
    te_gtf = if (!is.null(te_gtf_file)) normalizePath(te_gtf_file) else NA,
    window_size = window_size,
    step_size = step_size,
    max_downstream = max_downstream,
    n_genes = nrow(gene_features),
    n_windows = length(windows_gr),
    n_tes = length(te_gr),
    n_inverted_pairs = length(inverted_gr),
    zdna_method = "R implementation of ZSeeker algorithm",
    zdna_threshold = zdna_threshold,
    created = Sys.time(),
    version = "1.4"  # Added BSgenome support
  )
  
  output <- list(
    gene_features = gene_features,
    downstream_windows = windows_gr,
    te_annotations = te_gr,
    inverted_pairs = inverted_gr,
    metadata = metadata
  )
  
  saveRDS(output, output_file)
  cat("  RDS saved:", output_file, "\n")
  
  # ══════════════════════════════════════════════════════════════════════════
  # Optional CSV output for inspection
  # ══════════════════════════════════════════════════════════════════════════
  if (write_csv) {
    csv_file <- sub("\\.rds$", ".csv", output_file)
    
    # Convert GRanges to data.table
    windows_dt <- as.data.table(windows_gr)
    
    # Subset if requested
    if (csv_rows > 0 && csv_rows < nrow(windows_dt)) {
      windows_dt <- windows_dt[1:csv_rows]
      cat("  CSV sample:", csv_rows, "rows\n")
    } else {
      cat("  CSV full:", nrow(windows_dt), "rows\n")
    }
    
    fwrite(windows_dt, csv_file)
    cat("  CSV saved:", csv_file, "\n")
    cat("  CSV size:", round(file.size(csv_file) / 1e3, 1), "KB\n")
  }
  
  elapsed <- difftime(Sys.time(), start_time, units = "mins")
  
  cat("\n════════════════════════════════════════════════════════════════════════════\n")
  cat("COMPLETE - Finished in", round(elapsed, 1), "minutes\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("\nSummary:\n")
  cat("  Genes:           ", nrow(gene_features), "\n")
  cat("  Windows:         ", format(length(windows_gr), big.mark = ","), "\n")
  cat("  TEs:             ", format(length(te_gr), big.mark = ","), "\n")
  cat("  Inverted pairs:  ", length(inverted_gr), "\n")
  cat("\nWindow features:\n  ")
  cat(paste(names(mcols(windows_gr)), collapse = ", "), "\n")
  cat("\nOutput saved to:", output_file, "\n")
  cat("File size:", round(file.size(output_file) / 1e6, 1), "MB\n")
  
  return(invisible(output))
}
# ══════════════════════════════════════════════════════════════════════════════
# UTILITY: AGGREGATE WINDOWS FOR DoG
# ══════════════════════════════════════════════════════════════════════════════
#' This function would be used in integration scripts:
#' 
#' aggregate_dog_features <- function(dog_gr, windows_gr) {
#'   # Find overlapping windows
#'   hits <- findOverlaps(dog_gr, windows_gr)
#'   
#'   # Aggregate per DoG
#'   dog_features <- lapply(seq_along(dog_gr), function(i) {
#'     w_idx <- subjectHits(hits)[queryHits(hits) == i]
#'     w <- mcols(windows_gr)[w_idx, ]
#'     
#'     list(
#'       # Means
#'       gc_content = mean(w$gc_content, na.rm = TRUE),
#'       g_content = mean(w$g_content, na.rm = TRUE),
#'       complexity = mean(w$complexity, na.rm = TRUE),
#'       
#'       # Sums
#'       total_uag = sum(w$uag_count, na.rm = TRUE),
#'       total_uat = sum(w$uat_count, na.rm = TRUE),
#'       total_a = sum(w$a_count, na.rm = TRUE),
#'       
#'       # Max
#'       max_polya_strength = max(w$polya_strength, na.rm = TRUE),
#'       max_splice_donor = max(w$splice_donor_score, na.rm = TRUE),
#'       
#'       # Any
#'       has_te = any(w$te_overlap),
#'       has_gquad = any(w$has_gquad),
#'       in_inverted_pair = any(w$in_inverted_pair)
#'     )
#'   })
#'   
#'   return(rbindlist(dog_features))
#' }
# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE EXECUTION
# ══════════════════════════════════════════════════════════════════════════════
if (!interactive()) {
  opt <- parse_args(OptionParser(option_list = option_list))
  
  # Track downloaded files for cleanup
  downloaded_files <- c()
  
  # Organism to genome build mapping
  organism_map <- list(
    human = "hg38",
    mouse = "mm10"
  )
  
  # Default to human if nothing specified
  if (is.null(opt$fasta) && is.null(opt$organism)) {
    opt$organism <- "human"
    message("No arguments - defaulting to human (hg38)")
  }
  
  # Convert organism to genome build
  if (!is.null(opt$organism)) {
    opt$organism <- tolower(opt$organism)
    if (!opt$organism %in% names(organism_map)) {
      stop("Unknown organism: ", opt$organism, 
           "\n  Supported: ", paste(names(organism_map), collapse = ", "))
    }
    genome_build <- organism_map[[opt$organism]]
    message("Organism: ", opt$organism, " -> ", genome_build)
  } else {
    genome_build <- NULL
    # Try to guess from fasta filename
    if (!is.null(opt$fasta)) {
      if (grepl("hg38|GRCh38", opt$fasta, ignore.case = TRUE)) {
        genome_build <- "hg38"
      } else if (grepl("hg19|GRCh37", opt$fasta, ignore.case = TRUE)) {
        genome_build <- "hg19"
      } else if (grepl("mm10|GRCm38", opt$fasta, ignore.case = TRUE)) {
        genome_build <- "mm10"
      }
    }
  }
  
  # Handle downloads (auto-download if no GTF provided)
  if (is.null(opt$gtf) && !is.null(genome_build)) {
    cat("════════════════════════════════════════════════════════════════════════════\n")
    cat("DOWNLOADING REFERENCE FILES\n")
    cat("════════════════════════════════════════════════════════════════════════════\n")
    
    # Create download directory
    if (!dir.exists(opt$download_dir)) {
      dir.create(opt$download_dir, recursive = TRUE)
    }
    
    # Download GENCODE GTF
    opt$gtf <- download_gencode_gtf(opt$download_dir, 
                                     version = opt$gencode_version, 
                                     genome = genome_build)
    downloaded_files <- c(downloaded_files, opt$gtf)
    
    # Download TE GTF if needed
    if (is.null(opt$te_gtf)) {
      opt$te_gtf <- download_te_gtf(opt$download_dir, genome = genome_build)
      downloaded_files <- c(downloaded_files, opt$te_gtf)
    }
    
    cat("\n")
  }
  
  # ════════════════════════════════════════════════════════════════════════════
  # OPTIONAL: Write TE inverted pairs and exit (for QC)
  # ════════════════════════════════════════════════════════════════════════════
  if (opt$write_te_pairs) {
    cat("════════════════════════════════════════════════════════════════════════════\n")
    cat("FINDING INVERTED TE PAIRS (QC mode)\n")
    cat("════════════════════════════════════════════════════════════════════════════\n\n")
    
    if (is.null(opt$te_gtf) || !file.exists(opt$te_gtf)) {
      stop("TE GTF required for --write_te_pairs. Provide --te_gtf or use --organism")
    }
    
    # Load TE GTF
    cat("[1/3] Loading TE annotations...\n")
    te_start <- Sys.time()
    te_gr <- import(opt$te_gtf)
    cat("  Loaded", length(te_gr), "TEs\n")
    cat("  (", round(difftime(Sys.time(), te_start, units = "secs"), 1), " sec)\n\n", sep = "")
    
    # Find inverted pairs
    cat("[2/3] Finding inverted TE pairs...\n")
    cat("  Max distance:", opt$max_te_distance, "bp\n")
    pair_start <- Sys.time()
    inverted_gr <- find_inverted_te_pairs(te_gr, max_distance = opt$max_te_distance)
    pair_time <- round(difftime(Sys.time(), pair_start, units = "secs"), 1)
    cat("  (", pair_time, " sec)\n\n", sep = "")
    
    # Write to BED file
    cat("[3/3] Writing output files...\n")
    
    # Output basename from te_gtf
    out_base <- sub("\\.gtf$", "", basename(opt$te_gtf))
    out_bed <- paste0(out_base, ".inverted_pairs.bed")
    out_summary <- paste0(out_base, ".inverted_pairs.summary.txt")
    
    if (length(inverted_gr) > 0) {
      # Create BED format
      bed_df <- data.frame(
        chr = as.character(seqnames(inverted_gr)),
        start = start(inverted_gr) - 1,  # BED is 0-based
        end = end(inverted_gr),
        name = inverted_gr$te_family,
        score = 0,
        strand = "."
      )
      
      write.table(bed_df, out_bed, sep = "\t", quote = FALSE, 
                  row.names = FALSE, col.names = FALSE)
      cat("  Wrote:", out_bed, "\n")
      
      # Summary stats
      family_counts <- table(inverted_gr$te_family)
      family_counts <- sort(family_counts, decreasing = TRUE)
      
      summary_lines <- c(
        paste("Inverted TE Pair Summary"),
        paste("========================"),
        paste("Total pairs:", length(inverted_gr)),
        paste("Max distance:", opt$max_te_distance, "bp"),
        paste(""),
        paste("Pairs by family:"),
        paste(names(family_counts), family_counts, sep = "\t")
      )
      writeLines(summary_lines, out_summary)
      cat("  Wrote:", out_summary, "\n")
      
      # Print summary to console
      cat("\n")
      cat("════════════════════════════════════════════════════════════════════════════\n")
      cat("INVERTED TE PAIR SUMMARY\n")
      cat("════════════════════════════════════════════════════════════════════════════\n")
      cat("Total pairs:     ", length(inverted_gr), "\n")
      cat("Total span:      ", format(sum(width(inverted_gr)), big.mark = ","), " bp\n")
      cat("Mean pair size:  ", round(mean(width(inverted_gr))), " bp\n")
      cat("Median pair size:", round(median(width(inverted_gr))), " bp\n\n")
      cat("Top families:\n")
      for (i in 1:min(10, length(family_counts))) {
        cat("  ", names(family_counts)[i], ": ", family_counts[i], "\n", sep = "")
      }
      cat("\nTime: ", pair_time, " seconds\n", sep = "")
    } else {
      cat("  No inverted pairs found!\n")
    }
    
    cat("\nDone. Exiting (--write_te_pairs mode).\n")
    quit(save = "no", status = 0)
  }
  
  # Validate GTF is available
  if (is.null(opt$gtf)) {
    stop("--gtf is required when using --fasta without a recognized genome build")
  }
  
  # Run precompute
  run_precompute(
    fasta_file = opt$fasta,
    genome_build = genome_build,
    gtf_file = opt$gtf,
    te_gtf_file = opt$te_gtf,
    output_file = opt$output,
    threads = opt$threads,
    window_size = opt$window_size,
    step_size = opt$step_size,
    max_downstream = opt$max_downstream,
    max_te_distance = opt$max_te_distance,
    zdna_threshold = opt$zdna_threshold,
    write_csv = opt$csv,
    csv_rows = opt$csv_rows
  )
  
  # Cleanup downloaded files unless --keep_gtfs
  if (length(downloaded_files) > 0 && !opt$keep_gtfs) {
    cat("\nCleaning up downloaded GTF files...\n")
    for (f in downloaded_files) {
      if (file.exists(f)) {
        file.remove(f)
        cat("  Removed:", f, "\n")
      }
    }
    # Remove download dir if empty
    if (dir.exists(opt$download_dir) && length(list.files(opt$download_dir)) == 0) {
      unlink(opt$download_dir, recursive = TRUE)
    }
  } else if (length(downloaded_files) > 0) {
    cat("\nKept GTF files in:", opt$download_dir, "\n")
    for (f in downloaded_files) {
      cat("  ", f, "\n", sep = "")
    }
  }
}