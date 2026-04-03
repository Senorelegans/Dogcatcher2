#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# GENERATE SYNTHETIC DOG TRANSCRIPTOME
#
# Creates a custom transcriptome with known DoGs for benchmarking Dogcatcher
# detectors with perfect ground truth — no annotation ambiguity, no polyA
# confusion, exact known DoG positions.
#
# ── Biological basis ────────────────────────────────────────────────────────
#
# Parameters are derived from the DoG literature:
#   - Vilborg et al. 2015 (Mol Cell): ~10% of protein-coding genes produce
#     DoGs under stress, average length 14kb, range 5kb to >200kb
#   - Vilborg et al. 2017 (PNAS): DoG regions depleted for AAUAAA motifs,
#     open chromatin past gene ends
#
# ── Coverage decay model ───────────────────────────────────────────────────
#
# Real DoGs show exponential coverage decay downstream of the TES:
#   coverage(d) = initial_signal * exp(-lambda * d)
#
# We measured the decay rate from PacBio IsoSeq read endpoints in HepG2
# (SG-NEx dataset, 10,045 genes with readthrough):
#   - lambda = 0.000141 per bp
#   - Half-life = 4,919 bp (~5kb)
#   - At 10kb: ~25% of initial signal remains
#   - At 20kb: ~6% remains
#   - At 50kb: ~0.1% remains
#
# To simulate this decay with polyester (which generates uniform coverage
# per transcript), we create multiple sub-transcripts at 1kb intervals:
#   - gene + 1kb DoG extension (highest count)
#   - gene + 2kb DoG extension (lower count)
#   - gene + 3kb DoG extension (even lower)
#   - ... up to the full DoG length
# Each sub-transcript gets an incremental count proportional to the
# fraction of transcripts that terminate in that 1kb chunk. When aligned,
# the overlapping reads create a decaying coverage profile.
#
# ── Background noise ───────────────────────────────────────────────────────
#
# Real intergenic regions have low-level signal (~1-2% of gene body) from:
#   - DNA contamination in RNA-seq libraries
#   - Multimapped reads from repetitive elements
#   - Low-level pervasive transcription
# We add a noise transcript (10kb intergenic) at 1.5% of gene expression
# for ALL genes (both DoG and negative), so detectors must distinguish
# real readthrough from background.
#
# ── Experimental design ────────────────────────────────────────────────────
#
# 200 real HepG2 protein-coding genes selected from GENCODE:
#   - 100 genes with synthetic DoGs (positives)
#   - 100 genes without DoGs (negatives — test false positive rate)
#
# Parameters varied across DoG genes:
#   DoG length:       5kb, 10kb, 20kb, 50kb, 100kb (20 genes each)
#   Expression level: 10x (low), 100x (med), 1000x (high) — mixed per bin
#   RT fraction:      10%, 25% — fraction of transcripts that read through
#
# Gene selection criteria:
#   - Protein-coding, on standard chromosomes
#   - Gene body 5-100kb (reasonable size)
#   - >=120kb intergenic space downstream (room for 100kb DoGs)
#
# Output:
#   synthetic_transcriptome.fa — FASTA of all transcripts
#   synthetic_truth.tsv — ground truth table with exact DoG positions
#   simulated_reads/ — polyester PE150 FASTQ files (3 replicates)
#
# Usage:
#   Rscript generate_dog_transcriptome.R \
#     --gtf /path/to/gencode_genes.gtf \
#     --genome /path/to/hg38.fa \
#     --output_dir synthetic_out
# ══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicFeatures)
  library(rtracklayer)
  library(Biostrings)
  library(BSgenome)
  library(polyester)
  library(data.table)
  library(optparse)
})

option_list <- list(
  make_option(c("-g", "--gtf"), type = "character", default = NULL,
              help = "Gene annotation GTF (GENCODE)"),
  make_option(c("--genome"), type = "character", default = NULL,
              help = "Genome FASTA (hg38)"),
  make_option(c("-o", "--output_dir"), type = "character", default = "synthetic_out",
              help = "Output directory"),
  make_option(c("--n_dog_genes"), type = "integer", default = 100,
              help = "Number of genes to add DoGs to [default: 100]"),
  make_option(c("--n_negative_genes"), type = "integer", default = 100,
              help = "Number of negative (no DoG) genes [default: 100]"),
  make_option(c("--read_length"), type = "integer", default = 150,
              help = "Simulated read length [default: 150]"),
  make_option(c("--fragment_length"), type = "integer", default = 250,
              help = "Fragment length mean [default: 250]"),
  make_option(c("--seed"), type = "integer", default = 42,
              help = "Random seed [default: 42]")
)

generate_synthetic <- function(gtf_file, genome_file, output_dir,
                                n_dog_genes = 100, n_negative_genes = 100,
                                read_length = 150, fragment_length = 250,
                                seed = 42) {

  set.seed(seed)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("SYNTHETIC DOG TRANSCRIPTOME GENERATOR\n")
  cat("════════════════════════════════════════════════════════════════════════════\n\n")

  # ── Load genome ─────────────────────────────────────────────────────────
  cat("[1/5] Loading genome...\n")
  genome <- readDNAStringSet(genome_file)
  # Clean names (keep just chr1, chr2, etc.)
  names(genome) <- sub(" .*", "", names(genome))
  cat("  Loaded", length(genome), "sequences\n")

  # ── Load GTF and select candidate genes ────────────────────────────────
  cat("\n[2/5] Selecting candidate genes...\n")
  gtf <- import(gtf_file)

  # Get protein-coding genes on standard chromosomes
  genes <- gtf[gtf$type == "gene"]
  std_chr <- paste0("chr", c(1:22, "X"))
  genes <- genes[as.character(seqnames(genes)) %in% std_chr]

  if ("gene_type" %in% names(mcols(genes))) {
    genes <- genes[genes$gene_type == "protein_coding"]
  }

  # Filter: reasonable size (5-100kb), not on chrY/chrM, has intergenic space
  gene_widths <- width(genes)
  genes <- genes[gene_widths >= 5000 & gene_widths <= 100000]
  genes <- sort(genes)

  # Check intergenic distance to next gene (same strand)
  # Need at least 120kb intergenic for 100kb DoGs
  good_genes <- logical(length(genes))
  for (chr in unique(as.character(seqnames(genes)))) {
    for (s in c("+", "-")) {
      idx <- which(as.character(seqnames(genes)) == chr & as.character(strand(genes)) == s)
      if (length(idx) < 2) next
      chr_genes <- genes[idx]
      # Intergenic distance to next gene
      if (s == "+") {
        intergenic <- c(start(chr_genes)[-1] - end(chr_genes)[-length(chr_genes)], NA)
      } else {
        intergenic <- c(start(chr_genes)[-1] - end(chr_genes)[-length(chr_genes)], NA)
      }
      good_genes[idx] <- !is.na(intergenic) & intergenic >= 120000
    }
  }
  genes <- genes[good_genes]
  cat("  Candidate genes (protein-coding, 5-100kb, >=120kb intergenic):", length(genes), "\n")

  # Randomly select genes
  n_total <- n_dog_genes + n_negative_genes
  if (length(genes) < n_total) {
    warning("Not enough candidate genes, using all ", length(genes))
    n_total <- length(genes)
    n_dog_genes <- round(n_total / 2)
    n_negative_genes <- n_total - n_dog_genes
  }

  selected_idx <- sample(length(genes), n_total)
  dog_idx <- selected_idx[1:n_dog_genes]
  neg_idx <- selected_idx[(n_dog_genes + 1):n_total]

  dog_genes <- genes[dog_idx]
  neg_genes <- genes[neg_idx]

  cat("  DoG genes:", n_dog_genes, "\n")
  cat("  Negative genes:", n_negative_genes, "\n")

  # ── Assign DoG parameters ──────────────────────────────────────────────
  cat("\n[3/5] Assigning DoG parameters...\n")

  dog_lengths <- c(5000, 10000, 20000, 50000, 100000)
  expression_levels <- c(10, 25, 50, 100, 250, 500, 1000)  # fold coverage (log-spaced)
  rt_fractions <- c(0.10, 0.25)

  # Distribute DoG genes across parameter combos
  n_combos <- length(dog_lengths) * length(rt_fractions)
  genes_per_combo <- n_dog_genes %/% n_combos
  remainder <- n_dog_genes %% n_combos

  truth <- data.table()
  gi <- 1
  for (dl in dog_lengths) {
    for (rtf in rt_fractions) {
      n_this <- genes_per_combo + (if (remainder > 0) { remainder <<- remainder - 1; 1 } else 0)
      if (gi + n_this - 1 > n_dog_genes) n_this <- n_dog_genes - gi + 1
      if (n_this <= 0) break

      for (j in seq_len(n_this)) {
        g <- dog_genes[gi]
        expr <- sample(expression_levels, 1)
        truth <- rbind(truth, data.table(
          gene_id = g$gene_id,
          gene_name = g$gene_name,
          chr = as.character(seqnames(g)),
          strand = as.character(strand(g)),
          gene_start = start(g),
          gene_end = end(g),
          tes = ifelse(as.character(strand(g)) == "+", end(g), start(g)),
          dog_length = dl,
          rt_fraction = rtf,
          expression = expr,
          is_dog = TRUE
        ))
        gi <- gi + 1
      }
    }
  }

  # Add negative genes
  for (i in seq_len(n_negative_genes)) {
    g <- neg_genes[i]
    expr <- sample(expression_levels, 1)
    truth <- rbind(truth, data.table(
      gene_id = g$gene_id,
      gene_name = g$gene_name,
      chr = as.character(seqnames(g)),
      strand = as.character(strand(g)),
      gene_start = start(g),
      gene_end = end(g),
      tes = ifelse(as.character(strand(g)) == "+", end(g), start(g)),
      dog_length = 0,
      rt_fraction = 0,
      expression = expr,
      is_dog = FALSE
    ))
  }

  cat("  Parameter distribution:\n")
  cat("  DoG lengths:", paste(dog_lengths, collapse = ", "), "bp\n")
  cat("  Expression levels:", paste(expression_levels, collapse = ", "), "x\n")
  cat("  RT fractions:", paste(rt_fractions * 100, collapse = ", "), "%\n")

  # ── Extract transcript sequences ───────────────────────────────────────
  cat("\n[4/5] Extracting transcript sequences...\n")

  # Get exons for selected genes from GTF
  exons <- gtf[gtf$type == "exon"]

  all_seqs <- DNAStringSet()
  counts_normal <- numeric()
  counts_dog <- numeric()
  tx_names <- character()

  for (i in seq_len(nrow(truth))) {
    row <- truth[i]
    g_exons <- exons[exons$gene_id == row$gene_id]

    if (length(g_exons) == 0) {
      # No exons, use full gene body
      seq_range <- GRanges(row$chr, IRanges(row$gene_start, row$gene_end), strand = row$strand)
      gene_seq <- getSeq(genome, seq_range)
      gene_seq <- gene_seq[[1]]
    } else {
      # Use longest transcript's exons
      if ("transcript_id" %in% names(mcols(g_exons))) {
        tx_ids <- unique(g_exons$transcript_id)
        tx_widths <- sapply(tx_ids, function(tid) sum(width(g_exons[g_exons$transcript_id == tid])))
        best_tx <- tx_ids[which.max(tx_widths)]
        g_exons <- g_exons[g_exons$transcript_id == best_tx]
      }
      g_exons <- sort(g_exons)
      exon_seqs <- getSeq(genome, g_exons)
      gene_seq <- unlist(exon_seqs)
    }

    # Normal transcript
    normal_name <- paste0(row$gene_name, "_normal")
    all_seqs <- c(all_seqs, {s <- DNAStringSet(gene_seq); names(s) <- normal_name; s})
    tx_names <- c(tx_names, normal_name)

    # Normal transcript count based on expression level
    normal_count <- round(row$expression * (1 - row$rt_fraction))
    counts_normal <- c(counts_normal, normal_count)

    # Background noise transcript: low-level intergenic signal (~1-2% of gene body)
    # Extends 10kb past TES to simulate mapping noise / DNA contamination
    noise_length <- 10000
    if (row$strand == "+") {
      ns <- row$gene_end + 1
      ne <- min(row$gene_end + noise_length, length(genome[[row$chr]]))
      noise_region <- getSeq(genome, GRanges(row$chr, IRanges(ns, ne), strand = "+"))
    } else {
      ne <- row$gene_start - 1
      ns <- max(row$gene_start - noise_length, 1)
      noise_region <- getSeq(genome, GRanges(row$chr, IRanges(ns, ne), strand = "-"))
    }
    noise_name <- paste0(row$gene_name, "_noise")
    all_seqs <- c(all_seqs, {s <- DNAStringSet(noise_region[[1]]); names(s) <- noise_name; s})
    tx_names <- c(tx_names, noise_name)

    # DoG transcripts (if this gene has a DoG)
    # To simulate realistic decay (half-life ~5kb), we create multiple
    # DoG transcripts at different lengths with exponentially decreasing counts.
    # Each sub-transcript = gene body + DoG up to that length.
    # This produces decaying coverage downstream of TES when reads are aligned.
    if (row$is_dog) {
      decay_half_life <- 5000  # bp, from PacBio data
      decay_lambda <- log(2) / decay_half_life

      # Create sub-transcripts at 1kb intervals up to dog_length
      chunk_size <- 1000
      n_chunks <- row$dog_length %/% chunk_size
      base_rt_count <- row$expression * row$rt_fraction

      for (ci in seq_len(n_chunks)) {
        ext_length <- ci * chunk_size

        if (row$strand == "+") {
          dog_start <- row$gene_end + 1
          dog_end <- min(row$gene_end + ext_length, length(genome[[row$chr]]))
          dog_region <- getSeq(genome, GRanges(row$chr, IRanges(dog_start, dog_end), strand = "+"))
        } else {
          dog_end <- row$gene_start - 1
          dog_start <- max(row$gene_start - ext_length, 1)
          dog_region <- getSeq(genome, GRanges(row$chr, IRanges(dog_start, dog_end), strand = "-"))
        }

        dog_seq <- xscat(gene_seq, dog_region[[1]])
        dog_name <- paste0(row$gene_name, "_dog_", ext_length, "bp")
        all_seqs <- c(all_seqs, {s <- DNAStringSet(dog_seq); names(s) <- dog_name; s})
        tx_names <- c(tx_names, dog_name)

        # Exponential decay: fraction of transcripts reaching this length
        # This is the INCREMENTAL count (transcripts that end in this chunk)
        frac_reaching <- exp(-decay_lambda * (ci - 1) * chunk_size)
        frac_next <- exp(-decay_lambda * ci * chunk_size)
        incremental_frac <- frac_reaching - frac_next
        chunk_count <- max(1, round(base_rt_count * incremental_frac))
        counts_dog <- c(counts_dog, chunk_count)
      }
    }
  }

  cat("  Total transcripts:", length(all_seqs), "\n")

  # ── Save FASTA ──────────────────────────────────────────────────────────
  fasta_file <- file.path(output_dir, "synthetic_transcriptome.fa")
  writeXStringSet(all_seqs, fasta_file)
  cat("  Saved:", fasta_file, "\n")

  # ── Generate short reads with polyester ────────────────────────────────
  cat("\n[5/5] Simulating short reads with polyester...\n")

  # Build count matrix (transcripts × samples)
  # We simulate 3 replicates with Poisson noise
  n_tx <- length(all_seqs)
  count_matrix <- matrix(0, nrow = n_tx, ncol = 3)
  noise_frac <- 0.015  # 1.5% of gene body expression as background noise

  for (j in 1:3) {
    for (i in seq_len(nrow(truth))) {
      row <- truth[i]

      # Normal transcript
      normal_idx <- which(tx_names == paste0(row$gene_name, "_normal"))
      if (length(normal_idx) > 0) {
        base_count <- round(row$expression * (1 - row$rt_fraction))
        count_matrix[normal_idx, j] <- max(1, rpois(1, base_count))
      }

      # Background noise transcript
      noise_idx <- which(tx_names == paste0(row$gene_name, "_noise"))
      if (length(noise_idx) > 0) {
        noise_count <- max(1, rpois(1, row$expression * noise_frac))
        count_matrix[noise_idx, j] <- noise_count
      }

      # DoG sub-transcripts (already have counts from decay calculation)
      if (row$is_dog) {
        chunk_size <- 1000
        n_chunks <- row$dog_length %/% chunk_size
        decay_half_life <- 5000
        decay_lambda <- log(2) / decay_half_life
        base_rt_count <- row$expression * row$rt_fraction

        for (ci in seq_len(n_chunks)) {
          ext_length <- ci * chunk_size
          dog_name <- paste0(row$gene_name, "_dog_", ext_length, "bp")
          dog_idx <- which(tx_names == dog_name)
          if (length(dog_idx) > 0) {
            frac_reaching <- exp(-decay_lambda * (ci - 1) * chunk_size)
            frac_next <- exp(-decay_lambda * ci * chunk_size)
            incremental <- frac_reaching - frac_next
            chunk_count <- max(1, rpois(1, base_rt_count * incremental))
            count_matrix[dog_idx, j] <- chunk_count
          }
        }
      }
    }
  }

  reads_dir <- file.path(output_dir, "simulated_reads")
  dir.create(reads_dir, showWarnings = FALSE)

  simulate_experiment_countmat(
    fasta = fasta_file,
    readmat = count_matrix,
    outdir = reads_dir,
    readlen = read_length,
    fraglen = fragment_length,
    fragsd = 40,
    paired = TRUE,
    seed = seed,
    gzip = TRUE
  )

  cat("  Reads saved to:", reads_dir, "\n")

  # ── Save truth table ────────────────────────────────────────────────────
  truth_file <- file.path(output_dir, "synthetic_truth.tsv")
  fwrite(truth, truth_file, sep = "\t")
  cat("  Truth table:", truth_file, "\n")

  cat("\n════════════════════════════════════════════════════════════════════════════\n")
  cat("SYNTHETIC DATA GENERATION COMPLETE\n")
  cat("════════════════════════════════════════════════════════════════════════════\n")
  cat("  DoG genes:", sum(truth$is_dog), "\n")
  cat("  Negative genes:", sum(!truth$is_dog), "\n")
  cat("  Total transcripts:", length(all_seqs), "\n")
  cat("  FASTA:", fasta_file, "\n")
  cat("  Reads:", reads_dir, "\n")
  cat("  Truth:", truth_file, "\n")
  cat("\nNext steps:\n")
  cat("  1. Align reads: STAR --readFilesIn simulated_reads/sample_01_1.fasta.gz ...\n")
  cat("  2. Run dogcatcher: Rscript dogcatcher.R --bam aligned.bam --gtf genes.gtf\n")
  cat("  3. Compare results against synthetic_truth.tsv\n")

  return(invisible(truth))
}

# ── CLI ───────────────────────────────────────────────────────────────────
if (!interactive()) {
  opt <- parse_args(OptionParser(option_list = option_list))
  if (is.null(opt$gtf)) stop("--gtf is required")
  if (is.null(opt$genome)) stop("--genome is required")

  generate_synthetic(
    gtf_file = opt$gtf,
    genome_file = opt$genome,
    output_dir = opt$output_dir,
    n_dog_genes = opt$n_dog_genes,
    n_negative_genes = opt$n_negative_genes,
    read_length = opt$read_length,
    fragment_length = opt$fragment_length,
    seed = opt$seed
  )
}
