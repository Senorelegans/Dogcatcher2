#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# GENERATE SYNTHETIC EXPRESSION SWEEP
#
# Uses the SAME gene selection and DoG assignments as the original synthetic,
# but generates separate BAMs at each expression level (10, 25, 50, 100, 250,
# 500, 1000x). This creates a clean expression sweep for line plots.
#
# Requires: existing synthetic_truth.tsv from generate_dog_transcriptome.R
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Biostrings)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(rtracklayer)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript generate_expression_sweep.R <truth_tsv> <output_dir> <expression_level>")
}

truth_file <- args[1]
output_dir <- args[2]
target_expr <- as.integer(args[3])

cat("══════════════════════════════════════════════════════════════════════════\n")
cat("SYNTHETIC EXPRESSION SWEEP — ", target_expr, "x coverage\n")
cat("══════════════════════════════════════════════════════════════════════════\n\n")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
genome <- BSgenome.Hsapiens.UCSC.hg38

# Load original truth table (same genes, same DoG assignments)
truth <- fread(truth_file)
cat("Loaded truth:", nrow(truth), "genes\n")
cat("  DoG genes:", sum(truth$is_dog), "\n")
cat("  Negative genes:", sum(!truth$is_dog), "\n")

# Override expression to target level for ALL genes
truth[, expression := target_expr]

# ── Build transcriptome ──────────────────────────────────────────────────────
cat("\nBuilding transcriptome at", target_expr, "x...\n")

# Load GTF for exon sequences
gtf_file <- Sys.getenv("GTF_FILE", "/projects/mame5141/references/hg38/gencode_genes.gtf")
if (!file.exists(gtf_file)) {
  # Try local
  gtf_file <- "/Users/m/data/references/hg38/gencode.v44.annotation.gtf"
}
gtf <- import(gtf_file)
exons <- gtf[gtf$type == "exon"]

all_seqs <- DNAStringSet()
tx_names <- character()
counts_gene <- integer()
counts_dog <- integer()

decay_half_life <- 5000
decay_lambda <- log(2) / decay_half_life
noise_length <- 10000
noise_fraction <- 0.015

for (i in seq_len(nrow(truth))) {
  row <- truth[i]

  # Get gene sequence from exons
  g_exons <- exons[exons$gene_id == row$gene_id]
  if (length(g_exons) == 0) {
    # Use full gene body
    seq_range <- GRanges(row$chr, IRanges(row$gene_start, row$gene_end), strand = row$strand)
    gene_seq <- getSeq(genome, seq_range)[[1]]
  } else {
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

  # Gene body transcript
  gene_name <- row$gene_name
  all_seqs <- c(all_seqs, {s <- DNAStringSet(gene_seq); names(s) <- gene_name; s})
  tx_names <- c(tx_names, gene_name)
  counts_gene <- c(counts_gene, target_expr)

  # Background noise transcript (for ALL genes)
  if (row$strand == "+") {
    ns <- row$gene_end + 1
    ne <- min(row$gene_end + noise_length, length(genome[[row$chr]]))
  } else {
    ne <- row$gene_start - 1
    ns <- max(row$gene_start - noise_length, 1)
  }
  if (ne > ns) {
    noise_seq <- getSeq(genome, GRanges(row$chr, IRanges(ns, ne), strand = row$strand))[[1]]
    noise_name <- paste0(gene_name, "_noise")
    all_seqs <- c(all_seqs, {s <- DNAStringSet(noise_seq); names(s) <- noise_name; s})
    tx_names <- c(tx_names, noise_name)
    counts_dog <- c(counts_dog, max(1, round(target_expr * noise_fraction)))
  }

  # DoG transcripts
  if (row$is_dog && row$dog_length > 0) {
    chunk_size <- 1000
    n_chunks <- as.integer(row$dog_length) %/% chunk_size
    base_rt_count <- target_expr * row$rt_fraction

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
      dog_name <- paste0(gene_name, "_dog_", ext_length, "bp")
      all_seqs <- c(all_seqs, {s <- DNAStringSet(dog_seq); names(s) <- dog_name; s})
      tx_names <- c(tx_names, dog_name)

      frac_reaching <- exp(-decay_lambda * (ci - 1) * chunk_size)
      frac_next <- exp(-decay_lambda * ci * chunk_size)
      incremental_frac <- frac_reaching - frac_next
      chunk_count <- max(1, round(base_rt_count * incremental_frac))
      counts_dog <- c(counts_dog, chunk_count)
    }
  }
}

cat("  Total transcripts:", length(all_seqs), "\n")

# Save FASTA
fasta_file <- file.path(output_dir, paste0("synth_", target_expr, "x.fa"))
writeXStringSet(all_seqs, fasta_file)
cat("  Saved:", fasta_file, "\n")

# Save truth (with updated expression)
truth_out <- file.path(output_dir, paste0("truth_", target_expr, "x.tsv"))
fwrite(truth, truth_out, sep = "\t")

# Build count matrix for polyester
all_counts <- c(counts_gene, counts_dog)
count_mat <- matrix(all_counts, ncol = 1)
rownames(count_mat) <- tx_names

cat("\nGenerating reads with polyester...\n")
library(polyester)

simulate_experiment_countmat(
  fasta = fasta_file,
  readmat = count_mat,
  outdir = file.path(output_dir, paste0("reads_", target_expr, "x")),
  paired = TRUE,
  readlen = 150,
  fraglen = 250,
  fragsd = 25,
  error_rate = 0.005,
  seed = 42
)

cat("Done! Reads in:", file.path(output_dir, paste0("reads_", target_expr, "x")), "\n")
