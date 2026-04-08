#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER TE ENRICHMENT
#
# Tests whether transposable elements are enriched in DoG regions compared
# to matched-length control regions downstream of non-DoG genes.
#
# Analysis:
#   1. Load consensus DoGs and gene annotations
#   2. Build matched-length control regions (non-DoG genes, same length
#      distribution, clipped to intergenic space)
#   3. Overlap DoG and control regions with RepeatMasker TE annotations
#   4. Count TEs per family per kb (Alu, L1, HERV, SVA, DNA transposons)
#   5. Test enrichment (Wilcoxon rank-sum per family, Bonferroni correction)
#   6. Optional: inverted Alu dsRNA pair enrichment (Fisher's exact)
#   7. Optional: telescope/stellarscope TE expression in DoG vs control
#   8. Generate publication plots
#
# Usage:
#   # Minimal: just consensus + RepeatMasker
#   Rscript dogcatcher2_te_enrichment.R \
#     --dogs consensus_results.csv \
#     --gtf gencode.v44.gtf \
#     --te_gtf TE_repeatmasker_full.gtf \
#     --output_dir te_enrichment_out
#
#   # With dsRNA pairs (from AUTORESEARCH alu_dsrna_pairs.tsv)
#   Rscript dogcatcher2_te_enrichment.R \
#     --dogs consensus_results.csv \
#     --gtf gencode.v44.gtf \
#     --te_gtf TE_repeatmasker_full.gtf \
#     --dsrna_pairs alu_dsrna_pairs.tsv \
#     --output_dir te_enrichment_out
#
#   # With telescope counts for HERV/L1 expression
#   Rscript dogcatcher2_te_enrichment.R \
#     --dogs consensus_results.csv \
#     --gtf gencode.v44.gtf \
#     --te_gtf TE_repeatmasker_full.gtf \
#     --telescope telescope_counts/ \
#     --output_dir te_enrichment_out
#
#   # Caller-stratified (for paper figure — needs venn data)
#   Rscript dogcatcher2_te_enrichment.R \
#     --dogs consensus_results.csv \
#     --gtf gencode.v44.gtf \
#     --te_gtf TE_repeatmasker_full.gtf \
#     --venn venn_data_all_celllines.tsv \
#     --truth_dir longread_truth/ \
#     --dsrna_pairs alu_dsrna_pairs.tsv \
#     --telescope telescope_counts/ \
#     --output_dir te_enrichment_out
#
# Input format (from dogcatcher_filter.R):
#   consensus_results.csv with columns:
#     dog_id, type, chr, start, end, strand, gene_id, gene_name,
#     gene_start, gene_end, length, global, intergenic_length, n_samples
#
# Output:
#   output_dir/
#   ├── te_enrichment_results.csv       # Per-region TE counts
#   ├── te_enrichment_stats.csv         # Wilcoxon test results per family
#   ├── te_enrichment_density.pdf       # Violin plot: TEs/kb by family
#   ├── dsrna_enrichment_stats.csv      # Fisher's exact (if --dsrna_pairs)
#   ├── dsrna_enrichment.pdf            # dsRNA pair fraction plot
#   ├── te_expression_stats.csv         # Telescope DE (if --telescope)
#   └── te_expression.pdf               # TE expression plot
#
# ══════════════════════════════════════════════════════════════════════════════
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(data.table)
  library(optparse)
  library(ggplot2)
})

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════
option_list <- list(
  # Required
  make_option(c("-d", "--dogs"), type = "character", default = NULL,
              help = "Consensus DoGs CSV from dogcatcher_filter.R [REQUIRED]"),
  make_option(c("-g", "--gtf"), type = "character", default = NULL,
              help = "Gene annotation GTF (GENCODE) [REQUIRED]"),
  make_option(c("-t", "--te_gtf"), type = "character", default = NULL,
              help = "RepeatMasker TE annotation GTF [REQUIRED]"),
  make_option(c("-o", "--output_dir"), type = "character", default = "te_enrichment_out",
              help = "Output directory [default: te_enrichment_out]"),

  # Optional TE inputs
  make_option(c("--dsrna_pairs"), type = "character", default = NULL,
              help = "Inverted Alu dsRNA pairs TSV (from find_alu_dsrna_pairs.py)"),
  make_option(c("--telescope"), type = "character", default = NULL,
              help = "Telescope output directory or counts file"),
  make_option(c("--te_gtf_locus"), type = "character", default = NULL,
              help = "TE GTF with locus-level coordinates for telescope overlap (e.g. retro.hg38.v1.gtf)"),

  # Caller-stratified analysis (paper figure)
  make_option(c("--venn"), type = "character", default = NULL,
              help = "Venn data TSV (gene_id, in_truth, in_segmented, in_artdeco)"),
  make_option(c("--truth_dir"), type = "character", default = NULL,
              help = "Directory with long-read truth TSVs for DoG coordinates"),

  # Control region parameters
  make_option(c("--n_controls"), type = "integer", default = 5,
              help = "Number of control regions per DoG length bin [default: 5]"),
  make_option(c("--seed"), type = "integer", default = 42,
              help = "Random seed for control sampling [default: 42]"),

  # Plot options
  make_option(c("--plot_format"), type = "character", default = "pdf",
              help = "Plot format: pdf or png [default: pdf]"),
  make_option(c("--plot_width"), type = "numeric", default = 10,
              help = "Plot width in inches [default: 10]"),
  make_option(c("--plot_height"), type = "numeric", default = 6,
              help = "Plot height in inches [default: 6]")
)

opt_parser <- OptionParser(option_list = option_list,
                           description = "TE enrichment analysis for DoG regions")
opt <- parse_args(opt_parser)

if (is.null(opt$dogs)) stop("--dogs is required")
if (is.null(opt$gtf))  stop("--gtf is required")
if (is.null(opt$te_gtf)) stop("--te_gtf is required")

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

safe_fread <- function(file, ...) {
  tryCatch(fread(file, ...), error = function(e) {
    warning("Failed to read: ", file, " — ", e$message)
    return(NULL)
  })
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: LOAD DOGS AND GENES
# ══════════════════════════════════════════════════════════════════════════════
log_msg("Loading consensus DoGs from: ", opt$dogs)
dogs_dt <- fread(opt$dogs)
log_msg("  Loaded ", nrow(dogs_dt), " regions")

# Keep only sense DoGs (DOG type) for primary analysis
dogs_only <- dogs_dt[type == "DOG"]
log_msg("  ", nrow(dogs_only), " sense DoGs (type=DOG)")

dog_gr <- GRanges(
  seqnames = dogs_only$chr,
  ranges   = IRanges(start = dogs_only$start, end = dogs_only$end),
  strand   = dogs_only$strand,
  dog_id   = dogs_only$dog_id,
  gene_id  = dogs_only$gene_id,
  gene_name = dogs_only$gene_name,
  length   = dogs_only$length,
  intergenic_length = dogs_only$intergenic_length
)

# Load gene GTF
log_msg("Loading gene annotations from: ", opt$gtf)
genes <- import(opt$gtf)
genes <- genes[genes$type == "gene"]
log_msg("  ", length(genes), " genes")

# Build gene_id -> gene GRanges lookup
gene_ids_with_dogs <- unique(dogs_only$gene_id)
log_msg("  ", length(gene_ids_with_dogs), " genes with DoGs")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: BUILD MATCHED-LENGTH CONTROL REGIONS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("Building matched-length control regions...")

# Get all protein-coding genes without DoGs
all_dog_genes <- unique(dogs_dt$gene_id)  # all types, not just DOG
pc_genes <- genes[genes$gene_type == "protein_coding" & !genes$gene_id %in% all_dog_genes]
log_msg("  ", length(pc_genes), " protein-coding genes without any DoG")

# For each candidate control gene, compute available downstream space
# (distance to nearest downstream gene on same strand)
compute_intergenic <- function(gene_gr, all_genes_gr) {
  #' Vectorized: for each gene, find distance to nearest downstream gene.
  #' "Downstream" = past TES on the gene's strand.

  gene_dt <- data.table(
    idx    = seq_along(gene_gr),
    chr    = as.character(seqnames(gene_gr)),
    s      = as.character(strand(gene_gr)),
    gstart = start(gene_gr),
    gend   = end(gene_gr)
  )
  gene_dt[, tes := ifelse(s == "+", gend, gstart)]

  all_dt <- data.table(
    chr    = as.character(seqnames(all_genes_gr)),
    astart = start(all_genes_gr),
    aend   = end(all_genes_gr)
  )

  result <- rep(100000, nrow(gene_dt))

  for (chr_name in unique(gene_dt$chr)) {
    g_idx  <- gene_dt[chr == chr_name, which = TRUE]
    a_sub  <- all_dt[chr == chr_name]
    if (nrow(a_sub) == 0) next

    # Plus strand: downstream = genes starting after TES
    plus_idx <- g_idx[gene_dt$s[g_idx] == "+"]
    if (length(plus_idx) > 0) {
      a_starts <- sort(a_sub$astart)
      for (i in plus_idx) {
        tes_pos <- gene_dt$tes[i]
        # Binary search for first gene start > tes
        j <- findInterval(tes_pos, a_starts) + 1L
        if (j <= length(a_starts)) {
          result[i] <- a_starts[j] - tes_pos
        }
      }
    }

    # Minus strand: downstream = genes ending before TES
    minus_idx <- g_idx[gene_dt$s[g_idx] == "-"]
    if (length(minus_idx) > 0) {
      a_ends <- sort(a_sub$aend)
      for (i in minus_idx) {
        tes_pos <- gene_dt$tes[i]
        j <- findInterval(tes_pos - 1L, a_ends)
        if (j >= 1L) {
          result[i] <- tes_pos - a_ends[j]
        }
      }
    }
  }

  return(result)
}

log_msg("  Computing intergenic distances for control genes...")
intergenic_space <- compute_intergenic(pc_genes, genes)

# Build control region pool: gene + available downstream space
control_pool <- data.table(
  gene_id    = pc_genes$gene_id,
  chr        = as.character(seqnames(pc_genes)),
  gene_start = start(pc_genes),
  gene_end   = end(pc_genes),
  strand     = as.character(strand(pc_genes)),
  intergenic = intergenic_space
)

# Match DoG lengths: bin DoGs by length, sample controls from same bins
dog_lengths <- dogs_only$length
length_bins <- cut(dog_lengths, breaks = quantile(dog_lengths, probs = seq(0, 1, 0.1)),
                   include.lowest = TRUE, labels = FALSE)

log_msg("  Sampling ", opt$n_controls, " controls per DoG length bin...")

control_regions <- list()
for (bin_i in sort(unique(length_bins))) {
  bin_dogs <- dogs_only[length_bins == bin_i]
  # Target length: median of this bin
  target_len <- median(bin_dogs$length)

  # Eligible controls: enough downstream space
  eligible <- control_pool[intergenic > target_len]

  if (nrow(eligible) == 0) {
    log_msg("    Bin ", bin_i, " (len ~", round(target_len), "): no eligible controls, skipping")
    next
  }

  n_sample <- min(nrow(eligible), nrow(bin_dogs) * opt$n_controls)
  sampled <- eligible[sample(.N, n_sample)]

  # Build control GRanges: TES + target_len downstream
  for (j in seq_len(nrow(sampled))) {
    row <- sampled[j]
    if (row$strand == "+") {
      ctrl_start <- row$gene_end + 1
      ctrl_end   <- row$gene_end + target_len
    } else {
      ctrl_end   <- row$gene_start - 1
      ctrl_start <- row$gene_start - target_len
    }
    # Clip to intergenic
    actual_len <- min(target_len, row$intergenic)
    if (row$strand == "+") {
      ctrl_end <- row$gene_end + actual_len
    } else {
      ctrl_start <- row$gene_start - actual_len
    }

    if (ctrl_start < 1) ctrl_start <- 1
    if (ctrl_end <= ctrl_start) next

    control_regions[[length(control_regions) + 1]] <- data.table(
      chr = row$chr, start = ctrl_start, end = ctrl_end,
      strand = row$strand, gene_id = row$gene_id,
      region_type = "control", length_bin = bin_i,
      length = ctrl_end - ctrl_start + 1
    )
  }
}

ctrl_dt <- rbindlist(control_regions)
log_msg("  Built ", nrow(ctrl_dt), " control regions")
log_msg("  DoG median length: ", median(dogs_only$length),
        ", Control median length: ", median(ctrl_dt$length))

ctrl_gr <- GRanges(
  seqnames = ctrl_dt$chr,
  ranges   = IRanges(start = ctrl_dt$start, end = ctrl_dt$end),
  strand   = ctrl_dt$strand,
  region_type = "control"
)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: LOAD TE ANNOTATIONS AND COUNT OVERLAPS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("Loading TE annotations from: ", opt$te_gtf)
te_gr <- import(opt$te_gtf)
log_msg("  ", length(te_gr), " TE loci")

# Classify TE families
# If the GTF has family_id (e.g. hg38_rmsk_TE.gtf: "SINE/Alu", "LINE/L1"),
# use that directly. Otherwise fall back to parsing gene_id names.
classify_te_family_from_id <- function(family_id) {
  ifelse(grepl("SINE/Alu", family_id, fixed = TRUE), "Alu",
  ifelse(grepl("LINE/L1", family_id, fixed = TRUE), "L1",
  ifelse(grepl("LTR|ERV", family_id), "HERV/LTR",
  ifelse(grepl("SVA", family_id, fixed = TRUE), "SVA",
  ifelse(grepl("DNA", family_id, fixed = TRUE), "DNA",
  "Other")))))
}

classify_te_family_from_name <- function(te_name) {
  te_name <- toupper(te_name)
  ifelse(grepl("^ALU|^FLAM|^FRAM", te_name), "Alu",
  ifelse(grepl("^L1", te_name), "L1",
  ifelse(grepl("^HERV|^LTR|^ERV|^MSTA|^MLT|^THE1", te_name), "HERV/LTR",
  ifelse(grepl("^SVA", te_name), "SVA",
  ifelse(grepl("^CHARLIE|^TIGGER|^MARINER|^HSMAR|^DNA|^HAT|^MULE", te_name), "DNA",
  "Other")))))
}

if ("family_id" %in% names(mcols(te_gr))) {
  te_gr$te_family <- classify_te_family_from_id(te_gr$family_id)
} else if ("gene_id" %in% names(mcols(te_gr))) {
  te_gr$te_family <- classify_te_family_from_name(te_gr$gene_id)
} else if ("transcript_id" %in% names(mcols(te_gr))) {
  te_gr$te_family <- classify_te_family_from_name(te_gr$transcript_id)
} else {
  te_gr$te_family <- rep("Other", length(te_gr))
}

log_msg("  TE family counts:")
for (fam in sort(unique(te_gr$te_family))) {
  log_msg("    ", fam, ": ", sum(te_gr$te_family == fam))
}

# Count overlaps per region per TE family
count_te_overlaps <- function(regions_gr, te_annotations, region_label) {
  hits <- findOverlaps(regions_gr, te_annotations)

  results <- data.table(
    region_idx = seq_along(regions_gr),
    region_type = region_label,
    region_length_kb = width(regions_gr) / 1000
  )

  # Count all TEs
  te_counts <- data.table(
    region_idx = queryHits(hits),
    te_family = te_annotations$te_family[subjectHits(hits)]
  )

  # Aggregate: total TEs per region
  total_per_region <- te_counts[, .(n_te_total = .N), by = region_idx]
  results <- merge(results, total_per_region, by = "region_idx", all.x = TRUE)
  results[is.na(n_te_total), n_te_total := 0]
  results[, te_per_kb := n_te_total / region_length_kb]

  # Per-family counts
  families <- c("Alu", "L1", "HERV/LTR", "SVA", "DNA", "Other")
  for (fam in families) {
    fam_counts <- te_counts[te_family == fam, .(n = .N), by = region_idx]
    col_name <- paste0("n_", gsub("[/]", "_", fam))
    col_name_kb <- paste0(gsub("[/]", "_", fam), "_per_kb")
    results <- merge(results, fam_counts, by = "region_idx", all.x = TRUE)
    setnames(results, "n", col_name)
    results[is.na(get(col_name)), (col_name) := 0]
    results[, (col_name_kb) := get(col_name) / region_length_kb]
  }

  return(results)
}

log_msg("Counting TE overlaps in DoG regions...")
dog_te <- count_te_overlaps(dog_gr, te_gr, "DoG")

log_msg("Counting TE overlaps in control regions...")
ctrl_te <- count_te_overlaps(ctrl_gr, te_gr, "Control")

# Combine
all_te <- rbind(dog_te, ctrl_te, fill = TRUE)

fwrite(all_te, file.path(opt$output_dir, "te_enrichment_results.csv"))
log_msg("  Saved te_enrichment_results.csv")

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: STATISTICAL TESTS
# ══════════════════════════════════════════════════════════════════════════════
log_msg("Running enrichment tests...")

families <- c("Alu", "L1", "HERV/LTR", "SVA", "DNA")
density_cols <- c("Alu_per_kb", "L1_per_kb", "HERV_LTR_per_kb", "SVA_per_kb", "DNA_per_kb")

stats_results <- list()
for (i in seq_along(families)) {
  fam <- families[i]
  col <- density_cols[i]

  dog_vals  <- dog_te[[col]]
  ctrl_vals <- ctrl_te[[col]]

  wt <- wilcox.test(dog_vals, ctrl_vals, alternative = "two.sided")

  stats_results[[i]] <- data.table(
    te_family      = fam,
    dog_median     = median(dog_vals, na.rm = TRUE),
    ctrl_median    = median(ctrl_vals, na.rm = TRUE),
    dog_mean       = mean(dog_vals, na.rm = TRUE),
    ctrl_mean      = mean(ctrl_vals, na.rm = TRUE),
    fold_change    = mean(dog_vals, na.rm = TRUE) / max(mean(ctrl_vals, na.rm = TRUE), 0.001),
    wilcox_W       = wt$statistic,
    p_value        = wt$p.value,
    n_dog          = length(dog_vals),
    n_control      = length(ctrl_vals)
  )
}

stats_dt <- rbindlist(stats_results)
stats_dt[, p_adj := p.adjust(p_value, method = "bonferroni")]
stats_dt[, sig := ifelse(p_adj < 0.001, "***",
                  ifelse(p_adj < 0.01, "**",
                  ifelse(p_adj < 0.05, "*", "ns")))]

fwrite(stats_dt, file.path(opt$output_dir, "te_enrichment_stats.csv"))
log_msg("  Enrichment results:")
for (i in seq_len(nrow(stats_dt))) {
  r <- stats_dt[i]
  log_msg(sprintf("    %s: DoG=%.2f/kb, Ctrl=%.2f/kb, FC=%.2f, padj=%.2e %s",
                  r$te_family, r$dog_median, r$ctrl_median,
                  r$fold_change, r$p_adj, r$sig))
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 5: PLOT — TE DENSITY BY FAMILY
# ══════════════════════════════════════════════════════════════════════════════
log_msg("Generating TE density plot...")

# Reshape for ggplot
plot_data <- list()
for (i in seq_along(families)) {
  fam <- families[i]
  col <- density_cols[i]
  plot_data[[length(plot_data) + 1]] <- data.table(
    te_family   = fam,
    te_per_kb   = dog_te[[col]],
    region_type = "DoG"
  )
  plot_data[[length(plot_data) + 1]] <- data.table(
    te_family   = fam,
    te_per_kb   = ctrl_te[[col]],
    region_type = "Control"
  )
}
plot_dt <- rbindlist(plot_data)
plot_dt$te_family <- factor(plot_dt$te_family, levels = families)
plot_dt$region_type <- factor(plot_dt$region_type, levels = c("DoG", "Control"))

p1 <- ggplot(plot_dt, aes(x = te_family, y = te_per_kb, fill = region_type)) +
  geom_violin(position = position_dodge(0.8), scale = "width", alpha = 0.7,
              draw_quantiles = 0.5) +
  geom_boxplot(position = position_dodge(0.8), width = 0.15, outlier.size = 0.3,
               alpha = 0.9) +
  scale_fill_manual(values = c("DoG" = "#E64B35", "Control" = "#4DBBD5"),
                    name = "Region") +
  labs(x = "TE Family", y = "TE Density (elements per kb)",
       title = "TE Enrichment in DoG Regions vs Matched Controls") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = 12),
    plot.title = element_text(face = "bold", size = 14)
  )

# Add significance brackets
for (i in seq_len(nrow(stats_dt))) {
  if (stats_dt$p_adj[i] < 0.05) {
    ymax <- max(plot_dt[te_family == stats_dt$te_family[i]]$te_per_kb, na.rm = TRUE)
    p1 <- p1 + annotate("text", x = i, y = ymax * 1.1,
                         label = stats_dt$sig[i], size = 5)
  }
}

ggsave(file.path(opt$output_dir, paste0("te_enrichment_density.", opt$plot_format)),
       p1, width = opt$plot_width, height = opt$plot_height, dpi = 300)
log_msg("  Saved te_enrichment_density.", opt$plot_format)

# ══════════════════════════════════════════════════════════════════════════════
# STEP 6 (OPTIONAL): INVERTED ALU dsRNA PAIRS
# ══════════════════════════════════════════════════════════════════════════════
if (!is.null(opt$dsrna_pairs) && file.exists(opt$dsrna_pairs)) {
  log_msg("Loading dsRNA pairs from: ", opt$dsrna_pairs)
  pairs <- fread(opt$dsrna_pairs)
  log_msg("  ", nrow(pairs), " inverted Alu pairs across ",
          length(unique(pairs$gene)), " genes")

  # Count pairs per gene
  pairs_per_gene <- pairs[, .(n_dsrna_pairs = .N), by = gene]

  # DoG genes
  dog_genes <- unique(dogs_only$gene_name)
  ctrl_genes <- unique(control_pool$gene_id)

  # We need gene names for control genes too
  gene_name_map <- data.table(
    gene_id = genes$gene_id,
    gene_name = genes$gene_name
  )
  ctrl_gene_names <- gene_name_map[gene_id %in% ctrl_genes]$gene_name

  dog_has_pair  <- sum(dog_genes %in% pairs_per_gene$gene)
  dog_no_pair   <- sum(!dog_genes %in% pairs_per_gene$gene)
  ctrl_has_pair <- sum(ctrl_gene_names %in% pairs_per_gene$gene)
  ctrl_no_pair  <- sum(!ctrl_gene_names %in% pairs_per_gene$gene)

  mat <- matrix(c(dog_has_pair, dog_no_pair, ctrl_has_pair, ctrl_no_pair),
                nrow = 2, dimnames = list(c("has_pair", "no_pair"),
                                          c("DoG", "Control")))
  fisher_res <- fisher.test(mat)

  dsrna_stats <- data.table(
    dog_with_pairs    = dog_has_pair,
    dog_without_pairs = dog_no_pair,
    dog_fraction      = dog_has_pair / (dog_has_pair + dog_no_pair),
    ctrl_with_pairs    = ctrl_has_pair,
    ctrl_without_pairs = ctrl_no_pair,
    ctrl_fraction      = ctrl_has_pair / (ctrl_has_pair + ctrl_no_pair),
    odds_ratio = fisher_res$estimate,
    p_value    = fisher_res$p.value,
    ci_low     = fisher_res$conf.int[1],
    ci_high    = fisher_res$conf.int[2]
  )

  fwrite(dsrna_stats, file.path(opt$output_dir, "dsrna_enrichment_stats.csv"))
  log_msg(sprintf("  dsRNA pairs: DoG=%.1f%%, Control=%.1f%%, OR=%.2f, p=%.2e",
                  dsrna_stats$dog_fraction * 100, dsrna_stats$ctrl_fraction * 100,
                  dsrna_stats$odds_ratio, dsrna_stats$p_value))

  # Also count pairs per region (spatial overlap)
  # Parse locus IDs to get coordinates: e.g. AluJb_chr10_100039913
  parse_alu_locus <- function(lid) {
    parts <- strsplit(lid, "_")
    data.table(
      chr   = sapply(parts, function(x) x[length(x) - 1]),
      start = as.integer(sapply(parts, function(x) x[length(x)]))
    )
  }

  pair_locs_a <- parse_alu_locus(pairs$lid_a)
  pair_locs_b <- parse_alu_locus(pairs$lid_b)

  # Midpoint of each pair
  pair_midpoints <- GRanges(
    seqnames = pair_locs_a$chr,
    ranges = IRanges(
      start = pmin(pair_locs_a$start, pair_locs_b$start),
      end   = pmax(pair_locs_a$start, pair_locs_b$start) + 300  # ~Alu length
    )
  )

  dog_pair_hits  <- countOverlaps(dog_gr, pair_midpoints)
  ctrl_pair_hits <- countOverlaps(ctrl_gr, pair_midpoints)

  dog_has_spatial  <- sum(dog_pair_hits > 0)
  ctrl_has_spatial <- sum(ctrl_pair_hits > 0)

  log_msg(sprintf("  Spatial: %d/%d DoGs (%.1f%%) vs %d/%d controls (%.1f%%) contain dsRNA pairs",
                  dog_has_spatial, length(dog_gr),
                  100 * dog_has_spatial / length(dog_gr),
                  ctrl_has_spatial, length(ctrl_gr),
                  100 * ctrl_has_spatial / length(ctrl_gr)))

  # Save spatial stats
  spatial_mat <- matrix(c(dog_has_spatial, length(dog_gr) - dog_has_spatial,
                          ctrl_has_spatial, length(ctrl_gr) - ctrl_has_spatial),
                        nrow = 2)
  spatial_fisher <- fisher.test(spatial_mat)
  dsrna_spatial_stats <- data.table(
    dog_with_pairs    = dog_has_spatial,
    dog_total         = length(dog_gr),
    dog_fraction      = dog_has_spatial / length(dog_gr),
    ctrl_with_pairs   = ctrl_has_spatial,
    ctrl_total        = length(ctrl_gr),
    ctrl_fraction     = ctrl_has_spatial / length(ctrl_gr),
    odds_ratio        = spatial_fisher$estimate,
    p_value           = spatial_fisher$p.value
  )
  fwrite(dsrna_spatial_stats, file.path(opt$output_dir, "dsrna_spatial_stats.csv"))
  log_msg("  Saved dsrna_spatial_stats.csv")

  # Plot
  bar_dt <- data.table(
    region = c("DoG", "Control"),
    fraction = c(dog_has_spatial / length(dog_gr),
                 ctrl_has_spatial / length(ctrl_gr)),
    n_with = c(dog_has_spatial, ctrl_has_spatial),
    n_total = c(length(dog_gr), length(ctrl_gr))
  )
  bar_dt$region <- factor(bar_dt$region, levels = c("DoG", "Control"))

  p2 <- ggplot(bar_dt, aes(x = region, y = fraction * 100, fill = region)) +
    geom_col(width = 0.6, alpha = 0.8) +
    geom_text(aes(label = sprintf("%d/%d", n_with, n_total)),
              vjust = -0.5, size = 4) +
    scale_fill_manual(values = c("DoG" = "#E64B35", "Control" = "#4DBBD5")) +
    labs(x = NULL, y = "% Regions with Inverted Alu Pairs",
         title = "dsRNA-Forming Alu Pairs in DoG vs Control Regions") +
    theme_classic(base_size = 14) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 14))

  ggsave(file.path(opt$output_dir, paste0("dsrna_enrichment.", opt$plot_format)),
         p2, width = 6, height = opt$plot_height, dpi = 300)
  log_msg("  Saved dsrna_enrichment.", opt$plot_format)
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 7 (OPTIONAL): TELESCOPE TE EXPRESSION IN DOG VS CONTROL
# ══════════════════════════════════════════════════════════════════════════════
if (!is.null(opt$telescope)) {
  log_msg("Loading Telescope results from: ", opt$telescope)

  # Find count files
  if (dir.exists(opt$telescope)) {
    count_files <- list.files(opt$telescope,
                              pattern = "telescope.*report\\.tsv$|telescope.*counts\\.tsv$",
                              full.names = TRUE, recursive = TRUE)
  } else if (file.exists(opt$telescope)) {
    count_files <- opt$telescope
  } else {
    count_files <- character(0)
  }

  if (length(count_files) > 0) {
    # Load and combine
    all_counts <- rbindlist(lapply(count_files, function(f) {
      df <- safe_fread(f)
      if (is.null(df)) return(NULL)
      df$source <- basename(f)
      return(df)
    }), fill = TRUE)

    te_col <- intersect(c("transcript", "locus", "TE"), names(all_counts))[1]
    count_col <- intersect(c("count", "final_count", "est_count"), names(all_counts))[1]

    if (!is.na(te_col) && !is.na(count_col)) {
      # Parse TE locus IDs to get coordinates (e.g. AluJb_chr10_100039913)
      # These encode chr_start in the ID
      te_ids <- all_counts[[te_col]]

      # Try to get coordinates from locus GTF if provided
      if (!is.null(opt$te_gtf_locus) && file.exists(opt$te_gtf_locus)) {
        log_msg("  Loading locus-level TE GTF for coordinate lookup...")
        locus_gr <- import(opt$te_gtf_locus)

        # Match telescope locus IDs to GTF
        locus_id_col <- if ("transcript_id" %in% names(mcols(locus_gr))) {
          locus_gr$transcript_id
        } else {
          locus_gr$gene_id
        }

        # Subset to expressed TEs
        expressed <- all_counts[get(count_col) > 0]
        expressed_avg <- expressed[, .(mean_count = mean(get(count_col), na.rm = TRUE)),
                                  by = te_col]

        # Match to coordinates
        matched_idx <- match(expressed_avg[[te_col]], locus_id_col)
        has_coord <- !is.na(matched_idx)

        if (sum(has_coord) > 0) {
          expressed_gr <- locus_gr[matched_idx[has_coord]]
          mcols(expressed_gr)$mean_count <- expressed_avg$mean_count[has_coord]

          # Overlap with DoG and control regions
          dog_te_expr  <- findOverlaps(dog_gr, expressed_gr)
          ctrl_te_expr <- findOverlaps(ctrl_gr, expressed_gr)

          dog_expr_counts <- mcols(expressed_gr)$mean_count[subjectHits(dog_te_expr)]
          ctrl_expr_counts <- mcols(expressed_gr)$mean_count[subjectHits(ctrl_te_expr)]

          te_expr_stats <- data.table(
            dog_n_expressed  = length(unique(subjectHits(dog_te_expr))),
            ctrl_n_expressed = length(unique(subjectHits(ctrl_te_expr))),
            dog_mean_count   = mean(dog_expr_counts, na.rm = TRUE),
            ctrl_mean_count  = mean(ctrl_expr_counts, na.rm = TRUE),
            dog_median_count = median(dog_expr_counts, na.rm = TRUE),
            ctrl_median_count = median(ctrl_expr_counts, na.rm = TRUE)
          )

          if (length(dog_expr_counts) > 0 && length(ctrl_expr_counts) > 0) {
            wt <- wilcox.test(dog_expr_counts, ctrl_expr_counts)
            te_expr_stats$p_value <- wt$p.value
          }

          fwrite(te_expr_stats, file.path(opt$output_dir, "te_expression_stats.csv"))
          log_msg(sprintf("  Expressed TEs: %d in DoGs, %d in controls",
                          te_expr_stats$dog_n_expressed, te_expr_stats$ctrl_n_expressed))

          # Plot
          expr_plot_dt <- data.table(
            count = c(dog_expr_counts, ctrl_expr_counts),
            region = c(rep("DoG", length(dog_expr_counts)),
                       rep("Control", length(ctrl_expr_counts)))
          )
          expr_plot_dt$region <- factor(expr_plot_dt$region, levels = c("DoG", "Control"))

          p3 <- ggplot(expr_plot_dt, aes(x = region, y = log2(count + 1), fill = region)) +
            geom_violin(alpha = 0.7, draw_quantiles = 0.5) +
            geom_boxplot(width = 0.15, outlier.size = 0.3) +
            scale_fill_manual(values = c("DoG" = "#E64B35", "Control" = "#4DBBD5")) +
            labs(x = NULL, y = "log2(Telescope Count + 1)",
                 title = "TE Expression (HERV/L1) in DoG vs Control Regions") +
            theme_classic(base_size = 14) +
            theme(legend.position = "none",
                  plot.title = element_text(face = "bold", size = 14))

          ggsave(file.path(opt$output_dir, paste0("te_expression.", opt$plot_format)),
                 p3, width = 6, height = opt$plot_height, dpi = 300)
          log_msg("  Saved te_expression.", opt$plot_format)
        }
      } else {
        log_msg("  No --te_gtf_locus provided, skipping spatial TE expression overlap")
        log_msg("  (Telescope counts loaded but cannot map to genomic coordinates)")
      }
    }
  } else {
    log_msg("  No telescope count files found")
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# STEP 8 (OPTIONAL): CALLER-STRATIFIED ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════
if (!is.null(opt$venn) && file.exists(opt$venn)) {
  log_msg("Running caller-stratified analysis...")
  venn <- fread(opt$venn)
  log_msg("  ", nrow(venn), " genes in venn data")

  # Classify genes by detection pattern
  # Handle both logical TRUE/FALSE and string "True"/"False" from TSV
  as_logical <- function(x) if (is.logical(x)) x else x == "True"
  # Auto-detect short-read caller column (in_segmented or in_bayesian_cp)
  sr_col <- intersect(c("in_segmented", "in_bayesian_cp"), names(venn))[1]
  log_msg("  Using short-read caller column: ", sr_col)
  venn[, `:=`(
    truth = as_logical(in_truth),
    seg   = as_logical(get(sr_col)),
    art   = as_logical(in_artdeco)
  )]
  venn[, group := ifelse(
    truth & !seg & !art, "LR-only",
    ifelse(truth & (seg | art), "Shared",
    ifelse(!truth & (seg | art), "SR-only",
    "None")))]

  log_msg("  Groups: ", paste(venn[, .N, by = group][, paste(group, N, sep = "=")],
                               collapse = ", "))

  # For genes with DoGs, get their TE density from the already-computed results
  # Map gene_id to dog_te results
  # Strip version suffixes for matching (venn uses ENSG00000000003, dogs use ENSG00000000003.10)
  strip_version <- function(x) sub("\\.\\d+$", "", x)
  dog_te$gene_id <- dogs_only$gene_id
  dog_te$gene_id_stripped <- strip_version(dog_te$gene_id)
  venn$gene_id_stripped <- strip_version(venn$gene_id)

  stratified <- merge(dog_te, venn[, .(gene_id_stripped, group)],
                      by = "gene_id_stripped", all.x = TRUE)
  stratified[is.na(group), group := "Unknown"]

  # Add controls
  ctrl_strat <- copy(ctrl_te)
  ctrl_strat$group <- "Control"
  ctrl_strat$gene_id <- NA_character_

  strat_all <- rbind(stratified, ctrl_strat, fill = TRUE)

  fwrite(strat_all, file.path(opt$output_dir, "te_enrichment_stratified.csv"))

  # Plot per family
  strat_plot_data <- list()
  for (i in seq_along(families)) {
    col <- density_cols[i]
    strat_plot_data[[i]] <- data.table(
      te_family = families[i],
      te_per_kb = strat_all[[col]],
      group = strat_all$group
    )
  }
  strat_plot_dt <- rbindlist(strat_plot_data)
  strat_plot_dt$te_family <- factor(strat_plot_dt$te_family, levels = families)
  strat_plot_dt$group <- factor(strat_plot_dt$group,
                                levels = c("LR-only", "Shared", "SR-only", "Control"))
  strat_plot_dt <- strat_plot_dt[!is.na(group)]

  p4 <- ggplot(strat_plot_dt, aes(x = te_family, y = te_per_kb, fill = group)) +
    geom_boxplot(position = position_dodge(0.8), width = 0.7,
                 outlier.size = 0.3, alpha = 0.8) +
    scale_fill_manual(values = c(
      "LR-only" = "#E64B35",
      "Shared"  = "#F39B7F",
      "SR-only" = "#91D1C2",
      "Control" = "#4DBBD5"
    ), name = "Detection Group") +
    labs(x = "TE Family", y = "TE Density (elements per kb)",
         title = "TE Density by Caller Agreement") +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "top",
      axis.text.x = element_text(size = 12),
      plot.title = element_text(face = "bold", size = 14)
    )

  ggsave(file.path(opt$output_dir, paste0("te_enrichment_stratified.", opt$plot_format)),
         p4, width = 12, height = opt$plot_height, dpi = 300)
  log_msg("  Saved te_enrichment_stratified.", opt$plot_format)
}

# ══════════════════════════════════════════════════════════════════════════════
# DONE
# ══════════════════════════════════════════════════════════════════════════════
log_msg("TE enrichment analysis complete")
log_msg("Output: ", opt$output_dir)
