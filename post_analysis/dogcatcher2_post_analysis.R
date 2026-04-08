#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER POST-ANALYSIS
#
# Run after dogcatcher_deseq2.R. Filters significant hits from full BED files,
# generates sig CSVs, sig BEDs, and summary plots. Can be re-run with
# different thresholds without re-running DESeq2.
#
# Usage:
#   Rscript dogcatcher_post_analysis.R --input_dir /path/to/deseq2/family
#   Rscript dogcatcher_post_analysis.R --input_dir ./deseq2_family --padj 0.1
#   Rscript dogcatcher_post_analysis.R --input_dir ./deseq2_family --top_n 50 --format png
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(ggplot2)
  library(optparse)
})

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════

option_list <- list(
  make_option(c("-i", "--input_dir"), type = "character",
              default = ".",
              help = "Directory containing DESeq2 output [default: .]"),
  make_option(c("--padj"), type = "numeric", default = 0.05,
              help = "Adjusted p-value threshold [default: 0.05]"),
  make_option(c("--top_n"), type = "integer", default = 30,
              help = "Number of top hits for dot plot [default: 30]"),
  make_option(c("--format"), type = "character", default = "pdf",
              help = "Plot format: pdf or png [default: pdf]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ══════════════════════════════════════════════════════════════════════════════
# SETUP
# ══════════════════════════════════════════════════════════════════════════════

cat("════════════════════════════════════════════════════════════════════════════\n")
cat("DOGCATCHER POST-ANALYSIS\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
cat("Input:    ", opt$input_dir, "\n")
cat("padj:     ", opt$padj, "\n")
cat("Top N:    ", opt$top_n, "\n")
cat("Format:   ", opt$format, "\n")
cat("────────────────────────────────────────────────────────────────────────────\n\n")

TYPE_COLORS <- c(DOG = "#0000FF", POG = "#00C800", ADOG = "#FFA500", APOG = "#800080")

# Find DESeq2 result CSVs (exclude significant/ and plots/ subdirs)
deseq_files <- list.files(opt$input_dir, pattern = "_vs_CONTRL\\.csv$",
                          recursive = TRUE, full.names = TRUE)
deseq_files <- deseq_files[!grepl("/(significant|plots|beds)/", deseq_files)]

if (length(deseq_files) == 0) {
  stop("No DESeq2 result files (*_vs_CONTRL.csv) found in: ", opt$input_dir)
}

cat("Found", length(deseq_files), "DESeq2 result files\n")

# Find BED files from deseq2 step
bed_files <- list.files(file.path(opt$input_dir, "beds"), pattern = "_all\\.bed$",
                        recursive = TRUE, full.names = TRUE)
has_beds <- length(bed_files) > 0
cat("Found", length(bed_files), "BED files\n\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1. EXTRACT SIGNIFICANT HITS + FILTER BED FILES
# ══════════════════════════════════════════════════════════════════════════════

cat("[1/4] Extracting significant hits...\n")

sig_dir <- file.path(opt$input_dir, "significant")
dir.create(sig_dir, recursive = TRUE, showWarnings = FALSE)

total_sig <- 0

for (f in deseq_files) {
  df <- read.csv(f)
  path_parts <- strsplit(f, "/")[[1]]
  cell_type <- path_parts[length(path_parts) - 1]
  condition <- gsub("_vs_CONTRL.csv$", "", basename(f))

  sig <- df[!is.na(df$padj) & df$padj < opt$padj, ]
  if (nrow(sig) == 0) next

  ct_sig_dir <- file.path(sig_dir, cell_type)
  dir.create(ct_sig_dir, recursive = TRUE, showWarnings = FALSE)

  # Save significant CSV
  sig <- sig[order(sig$padj), ]
  write.csv(sig, file.path(ct_sig_dir, paste0(condition, "_vs_CONTRL_sig.csv")),
            row.names = FALSE)

  # Filter matching BED file for significant gene_ids
  if (has_beds) {
    bed_source <- file.path(opt$input_dir, "beds", cell_type,
                            paste0(condition, "_vs_CONTRL_all.bed"))
    if (file.exists(bed_source)) {
      bed_lines <- readLines(bed_source)
      # First line is track header
      header <- bed_lines[1]
      bed_data <- bed_lines[-1]

      # Filter: BED name field (col 4) starts with gene_id|
      sig_ids <- sig$gene_id
      keep <- sapply(bed_data, function(line) {
        name_field <- strsplit(line, "\t")[[1]][4]
        gene_id <- sub("\\|.*", "", name_field)
        gene_id %in% sig_ids
      })

      if (sum(keep) > 0) {
        sig_bed_file <- file.path(ct_sig_dir, paste0(condition, "_vs_CONTRL_sig.bed"))
        sig_header <- sub('_vs_CONTRL"', '_vs_CONTRL_sig"', header)
        writeLines(c(sig_header, bed_data[keep]), sig_bed_file)
        cat("    ", cell_type, "/", condition, ": ", nrow(sig), " sig → CSV + BED\n", sep = "")
      } else {
        cat("    ", cell_type, "/", condition, ": ", nrow(sig), " sig → CSV\n", sep = "")
      }
    } else {
      cat("    ", cell_type, "/", condition, ": ", nrow(sig), " sig → CSV\n", sep = "")
    }
  } else {
    cat("    ", cell_type, "/", condition, ": ", nrow(sig), " sig → CSV\n", sep = "")
  }
  total_sig <- total_sig + nrow(sig)
}

cat("  Total significant:", total_sig, "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 2. SUMMARY HEATMAP
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[2/4] Summary heatmap...\n")

plots_dir <- file.path(opt$input_dir, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot, name, w, h) {
  fname <- paste0(name, ".", opt$format)
  ggsave(file.path(plots_dir, fname), plot, width = w, height = h)
  cat("    ", fname, "\n")
}

summary_df <- do.call(rbind, lapply(deseq_files, function(f) {
  df <- read.csv(f)
  path_parts <- strsplit(f, "/")[[1]]
  cell_type <- path_parts[length(path_parts) - 1]
  condition <- gsub("_vs_CONTRL.csv$", "", basename(f))
  n_sig <- sum(!is.na(df$padj) & df$padj < opt$padj)
  n_up <- sum(!is.na(df$padj) & df$padj < opt$padj & df$log2FoldChange > 0)
  n_down <- sum(!is.na(df$padj) & df$padj < opt$padj & df$log2FoldChange < 0)
  data.frame(cell_type = cell_type, condition = condition,
             n_sig = n_sig, n_up = n_up, n_down = n_down,
             stringsAsFactors = FALSE)
}))

p1 <- ggplot(summary_df, aes(x = condition, y = cell_type, fill = n_sig)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(n_sig > 0, n_sig, "")), size = 4) +
  scale_fill_gradient(low = "white", high = "#B2182B", name = "Sig. hits") +
  labs(title = paste0("Significant DoGs/PoGs (padj < ", opt$padj, ")"),
       subtitle = "vs CONTRL", x = "Condition", y = "Cell Type") +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())

save_plot(p1, "summary_heatmap", 8, 5)

# ══════════════════════════════════════════════════════════════════════════════
# 3. MA PLOTS (DESeq2-style: baseMean vs log2FC, one per cell type)
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[3/4] MA plots...\n")

for (ct in unique(summary_df$cell_type)) {
  ct_files <- deseq_files[grepl(paste0("/", ct, "/"), deseq_files)]
  if (length(ct_files) == 0) next

  ct_res <- do.call(rbind, lapply(ct_files, function(f) {
    df <- read.csv(f)
    df$condition <- gsub("_vs_CONTRL.csv$", "", basename(f))
    if (!"type" %in% names(df)) df$type <- sub("_.*", "", df$gene_id)
    df
  }))

  ct_res <- ct_res[!is.na(ct_res$padj) & !is.na(ct_res$baseMean), ]
  if (nrow(ct_res) == 0) next

  ct_res$significant <- ct_res$padj < opt$padj

  p2 <- ggplot(ct_res, aes(x = baseMean, y = log2FoldChange)) +
    geom_point(data = ct_res[!ct_res$significant, ],
               color = "grey50", alpha = 0.3, size = 0.6) +
    geom_point(data = ct_res[ct_res$significant, ],
               aes(color = type), alpha = 0.8, size = 1.5) +
    scale_x_log10() +
    scale_color_manual(values = TYPE_COLORS, name = "Type") +
    geom_hline(yintercept = 0, color = "dodgerblue", linewidth = 0.5) +
    facet_wrap(~ condition, ncol = 3) +
    labs(title = paste0(ct, " - MA Plot"),
         x = "Mean of Normalized Counts", y = "log2 Fold Change") +
    theme_minimal(base_size = 11) +
    theme(strip.text = element_text(face = "bold"),
          axis.title = element_text(size = 10))

  save_plot(p2, paste0("ma_", ct), 10,
            max(4, ceiling(length(ct_files) / 3) * 4))
}

# ══════════════════════════════════════════════════════════════════════════════
# 4. TOP HITS DOT PLOT
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[4/4] Top hits dot plot...\n")

all_sig <- do.call(rbind, lapply(deseq_files, function(f) {
  df <- read.csv(f)
  path_parts <- strsplit(f, "/")[[1]]
  df$cell_type <- path_parts[length(path_parts) - 1]
  df$condition <- gsub("_vs_CONTRL.csv$", "", basename(f))
  if (!"type" %in% names(df)) df$type <- sub("_.*", "", df$gene_id)
  df[!is.na(df$padj) & df$padj < opt$padj, ]
}))

if (!is.null(all_sig) && nrow(all_sig) > 0) {
  top_n <- min(opt$top_n, nrow(all_sig))
  top_hits <- all_sig[order(all_sig$padj), ][1:top_n, ]
  top_hits$label <- paste0(top_hits$gene_id, " (", top_hits$cell_type, ", ", top_hits$condition, ")")
  top_hits$label <- make.unique(top_hits$label)
  top_hits$label <- factor(top_hits$label, levels = rev(top_hits$label))

  p4 <- ggplot(top_hits, aes(x = log2FoldChange, y = label)) +
    geom_point(aes(size = -log10(padj), color = type)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    scale_color_manual(values = TYPE_COLORS, name = "Type") +
    scale_size_continuous(name = "-log10(padj)", range = c(2, 6)) +
    labs(title = paste0("Top ", top_n, " Significant DoGs (padj < ", opt$padj, ")"),
         x = "log2 Fold Change", y = "") +
    theme_minimal(base_size = 11) +
    theme(axis.text.y = element_text(size = 8))

  save_plot(p4, "top_hits_dotplot", 9, max(5, top_n * 0.25))
} else {
  cat("    (no significant hits at padj <", opt$padj, ")\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# DONE
# ══════════════════════════════════════════════════════════════════════════════

cat("\n════════════════════════════════════════════════════════════════════════════\n")
cat("POST-ANALYSIS COMPLETE\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
cat("\nOutput:\n")
cat("  ", opt$input_dir, "/\n")
cat("  ├── significant/\n")
cat("  │   └── {CellType}/\n")
cat("  │       ├── {COND}_vs_CONTRL_sig.csv\n")
if (has_beds) {
cat("  │       └── {COND}_vs_CONTRL_sig.bed\n")
}
cat("  └── plots/\n")
cat("      ├── summary_heatmap.", opt$format, "\n", sep = "")
cat("      ├── ma_{CellType}.", opt$format, "\n", sep = "")
cat("      └── top_hits_dotplot.", opt$format, "\n", sep = "")
cat("\nDone!\n")
