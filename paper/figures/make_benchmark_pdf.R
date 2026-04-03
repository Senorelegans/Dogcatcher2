#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER BENCHMARK REPORT — PDF
#
# Generates a multi-page PDF with all benchmark results:
#   Page 1: Summary table — all methods, all truth sets
#   Page 2: F1 bar plot by detector (bulk)
#   Page 3: F1 by data type (bulk vs scRNA vs snRNA)
#   Page 4: Boundary F1 and length ratios
#   Page 5: Per cell line breakdown
#   Page 6: Depth vs performance (scRNA/snRNA)
# ══════════════════════════════════════════════════════════════════════════════

library(data.table)
library(ggplot2)
library(gridExtra)
library(grid)

# ── Load benchmark data ──────────────────────────────────────────────────
avg <- fread("~/data/longbench_results/benchmark_averaged.tsv")
full <- fread("~/data/longbench_results/benchmark_all_per_cellline.tsv")

outfile <- "~/data/longbench_results/benchmark_report.pdf"
pdf(outfile, width = 14, height = 10)

# ══════════════════════════════════════════════════════════════════════════
# PAGE 1: Summary table
# ══════════════════════════════════════════════════════════════════════════

# Metadata for context
meta <- data.table(
  method = c("bulk_bayesian_changepoint", "bulk_segmented", "bulk_changepoint",
             "bulk_hmm", "bulk_sliding_window", "ARTDeco_bulk",
             "bayesian_cp_scRNA_pseudobulk", "bayesian_cp_snRNA_pseudobulk"),
  display_name = c("Bayesian CP (bulk)", "Segmented (bulk)", "PELT CP (bulk)",
                    "HMM (bulk)", "Sliding window (bulk)", "ARTDeco (bulk)",
                    "Bayesian CP (scRNA)", "Bayesian CP (snRNA)"),
  data_type = c("Bulk","Bulk","Bulk","Bulk","Bulk","Bulk","scRNA","snRNA"),
  avg_bam_size = c("5.0 GB","5.0 GB","5.0 GB","5.0 GB","5.0 GB","5.0 GB",
                    "578 MB","268 MB"),
  avg_cells = c("~50M reads","~50M reads","~50M reads","~50M reads","~50M reads","~50M reads",
                "454 cells","731 nuclei")
)

# Merge with PacBio results
pb <- avg[truth == "pacbio"]
pb <- merge(meta, pb, by = "method", all.x = TRUE)
pb <- pb[order(-F1)]

# Build table
tab <- pb[, .(
  Method = display_name,
  Type = data_type,
  `Depth/Cells` = avg_cells,
  `BAM Size` = avg_bam_size,
  DoGs = n_dogs,
  Recall = recall,
  Precision = precision,
  F1 = F1,
  `Boundary F1` = boundary_F1,
  `p75 ratio` = ratio_p75
)]

grid.newpage()
grid.text("Dogcatcher Benchmark Report", x = 0.5, y = 0.97, gp = gpar(fontsize = 20, fontface = "bold"))
grid.text("LongBench: H146, H1975, H526 lung cancer cell lines", x = 0.5, y = 0.94, gp = gpar(fontsize = 14))
grid.text("Truth: PacBio Kinnex long-read endpoints (polyA filtered, >=4kb, >=2 reads)", x = 0.5, y = 0.91, gp = gpar(fontsize = 12, col = "gray40"))
grid.text("Dogcatcher v3: min_exon_cov=3x, gene body exon normalization", x = 0.5, y = 0.88, gp = gpar(fontsize = 12, col = "gray40"))

tt <- tableGrob(tab, rows = NULL, theme = ttheme_default(
  core = list(fg_params = list(fontsize = 11)),
  colhead = list(fg_params = list(fontsize = 12, fontface = "bold"))
))
grid.draw(editGrob(tt, vp = viewport(x = 0.5, y = 0.45, width = 0.95, height = 0.7)))

# ══════════════════════════════════════════════════════════════════════════
# PAGE 2: F1 bar plot — all detectors (bulk)
# ══════════════════════════════════════════════════════════════════════════

bulk_pb <- avg[truth == "pacbio" & grepl("^bulk_|^ARTDeco", method)]
bulk_pb[, display := gsub("bulk_", "", method)]
bulk_pb[, display := factor(display, levels = display[order(F1)])]

p1 <- ggplot(bulk_pb, aes(x = display, y = F1, fill = display)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", F1)), vjust = -0.3, size = 4) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Detection F1 — Bulk Illumina Detectors vs PacBio Truth",
       subtitle = "Averaged across H146, H1975, H526 | polyA filtered | >=4kb DoGs",
       x = "Detector", y = "F1 Score") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1)) +
  ylim(0, max(bulk_pb$F1) * 1.15)

p2 <- ggplot(bulk_pb, aes(x = display, y = boundary_F1, fill = display)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", boundary_F1)), vjust = -0.3, size = 4) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Boundary F1 — How Accurate Are DoG Boundaries?",
       subtitle = "Weighted by proximity to 75th percentile of long-read endpoints",
       x = "Detector", y = "Boundary F1") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1)) +
  ylim(0, max(bulk_pb$boundary_F1, na.rm = TRUE) * 1.15)

grid.arrange(p1, p2, ncol = 1)

# ══════════════════════════════════════════════════════════════════════════
# PAGE 3: Bulk vs scRNA vs snRNA comparison
# ══════════════════════════════════════════════════════════════════════════

compare <- avg[truth == "pacbio" & method %in% c("bulk_bayesian_changepoint", "bulk_segmented",
                                                    "bayesian_cp_scRNA_pseudobulk",
                                                    "bayesian_cp_snRNA_pseudobulk", "ARTDeco_bulk")]
compare[, display := c("Segmented\n(bulk)", "Bayesian CP\n(bulk)",
                        "Bayesian CP\n(scRNA pseudobulk)",
                        "ARTDeco\n(bulk)",
                        "Bayesian CP\n(snRNA pseudobulk)")[match(method,
                        c("bulk_segmented", "bulk_bayesian_changepoint",
                          "bayesian_cp_scRNA_pseudobulk", "ARTDeco_bulk",
                          "bayesian_cp_snRNA_pseudobulk"))]]
compare[, display := factor(display, levels = display[order(-F1)])]

p3 <- ggplot(compare, aes(x = display, y = F1, fill = display)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("F1=%.3f\nRec=%.3f\nPrec=%.3f", F1, recall, precision)),
            vjust = -0.1, size = 3.5) +
  scale_fill_manual(values = c("Segmented\n(bulk)" = "#66c2a5",
                                "Bayesian CP\n(bulk)" = "#fc8d62",
                                "Bayesian CP\n(scRNA pseudobulk)" = "#8da0cb",
                                "ARTDeco\n(bulk)" = "#e78ac3",
                                "Bayesian CP\n(snRNA pseudobulk)" = "#a6d854")) +
  labs(title = "Dogcatcher Across Data Types vs ARTDeco",
       subtitle = "All vs PacBio Kinnex truth | scRNA=454 cells avg | snRNA=731 nuclei avg",
       x = "", y = "F1 Score") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none") +
  ylim(0, max(compare$F1) * 1.25)

print(p3)

# ══════════════════════════════════════════════════════════════════════════
# PAGE 4: Length ratio comparison — BULK DETECTORS ONLY
# ══════════════════════════════════════════════════════════════════════════

ratio_data <- avg[truth == "pacbio" & grepl("bulk_|ARTDeco", method) & !is.na(ratio_p75)]
ratio_long <- melt(ratio_data[, .(method, ratio_median, ratio_p75, ratio_max)],
                   id.vars = "method", variable.name = "comparison", value.name = "ratio")
ratio_long[, display := gsub("bulk_", "", method)]
ratio_long[, display := factor(display, levels = c("segmented","bayesian_changepoint","changepoint","hmm","ARTDeco_bulk","sliding_window"))]
ratio_long[, comparison := gsub("ratio_", "vs ", comparison)]

p4a <- ggplot(ratio_long, aes(x = display, y = ratio, fill = comparison)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
  labs(title = "DoG Length Accuracy - Bulk Detectors Only",
       subtitle = "Red dashed = perfect match (ratio=1.0) | vs median, p75, max of read endpoints",
       x = "Detector", y = "Length Ratio", fill = "Comparison") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  scale_fill_brewer(palette = "Set1") +
  coord_cartesian(ylim = c(0, 8))

# scRNA/snRNA length ratios as separate panel
ratio_sc <- avg[truth == "pacbio" & grepl("pseudobulk", method) & !is.na(ratio_p75)]
ratio_sc_long <- melt(ratio_sc[, .(method, ratio_median, ratio_p75, ratio_max)],
                       id.vars = "method", variable.name = "comparison", value.name = "ratio")
ratio_sc_long[, display := ifelse(grepl("scRNA", method), "Bayesian CP\n(scRNA pseudobulk)", "Bayesian CP\n(snRNA pseudobulk)")]
ratio_sc_long[, comparison := gsub("ratio_", "vs ", comparison)]

p4b <- ggplot(ratio_sc_long, aes(x = display, y = ratio, fill = comparison)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
  labs(title = "DoG Length Accuracy - Pseudobulk (Bayesian CP)",
       subtitle = "Same detector, different input data",
       x = "Data Type", y = "Length Ratio", fill = "Comparison") +
  theme_minimal(base_size = 14) +
  scale_fill_brewer(palette = "Set1") +
  coord_cartesian(ylim = c(0, 8))

grid.arrange(p4a, p4b, ncol = 2, widths = c(2, 1))

# ══════════════════════════════════════════════════════════════════════════
# PAGE 5: Per cell line breakdown
# ══════════════════════════════════════════════════════════════════════════

# Bulk detectors per cell line
per_cl_bulk <- full[truth == "pacbio" & method %in% c("bulk_bayesian_changepoint", "bulk_segmented", "ARTDeco_bulk")]
per_cl_bulk[, display := gsub("bulk_", "", method)]

p5a <- ggplot(per_cl_bulk, aes(x = cell_line, y = F1, fill = display)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", F1)), position = position_dodge(width = 0.7),
            vjust = -0.3, size = 3) +
  labs(title = "Bulk Detectors - F1 Per Cell Line",
       subtitle = "vs PacBio Kinnex truth | polyA filtered",
       x = "Cell Line", y = "F1 Score", fill = "Detector") +
  theme_minimal(base_size = 14) +
  scale_fill_brewer(palette = "Set2")

# Pseudobulk per cell line (all use Bayesian CP)
per_cl_sc <- full[truth == "pacbio" & method %in% c("bayesian_cp_scRNA_pseudobulk", "bayesian_cp_snRNA_pseudobulk")]
per_cl_sc[, display := ifelse(grepl("scRNA", method), "scRNA", "snRNA")]

# Add cell/nuclei counts
per_cl_sc[, label := ""]
per_cl_sc[cell_line == "H146" & display == "scRNA", label := "424 cells"]
per_cl_sc[cell_line == "H1975" & display == "scRNA", label := "704 cells"]
per_cl_sc[cell_line == "H526" & display == "scRNA", label := "234 cells"]
per_cl_sc[cell_line == "H146" & display == "snRNA", label := "297 nuclei"]
per_cl_sc[cell_line == "H1975" & display == "snRNA", label := "1689 nuclei"]
per_cl_sc[cell_line == "H526" & display == "snRNA", label := "207 nuclei"]

p5b <- ggplot(per_cl_sc, aes(x = cell_line, y = F1, fill = display)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = sprintf("%.3f\n%s", F1, label)), position = position_dodge(width = 0.7),
            vjust = -0.1, size = 3) +
  labs(title = "Pseudobulk (Bayesian CP) - F1 Per Cell Line",
       subtitle = "Same detector, different data types | cell/nuclei counts shown",
       x = "Cell Line", y = "F1 Score", fill = "Data Type") +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values = c("scRNA" = "#4daf4a", "snRNA" = "#377eb8")) +
  ylim(0, max(per_cl_sc$F1) * 1.4)

grid.arrange(p5a, p5b, ncol = 1)


# ══════════════════════════════════════════════════════════════════════════
# PAGE 6: Depth vs performance
# ══════════════════════════════════════════════════════════════════════════

depth_data <- full[truth == "pacbio" & method %in% c("bayesian_cp_scRNA_pseudobulk",
                                                       "bayesian_cp_snRNA_pseudobulk")]
depth_meta <- data.table(
  cell_line = c("H146","H1975","H526","H146","H1975","H526"),
  method = c(rep("bayesian_cp_scRNA_pseudobulk", 3), rep("bayesian_cp_snRNA_pseudobulk", 3)),
  cells = c(424, 704, 234, 297, 1689, 207),
  bam_mb = c(318, 1200, 217, 77, 662, 65),
  assay = c(rep("scRNA", 3), rep("snRNA", 3))
)
depth_data <- merge(depth_data, depth_meta, by = c("cell_line", "method"))

p6a <- ggplot(depth_data, aes(x = cells, y = F1, color = assay, label = cell_line)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 4) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed") +
  labs(title = "Pseudobulk Depth vs DoG Detection Performance",
       subtitle = "More cells = higher F1 | scRNA outperforms snRNA at same depth",
       x = "Number of Cells/Nuclei", y = "F1 Score", color = "Assay") +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("scRNA" = "#4daf4a", "snRNA" = "#377eb8"))

p6b <- ggplot(depth_data, aes(x = bam_mb, y = F1, color = assay, label = cell_line)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 4) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed") +
  labs(title = "BAM Size vs DoG Detection Performance",
       subtitle = "Proxy for total read depth after pseudobulk",
       x = "BAM Size (MB)", y = "F1 Score", color = "Assay") +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("scRNA" = "#4daf4a", "snRNA" = "#377eb8"))

grid.arrange(p6a, p6b, ncol = 2)

# ══════════════════════════════════════════════════════════════════════════
# PAGE 7: Truth comparison (PacBio vs ONT vs Consensus)
# ══════════════════════════════════════════════════════════════════════════

# Bulk detectors across truth platforms
truth_bulk <- avg[grepl("^bulk_|^ARTDeco", method)]
truth_bulk[, detector := gsub("bulk_", "", method)]
truth_bulk[, detector := factor(detector, levels = c("segmented","bayesian_changepoint","changepoint","hmm","ARTDeco_bulk","sliding_window"))]

p7a <- ggplot(truth_bulk, aes(x = detector, y = F1, fill = truth)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", F1)), position = position_dodge(width = 0.7),
            vjust = -0.3, size = 3) +
  labs(title = "Bulk Detectors - F1 Across Truth Platforms",
       subtitle = "PacBio vs ONT vs Consensus (both platforms) | all polyA filtered",
       x = "Detector", y = "F1 Score", fill = "Truth Platform") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  scale_fill_brewer(palette = "Dark2")

# Bayesian CP across data types and truth platforms
truth_datatype <- avg[method %in% c("bulk_bayesian_changepoint", "bayesian_cp_scRNA_pseudobulk", "bayesian_cp_snRNA_pseudobulk")]
truth_datatype[, data_type := ifelse(grepl("scRNA", method), "scRNA pseudobulk",
                               ifelse(grepl("snRNA", method), "snRNA pseudobulk", "Bulk Illumina"))]
truth_datatype[, data_type := factor(data_type, levels = c("Bulk Illumina", "scRNA pseudobulk", "snRNA pseudobulk"))]

p7b <- ggplot(truth_datatype, aes(x = data_type, y = F1, fill = truth)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", F1)), position = position_dodge(width = 0.7),
            vjust = -0.3, size = 3) +
  labs(title = "Bayesian CP - F1 Across Data Types and Truth Platforms",
       subtitle = "Same detector on different input data",
       x = "Data Type", y = "F1 Score", fill = "Truth Platform") +
  theme_minimal(base_size = 14) +
  scale_fill_brewer(palette = "Dark2")

grid.arrange(p7a, p7b, ncol = 1)

dev.off()
cat("Saved:", outfile, "\n")
