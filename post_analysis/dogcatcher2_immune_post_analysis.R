#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER IMMUNE POST-ANALYSIS
#
# Checks whether DOG-associated genes show immune pathway activation
# by cross-referencing DESeq2 results with immune gene panels.
#
# Run after dogcatcher_deseq2.R.
#
# Usage:
#   Rscript dogcatcher_immune_post_analysis.R \
#     --input_dir /path/to/deseq2/output
#
#   # With custom gene panel (e.g. mouse)
#   Rscript dogcatcher_immune_post_analysis.R \
#     --input_dir /path/to/deseq2/output \
#     --gene_panel gene_panels_mouse.tsv
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(optparse)
})

# ══════════════════════════════════════════════════════════════════════════════
# COMMAND LINE ARGUMENTS
# ══════════════════════════════════════════════════════════════════════════════

option_list <- list(
  make_option(c("-i", "--input_dir"), type = "character", default = ".",
              help = "Directory containing DESeq2 output (from dogcatcher_deseq2.R)"),
  make_option(c("--gene_panel"), type = "character", default = NULL,
              help = "Custom gene panel TSV file. Default: uses built-in human panels."),
  make_option(c("--padj"), type = "numeric", default = 0.05,
              help = "Adjusted p-value threshold [default: 0.05]"),
  make_option(c("--format"), type = "character", default = "pdf",
              help = "Plot format: pdf or png [default: pdf]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ══════════════════════════════════════════════════════════════════════════════
# BUILT-IN HUMAN IMMUNE GENE PANELS
# ══════════════════════════════════════════════════════════════════════════════

build_default_panels <- function() {
  #' Built-in human gene panels for dsRNA immune activation pathways
  #' Swap this out with --gene_panel for mouse or other organisms

  panels <- rbindlist(list(

    # MDA5/RIG-I → MAVS → Type I IFN (cytoplasmic dsRNA sensing)
    # Activated when unedited dsRNA reaches the cytoplasm
    data.table(gene_symbol = c("IFIH1", "DDX58", "MAVS", "TBK1", "IRF3"),
               pathway = "mda5_sensing",
               description = c("MDA5 - cytoplasmic dsRNA sensor (long dsRNA)",
                               "RIG-I - cytoplasmic dsRNA sensor (short dsRNA, 5ppp)",
                               "Mitochondrial antiviral signaling adaptor",
                               "TANK-binding kinase 1, phosphorylates IRF3",
                               "Interferon regulatory factor 3")),

    # ISGs - Interferon Stimulated Genes (downstream effectors)
    data.table(gene_symbol = c("MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL",
                               "IFIT1", "IFIT2", "IFIT3", "IFIT5",
                               "ISG15", "RSAD2",
                               "IFI6", "IFI27", "IFI35", "IFI44", "IFI44L",
                               "IFITM1", "IFITM2", "IFITM3",
                               "CMPK2", "HERC5", "HELZ2", "EPSTI1"),
               pathway = "isg_effector",
               description = c("Myxovirus resistance protein 1",
                               "Myxovirus resistance protein 2",
                               "2-5-oligoadenylate synthetase 1",
                               "2-5-oligoadenylate synthetase 2",
                               "2-5-oligoadenylate synthetase 3",
                               "2-5-oligoadenylate synthetase like",
                               "IFN-induced with tetratricopeptide repeats 1",
                               "IFN-induced with tetratricopeptide repeats 2",
                               "IFN-induced with tetratricopeptide repeats 3",
                               "IFN-induced with tetratricopeptide repeats 5",
                               "Ubiquitin-like modifier ISG15",
                               "Viperin - radical SAM domain containing 2",
                               "IFN alpha inducible protein 6",
                               "IFN alpha inducible protein 27",
                               "IFN-induced protein 35",
                               "IFN-induced protein 44",
                               "IFN-induced protein 44 like",
                               "IFN-induced transmembrane protein 1",
                               "IFN-induced transmembrane protein 2",
                               "IFN-induced transmembrane protein 3",
                               "Cytidine/uridine monophosphate kinase 2",
                               "HECT and RLD domain containing E3 ligase 5",
                               "Helicase with zinc finger 2",
                               "Epithelial stromal interaction 1")),

    # IFN signaling (JAK-STAT)
    data.table(gene_symbol = c("IFNB1", "IFNA1", "IFNL1", "IFNL2",
                               "STAT1", "STAT2", "IRF7", "IRF9"),
               pathway = "ifn_signaling",
               description = c("Interferon beta 1 (type I IFN)",
                               "Interferon alpha 1 (type I IFN)",
                               "Interferon lambda 1 / IL-29 (type III IFN)",
                               "Interferon lambda 2 / IL-28A (type III IFN)",
                               "Signal transducer and activator of transcription 1",
                               "Signal transducer and activator of transcription 2",
                               "Interferon regulatory factor 7 (master IFN TF)",
                               "Interferon regulatory factor 9 (ISGF3 component)")),

    # ZBP1 → RIPK3 → Necroptosis (nuclear Z-RNA sensing)
    # Does NOT require dsRNA export — senses Z-form RNA in nucleus
    data.table(gene_symbol = c("ZBP1", "RIPK3", "MLKL", "RIPK1", "CASP8"),
               pathway = "zbp1_necroptosis",
               description = c("Z-DNA/Z-RNA binding protein 1 (DAI)",
                               "Receptor interacting protein kinase 3",
                               "Mixed lineage kinase domain like (necroptosis executor)",
                               "Receptor interacting protein kinase 1",
                               "Caspase 8 (necroptosis checkpoint)")),

    # PKR → eIF2a → Translational shutdown
    data.table(gene_symbol = c("EIF2AK2", "ATF4", "DDIT3", "PPP1R15A", "ATF3"),
               pathway = "pkr_translational",
               description = c("PKR - dsRNA-activated protein kinase",
                               "Activating transcription factor 4 (ISR downstream)",
                               "CHOP - DNA damage inducible transcript 3",
                               "GADD34 - eIF2a phosphatase regulatory subunit",
                               "Activating transcription factor 3")),

    # ADAR editing machinery
    data.table(gene_symbol = c("ADAR", "ADARB1", "ADARB2"),
               pathway = "adar_editing",
               description = c("ADAR1 - adenosine deaminase acting on RNA (p110 + p150)",
                               "ADAR2 - site-selective A-to-I editor",
                               "ADAR3 - catalytically inactive, competitive inhibitor")),

    # cGAS-STING (DNA sensing — R-loops from readthrough)
    data.table(gene_symbol = c("MB21D1", "TMEM173"),
               pathway = "cgas_sting",
               description = c("cGAS - cyclic GMP-AMP synthase",
                               "STING - stimulator of interferon genes")),

    # Nuclear RNA surveillance (exosome)
    # Downregulation = nuclear dsRNA escapes to cytoplasm
    data.table(gene_symbol = c("EXOSC3", "DIS3", "EXOSC10", "MTREX", "ZCCHC8"),
               pathway = "exosome_surveillance",
               description = c("Exosome component 3 (Rrp40)",
                               "Exosome catalytic subunit (Rrp44)",
                               "Exosome component 10 (Rrp6)",
                               "Mtr4 helicase (TRAMP/NEXT complex)",
                               "NEXT complex component")),

    # Antigen presentation (downstream of IFN)
    data.table(gene_symbol = c("HLA-A", "HLA-B", "HLA-C", "B2M",
                               "TAP1", "TAP2", "PSMB8", "PSMB9"),
               pathway = "antigen_presentation",
               description = c("MHC class I heavy chain A",
                               "MHC class I heavy chain B",
                               "MHC class I heavy chain C",
                               "Beta-2-microglobulin (MHC class I light chain)",
                               "Transporter associated with antigen processing 1",
                               "Transporter associated with antigen processing 2",
                               "Immunoproteasome subunit beta type 8",
                               "Immunoproteasome subunit beta type 9"))
  ))

  return(panels)
}

# ══════════════════════════════════════════════════════════════════════════════
# LOAD GENE PANELS
# ══════════════════════════════════════════════════════════════════════════════

load_gene_panels <- function(panel_file = NULL) {
  if (!is.null(panel_file) && file.exists(panel_file)) {
    cat("  Loading custom gene panel:", panel_file, "\n")
    panels <- fread(panel_file, comment.char = "#")
    if (!all(c("gene_symbol", "pathway") %in% names(panels))) {
      stop("Gene panel must have columns: gene_symbol, pathway (and optionally description)")
    }
    if (!"description" %in% names(panels)) {
      panels[, description := ""]
    }
  } else {
    cat("  Using built-in human immune gene panels\n")
    panels <- build_default_panels()
  }

  pathways <- unique(panels$pathway)
  cat("  Loaded", nrow(panels), "genes across", length(pathways), "pathways:\n")
  for (pw in pathways) {
    n <- sum(panels$pathway == pw)
    cat("    ", pw, ":", n, "genes\n")
  }

  return(panels)
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════

cat("════════════════════════════════════════════════════════════════════════════\n")
cat("DOGCATCHER IMMUNE POST-ANALYSIS\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
cat("Input:      ", opt$input_dir, "\n")
cat("Gene panel: ", if (is.null(opt$gene_panel)) "built-in (human)" else opt$gene_panel, "\n")
cat("padj:       ", opt$padj, "\n")
cat("Format:     ", opt$format, "\n")
cat("────────────────────────────────────────────────────────────────────────────\n\n")

# ── Load gene panels ──
cat("[1/4] Loading gene panels...\n")
panels <- load_gene_panels(opt$gene_panel)

# ── Find gene-level DESeq2 results ──
cat("\n[2/4] Loading gene-level DESeq2 results...\n")

# Look for gene results in the genes/ subdirectory (from dogcatcher_deseq2.R)
gene_deseq_files <- list.files(opt$input_dir, pattern = "_vs_CONTRL_genes\\.csv$",
                               recursive = TRUE, full.names = TRUE)
# Filter to only files in {CellType}/genes/ directories
gene_deseq_files <- gene_deseq_files[grepl("/genes/", gene_deseq_files)]

# Also check for gene CSVs in genes/csv/ (BED export output)
if (length(gene_deseq_files) == 0) {
  gene_deseq_files <- list.files(file.path(opt$input_dir, "genes", "csv"),
                                 pattern = "_vs_CONTRL_all\\.csv$",
                                 recursive = TRUE, full.names = TRUE)
}

cat("  Found", length(gene_deseq_files), "gene-level DESeq2 files\n")

if (length(gene_deseq_files) == 0) {
  stop("No gene-level DESeq2 results found in: ", opt$input_dir,
       "\nMake sure dogcatcher_deseq2.R was run (it outputs genes/ subdirectories).")
}

# ══════════════════════════════════════════════════════════════════════════════
# 3. IMMUNE PATHWAY ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

cat("\n[3/4] Immune pathway analysis...\n")

immune_dir <- file.path(opt$input_dir, "immune")
dir.create(immune_dir, recursive = TRUE, showWarnings = FALSE)

plots_dir <- file.path(immune_dir, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(plot, name, w, h) {
  fname <- paste0(name, ".", opt$format)
  ggsave(file.path(plots_dir, fname), plot, width = w, height = h)
  cat("    Saved:", fname, "\n")
}

all_pathway_results <- list()

for (f in gene_deseq_files) {
  df <- fread(f)
  path_parts <- strsplit(f, "/")[[1]]

  # Extract cell type: file is at {CellType}/genes/{COND}_vs_CONTRL_genes.csv
  genes_idx <- which(path_parts == "genes")
  if (length(genes_idx) > 0) {
    cell_type <- path_parts[genes_idx[length(genes_idx)] - 1]
  } else {
    cell_type <- path_parts[length(path_parts) - 1]
  }
  condition <- gsub("_vs_CONTRL_genes\\.csv$|_vs_CONTRL_all\\.csv$", "", basename(f))

  # Match panel genes to gene results by gene_id (ENSEMBL or symbol)
  matched <- merge(panels, df, by.x = "gene_symbol", by.y = "gene_id", all.x = TRUE)

  # If no matches (gene_id is ENSEMBL), try gene_name column if it exists
  if (sum(!is.na(matched$log2FoldChange)) == 0 && "gene_name" %in% names(df)) {
    matched <- merge(panels, df, by.x = "gene_symbol", by.y = "gene_name", all.x = TRUE)
  }

  # Score each pathway
  pathways <- unique(panels$pathway)

  for (pw in pathways) {
    pw_genes <- matched[pathway == pw]
    detected <- pw_genes[!is.na(log2FoldChange)]
    sig_up <- detected[!is.na(padj) & padj < opt$padj & log2FoldChange > 0]
    sig_down <- detected[!is.na(padj) & padj < opt$padj & log2FoldChange < 0]

    all_pathway_results[[length(all_pathway_results) + 1]] <- data.table(
      cell_type = cell_type,
      condition = condition,
      pathway = pw,
      n_panel_genes = nrow(pw_genes),
      n_detected = nrow(detected),
      n_sig_up = nrow(sig_up),
      n_sig_down = nrow(sig_down),
      mean_lfc = if (nrow(detected) > 0) mean(detected$log2FoldChange, na.rm = TRUE) else NA_real_,
      genes_up = paste(sig_up$gene_symbol, collapse = ", "),
      genes_down = paste(sig_down$gene_symbol, collapse = ", ")
    )
  }

  # Per cell type + condition: save matched gene table
  ct_immune_dir <- file.path(immune_dir, cell_type)
  dir.create(ct_immune_dir, recursive = TRUE, showWarnings = FALSE)

  out_cols <- c("gene_symbol", "pathway", "description", "log2FoldChange", "padj", "baseMean")
  out_cols <- out_cols[out_cols %in% names(matched)]
  fwrite(matched[, ..out_cols], file.path(ct_immune_dir, paste0(condition, "_immune_genes.csv")))
}

# Combine pathway results
pathway_summary <- rbindlist(all_pathway_results)

if (nrow(pathway_summary) == 0) {
  cat("\n  No immune panel genes matched in gene-level DESeq2 results.\n")
  cat("  Check that gene_id column uses gene symbols (e.g. MX1, IFIT1)\n")
  cat("  or that a gene_name column exists in the gene CSVs.\n")
} else {

  # Save summary table
  fwrite(pathway_summary, file.path(immune_dir, "pathway_summary.csv"))
  cat("  Saved: pathway_summary.csv\n")

  # ── Print pathway activation summary ──
  cat("\n  ── Pathway Activation Summary ──\n")

  for (ct in unique(pathway_summary$cell_type)) {
    cat("\n  ", ct, ":\n")
    ct_data <- pathway_summary[cell_type == ct]

    for (cond in unique(ct_data$condition)) {
      cat("    ", cond, " vs CONTRL:\n")
      cond_data <- ct_data[condition == cond]

      for (i in seq_len(nrow(cond_data))) {
        row <- cond_data[i]
        # Flag active pathways
        flag <- ""
        if (row$n_sig_up >= 2) flag <- " ← ACTIVATED"
        if (row$n_sig_down >= 2 && row$pathway == "exosome_surveillance") flag <- " ← DOWNREGULATED (dsRNA escape risk)"

        cat(sprintf("      %-25s %d/%d detected | %d up, %d down | mean lfc: %+.2f%s\n",
                    row$pathway, row$n_detected, row$n_panel_genes,
                    row$n_sig_up, row$n_sig_down,
                    ifelse(is.na(row$mean_lfc), 0, row$mean_lfc),
                    flag))

        if (nchar(row$genes_up) > 0) {
          cat("        up:", row$genes_up, "\n")
        }
        if (nchar(row$genes_down) > 0) {
          cat("        down:", row$genes_down, "\n")
        }
      }
    }
  }

  # ══════════════════════════════════════════════════════════════════════════
  # 4. PLOTS
  # ══════════════════════════════════════════════════════════════════════════

  cat("\n[4/4] Generating immune plots...\n")

  # ── Pathway activation heatmap ──
  pathway_summary[, activation_score := n_sig_up - n_sig_down]

  # Pathway display order (biological flow)
  pathway_order <- c("mda5_sensing", "isg_effector", "ifn_signaling",
                     "zbp1_necroptosis", "pkr_translational",
                     "adar_editing", "cgas_sting",
                     "exosome_surveillance", "antigen_presentation")
  pathway_summary[, pathway := factor(pathway, levels = rev(pathway_order))]

  pathway_summary[, label := paste0(cell_type, " | ", condition)]

  p1 <- ggplot(pathway_summary, aes(x = label, y = pathway, fill = mean_lfc)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = paste0(n_sig_up, "/", n_sig_down)),
              size = 3, color = "black") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, name = "Mean LFC",
                         na.value = "grey90") +
    labs(title = "Immune Pathway Activation",
         subtitle = paste0("Numbers: sig up / sig down (padj < ", opt$padj, ")"),
         x = "", y = "") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank())

  save_plot(p1, "immune_pathway_heatmap",
            max(6, length(unique(pathway_summary$label)) * 1.2),
            max(5, length(pathway_order) * 0.6))

  # ── Per-gene dot plot (all panel genes with data) ──
  all_gene_files <- list.files(immune_dir, pattern = "_immune_genes\\.csv$",
                               recursive = TRUE, full.names = TRUE)

  if (length(all_gene_files) > 0) {
    all_genes <- rbindlist(lapply(all_gene_files, function(f) {
      dt <- fread(f)
      path_parts <- strsplit(f, "/")[[1]]
      dt$cell_type <- path_parts[length(path_parts) - 1]
      dt$condition <- gsub("_immune_genes\\.csv$", "", basename(f))
      dt
    }), fill = TRUE)

    # Filter to genes with actual data
    plot_genes <- all_genes[!is.na(log2FoldChange) & !is.na(padj)]

    if (nrow(plot_genes) > 0) {
      plot_genes[, significant := padj < opt$padj]
      plot_genes[, pathway := factor(pathway, levels = pathway_order)]
      plot_genes[, label := paste0(cell_type, " | ", condition)]

      p2 <- ggplot(plot_genes, aes(x = log2FoldChange, y = gene_symbol)) +
        geom_point(aes(size = -log10(pmax(padj, 1e-50)),
                       color = significant,
                       shape = pathway)) +
        geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey50") +
        scale_color_manual(values = c("TRUE" = "#B2182B", "FALSE" = "grey60"),
                           name = paste0("padj < ", opt$padj)) +
        scale_size_continuous(name = "-log10(padj)", range = c(1, 5)) +
        facet_wrap(~ label, scales = "free_x") +
        labs(title = "Immune Panel Gene Expression",
             x = "log2 Fold Change vs CONTRL", y = "") +
        theme_minimal(base_size = 10) +
        theme(axis.text.y = element_text(size = 7),
              strip.text = element_text(face = "bold"),
              legend.position = "bottom")

      save_plot(p2, "immune_gene_dotplot",
                max(8, length(unique(plot_genes$label)) * 4),
                max(8, length(unique(plot_genes$gene_symbol)) * 0.25))
    }
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# DONE
# ══════════════════════════════════════════════════════════════════════════════

cat("\n════════════════════════════════════════════════════════════════════════════\n")
cat("IMMUNE POST-ANALYSIS COMPLETE\n")
cat("════════════════════════════════════════════════════════════════════════════\n")
cat("\nOutput:\n")
cat("  ", opt$input_dir, "/immune/\n")
cat("  ├── pathway_summary.csv              (per pathway activation scores)\n")
cat("  ├── {CellType}/\n")
cat("  │   └── {COND}_immune_genes.csv      (per gene LFC + padj)\n")
cat("  └── plots/\n")
cat("      ├── immune_pathway_heatmap.", opt$format, "\n", sep = "")
cat("      └── immune_gene_dotplot.", opt$format, "\n", sep = "")
cat("\nPathways:\n")
cat("  mda5_sensing         Cytoplasmic dsRNA sensing (MDA5/RIG-I → MAVS → IFN)\n")
cat("  isg_effector         Interferon stimulated genes (MX1, OAS1, IFIT1, ISG15...)\n")
cat("  ifn_signaling        IFN production + JAK-STAT (STAT1, IRF7, IFNB1)\n")
cat("  zbp1_necroptosis     Nuclear Z-RNA sensing (ZBP1 → RIPK3 → MLKL)\n")
cat("  pkr_translational    Translation shutdown (PKR → eIF2a → ATF4)\n")
cat("  adar_editing         ADAR editing machinery (ADAR1, ADAR2, ADAR3)\n")
cat("  cgas_sting           DNA sensing / R-loops (cGAS → STING)\n")
cat("  exosome_surveillance Nuclear RNA surveillance (exosome components)\n")
cat("  antigen_presentation MHC-I / immunoproteasome (HLA-A/B/C, TAP1/2)\n")
cat("\nDone!\n")
