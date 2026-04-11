# =============================================================================
# pipeline.R
# Spatial Gene Knockout Simulator — Master Orchestration Script
# =============================================================================
#
# OVERVIEW
# --------
# This script simulates what happens to a spatially-resolved transcriptome
# when a single "hub" gene is genetically knocked out.  It works entirely
# from a Seurat object (real or synthetic) and produces:
#
#   1. A wild-type (WT) Seurat spatial object.
#   2. Three KO Seurat objects:
#        • ko_direct   — gene zeroed out, no secondary effects
#        • ko_grn      — GRN propagation of the KO through direct and
#                        second-order regulatory targets
#        • ko_spatial  — GRN model + spatial diffusion across neighbouring
#                        spots (mimics paracrine loss-of-signal)
#   3. Statistical analyses:
#        • Differential expression (paired Wilcoxon, all genes)
#        • Global Moran's I before/after KO (spatial autocorrelation)
#        • LISA quadrant maps (local spatial clustering)
#        • Spatially Variable Gene (SVG) detection (permutation Moran's I)
#   4. Figures saved to output/:
#        01_tissue_map.pdf
#        02_ko_spatial_hub.pdf
#        03_ko_delta_map.pdf
#        04_volcano.pdf
#        05_ma_plot.pdf
#        06_morans_comparison.pdf
#        07_morans_scatter_wt.pdf
#        08_morans_scatter_ko.pdf
#        09_lisa_wt.pdf
#        10_lisa_ko.pdf
#        11_grn_network.pdf
#        12_umap_comparison.pdf
#        13_expression_heatmap.pdf
#        14_region_heatmap.pdf
#        15_dotplot.pdf
#        16_summary_panel.pdf
#        17_spatial_change_panel.pdf
#
# QUICK START
# -----------
#   # 1. Install packages (once):
#   source("R/00_setup.R")
#
#   # 2. Run the full pipeline:
#   source("pipeline.R")
#
#   # 3. To use your own Seurat object:
#   #    Set USE_REAL_DATA = TRUE and point YOUR_SEURAT_RDS to the file.
#   #    The object must have x_coord and y_coord in meta.data.
#
# PARAMETERS (edit below)
# -----------------------
USE_REAL_DATA    <- FALSE   # TRUE → load from YOUR_SEURAT_RDS
YOUR_SEURAT_RDS  <- "data/your_seurat.rds"
KO_TARGET        <- "VEGFA" # gene to knock out
KO_MODEL         <- "spatial" # "direct" | "grn" | "spatial"
OUTPUT_DIR       <- "output"
SEED             <- 42L
N_ROWS           <- 20L     # grid rows  (ignored if USE_REAL_DATA = TRUE)
N_COLS           <- 20L     # grid cols  (ignored if USE_REAL_DATA = TRUE)
SAVE_RDS         <- TRUE    # save Seurat objects as .rds?
VERBOSE          <- TRUE
# =============================================================================

cat(rep("=", 65), "\n", sep = "")
cat("  Spatial KO Simulator\n")
cat(rep("=", 65), "\n\n", sep = "")

# ── 0. Load modules ──────────────────────────────────────────────────────────
source("R/01_simulate_data.R")
source("R/02_ko_engine.R")
source("R/03_analysis.R")
source("R/04_plots.R")

if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

save_fig <- function(p, filename, width = 10, height = 7) {
  path <- file.path(OUTPUT_DIR, filename)
  # Handle both ggplot and pheatmap objects
  if (inherits(p, "pheatmap") || inherits(p, "list")) {
    pdf(path, width = width, height = height)
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
    dev.off()
  } else {
    ggplot2::ggsave(path, plot = p,
                    width = width, height = height,
                    device = "pdf")
  }
  if (VERBOSE) message("  [saved] ", path)
  invisible(path)
}

# ── 1. Build / load the WT Seurat object ─────────────────────────────────────

if (USE_REAL_DATA) {
  # -------------------------------------------------------------------------
  # REAL DATA PATH
  # -------------------------------------------------------------------------
  # Requirements for your Seurat object:
  #   • Assay "Spatial" (or rename below)
  #   • meta.data columns: x_coord (numeric), y_coord (numeric)
  #   • Optional: meta.data column "region" for region-level summaries
  #   • Log-normalised data in the "data" layer
  # -------------------------------------------------------------------------
  message("[1/6] Loading real Seurat object from: ", YOUR_SEURAT_RDS)
  seu_wt <- readRDS(YOUR_SEURAT_RDS)

  # If the object lacks x_coord / y_coord, extract from image coordinates:
  if (!"x_coord" %in% colnames(seu_wt@meta.data)) {
    message("  x_coord / y_coord not found — extracting from Visium image ...")
    img_coords <- GetTissueCoordinates(seu_wt)
    seu_wt@meta.data$x_coord <- img_coords[rownames(seu_wt@meta.data), "imagecol"]
    seu_wt@meta.data$y_coord <- img_coords[rownames(seu_wt@meta.data), "imagerow"]
  }
  if (!"region" %in% colnames(seu_wt@meta.data)) {
    message("  'region' column not found — using seurat_clusters as region proxy")
    seu_wt@meta.data$region <- paste0("C", seu_wt@meta.data$seurat_clusters)
  }

  # Build a minimal sim_data list compatible with the rest of the pipeline
  sim_data <- list(
    seurat   = seu_wt,
    coords   = seu_wt@meta.data[, c("x_coord", "y_coord")] |>
      tibble::rownames_to_column("spot_id") |>
      dplyr::rename(x = x_coord, y = y_coord),
    grn      = NULL,   # GRN unavailable for real data → direct KO only
    metadata = list(
      ko_target   = KO_TARGET,
      net_genes   = KO_TARGET,
      gene_groups = list(ko_network = KO_TARGET)
    )
  )
  if (is.null(sim_data$grn)) KO_MODEL <- "direct"

} else {
  # -------------------------------------------------------------------------
  # SYNTHETIC DATA PATH  (default)
  # -------------------------------------------------------------------------
  message("[1/6] Generating synthetic spatial Seurat object (",
          N_ROWS, " × ", N_COLS, " grid) ...")
  sim_data <- simulate_spatial_seurat(
    n_rows    = N_ROWS,
    n_cols    = N_COLS,
    seed      = SEED,
    ko_target = KO_TARGET,
    verbose   = VERBOSE
  )
}

seu_wt <- sim_data$seurat
coords <- sim_data$coords |>
  dplyr::mutate(spot_id = rownames(sim_data$coords)) |>
  dplyr::select(spot_id, x, y) |>
  as.data.frame()
rownames(coords) <- coords$spot_id

message("  WT object: ", ncol(seu_wt), " spots × ",
        nrow(seu_wt), " genes")

if (SAVE_RDS)
  saveRDS(seu_wt, file.path(OUTPUT_DIR, "wt_seurat.rds"))

# ── 2. Run KO simulation ─────────────────────────────────────────────────────
message("\n[2/6] Running KO simulation (model = '", KO_MODEL, "') ...")

ko_results <- run_ko_simulation(sim_data, model = KO_MODEL, verbose = VERBOSE)

# Choose the "best" KO object for downstream analysis
seu_ko <- switch(KO_MODEL,
                 direct  = ko_results$ko_direct,
                 grn     = ko_results$ko_grn,
                 spatial = ko_results$ko_spatial)
diff    <- switch(KO_MODEL,
                  direct  = ko_results$diff_direct,
                  grn     = ko_results$diff_grn,
                  spatial = ko_results$diff_spatial)

if (SAVE_RDS)
  saveRDS(seu_ko, file.path(OUTPUT_DIR, "ko_seurat.rds"))

cat("\n  KO effect summary (top 10 genes by |ΔExpr|):\n")
print(head(diff$gene_effects[, c("gene","mean_wt","mean_ko","log2fc")], 10),
      row.names = FALSE)

# ── 3. Differential expression ───────────────────────────────────────────────
message("\n[3/6] Running differential expression analysis ...")

de_results <- run_de_analysis(seu_wt, seu_ko, verbose = FALSE)

n_up   <- sum(de_results$direction == "Up in KO",   na.rm = TRUE)
n_down <- sum(de_results$direction == "Down in KO", na.rm = TRUE)
message("  Significant: ", n_up, " up-regulated, ", n_down, " down-regulated")

write.csv(de_results,
          file.path(OUTPUT_DIR, "de_results.csv"),
          row.names = FALSE, quote = FALSE)

# ── 4. Spatial autocorrelation ───────────────────────────────────────────────
message("\n[4/6] Computing spatial autocorrelation (Moran's I) ...")

net_genes_avail <- intersect(sim_data$metadata$net_genes, rownames(seu_wt))
test_genes      <- union(net_genes_avail,
                         VariableFeatures(seu_wt)[1:50]) |>
  unique() |>
  intersect(rownames(seu_wt))

morans_df <- run_spatial_autocorr(
  seu_wt, seu_ko, coords, genes = test_genes, sigma = 1.5)

message("  Moran's I computed for ", nrow(morans_df), " genes")
message("  Genes with biggest ΔI:")
print(head(morans_df[, c("gene","I_wt","I_ko","delta_I")], 8),
      row.names = FALSE)

write.csv(morans_df,
          file.path(OUTPUT_DIR, "morans_results.csv"),
          row.names = FALSE, quote = FALSE)

# ── SVG detection ─────────────────────────────────────────────────────────
message("  Running SVG detection (permutation test, n_perm = 199) ...")
svg_wt <- run_svg_detection(seu_wt, coords, genes = test_genes,
                              n_perm = 199L, sigma = 1.5)
svg_ko <- run_svg_detection(seu_ko, coords, genes = test_genes,
                              n_perm = 199L, sigma = 1.5)
message("  WT SVGs: ", sum(svg_wt$is_svg),
        " | KO SVGs: ", sum(svg_ko$is_svg),
        " | lost after KO: ",
        sum(svg_wt$is_svg & !svg_ko$is_svg[match(svg_wt$gene, svg_ko$gene)]))

write.csv(svg_wt, file.path(OUTPUT_DIR, "svg_wt.csv"),
          row.names = FALSE, quote = FALSE)
write.csv(svg_ko, file.path(OUTPUT_DIR, "svg_ko.csv"),
          row.names = FALSE, quote = FALSE)

# ── 5. Impact summary ────────────────────────────────────────────────────────
message("\n[5/6] Summarising KO impact ...")
impact <- summarise_ko_impact(ko_results, de_results, sim_data$metadata)

cat("\n  Region-level expression change:\n")
print(impact$region_summary, row.names = FALSE)
cat("\n  Network tier response:\n")
print(impact$network_summary, row.names = FALSE)

# ── 6. Generate all figures ──────────────────────────────────────────────────
message("\n[6/6] Generating figures ...")

# Figure 1 — Tissue layout
message("  Fig 01: tissue map")
save_fig(plot_tissue_map(seu_wt),
         "01_tissue_map.pdf", width = 6, height = 6)

# Figure 2 — WT vs KO spatial expression of hub gene
message("  Fig 02: hub gene spatial comparison")
save_fig(plot_ko_comparison(seu_wt, seu_ko, KO_TARGET),
         "02_ko_spatial_hub.pdf", width = 12, height = 5.5)

# Figure 3 — Δ expression map (hub gene)
message("  Fig 03: delta map (hub gene)")
save_fig(plot_ko_delta_map(seu_wt, seu_ko, gene = KO_TARGET),
         "03_ko_delta_map_hub.pdf", width = 6, height = 5.5)

# Figure 3b — Δ expression map (total library)
save_fig(plot_ko_delta_map(seu_wt, seu_ko, gene = NULL),
         "03b_ko_delta_map_total.pdf", width = 6, height = 5.5)

# Figure 4 — Volcano
message("  Fig 04: volcano plot")
save_fig(plot_volcano(de_results, top_n = 20),
         "04_volcano.pdf", width = 8, height = 7)

# Figure 5 — MA plot
message("  Fig 05: MA plot")
save_fig(plot_ma(de_results, top_n = 15),
         "05_ma_plot.pdf", width = 8, height = 6)

# Figure 6 — Moran's I comparison bar chart
message("  Fig 06: Moran's I comparison")
save_fig(plot_morans_comparison(morans_df, top_n = 20),
         "06_morans_comparison.pdf", width = 8, height = 8)

# Figure 7 — Moran scatter plots (hub gene WT vs KO)
message("  Fig 07-08: Moran scatter plots")
save_fig(plot_morans_scatter(seu_wt, KO_TARGET, coords,
                              title = paste0("WT: Moran scatter — ", KO_TARGET)),
         "07_morans_scatter_wt.pdf", width = 6, height = 5)
save_fig(plot_morans_scatter(seu_ko, KO_TARGET, coords,
                              title = paste0("KO: Moran scatter — ", KO_TARGET)),
         "08_morans_scatter_ko.pdf", width = 6, height = 5)

# Figure 9-10 — LISA maps (hub gene)
message("  Fig 09-10: LISA maps")
save_fig(plot_lisa_map(seu_wt, KO_TARGET, coords,
                        title = paste0("WT LISA: ", KO_TARGET)),
         "09_lisa_wt.pdf", width = 6, height = 6)
save_fig(plot_lisa_map(seu_ko, KO_TARGET, coords,
                        title = paste0("KO LISA: ", KO_TARGET)),
         "10_lisa_ko.pdf", width = 6, height = 6)

# Figure 11 — GRN network (only for synthetic data with known GRN)
if (!is.null(sim_data$grn)) {
  message("  Fig 11: GRN network")
  save_fig(plot_grn_network(sim_data$grn, de_results, KO_TARGET),
           "11_grn_network.pdf", width = 9, height = 8)
}

# Figure 12 — UMAP comparison
message("  Fig 12: UMAP comparison")
save_fig(plot_umap_comparison(seu_wt, seu_ko, colour_by = "region"),
         "12_umap_region.pdf", width = 10, height = 5)
save_fig(plot_umap_comparison(seu_wt, seu_ko, colour_by = KO_TARGET),
         "12b_umap_hub_gene.pdf", width = 10, height = 5)

# Figure 13 — Expression heatmap (network genes)
message("  Fig 13: expression heatmap")
net_genes_plot <- intersect(sim_data$metadata$net_genes, rownames(seu_wt))
net_genes_plot <- net_genes_plot[seq_len(min(25, length(net_genes_plot)))]
if (length(net_genes_plot) >= 3) {
  pdf(file.path(OUTPUT_DIR, "13_expression_heatmap.pdf"),
      width = 11, height = 8)
  plot_expression_heatmap(seu_wt, seu_ko, genes = net_genes_plot,
                           n_spots = 20)
  dev.off()
  message("  [saved] output/13_expression_heatmap.pdf")
}

# Figure 14 — Region heatmap
message("  Fig 14: region heatmap")
save_fig(plot_region_heatmap(seu_wt, seu_ko,
                              genes = net_genes_plot),
         "14_region_heatmap.pdf", width = 10, height = 8)

# Figure 15 — Dot plot
message("  Fig 15: expression dot plot")
dp_genes <- net_genes_plot[seq_len(min(20, length(net_genes_plot)))]
save_fig(plot_expression_dotplot(seu_wt, seu_ko, genes = dp_genes),
         "15_dotplot.pdf", width = 10, height = 7)

# Figure 16 — 6-panel summary
message("  Fig 16: summary panel")
save_fig(
  plot_ko_summary_panel(seu_wt, seu_ko, de_results,
                         morans_df, KO_TARGET, coords),
  "16_summary_panel.pdf", width = 18, height = 11
)

# Figure 17 — Spatial change panel (hub + top 3 downstream)
message("  Fig 17: spatial change panel")
downstream_top3 <- de_results |>
  dplyr::filter(gene != KO_TARGET,
                gene %in% sim_data$metadata$net_genes,
                significant) |>
  dplyr::slice_max(abs(log2fc), n = 3) |>
  dplyr::pull(gene)

if (length(downstream_top3) >= 1) {
  panel_genes <- c(KO_TARGET, downstream_top3)
  save_fig(
    plot_spatial_change_panel(seu_wt, seu_ko, genes = panel_genes),
    "17_spatial_change_panel.pdf",
    width = 12, height = length(panel_genes) * 4
  )
}

# ── 7. Print final report ────────────────────────────────────────────────────

cat("\n", rep("=", 65), "\n", sep = "")
cat("  PIPELINE COMPLETE\n")
cat(rep("=", 65), "\n\n", sep = "")
cat("  KO target      :", KO_TARGET, "\n")
cat("  KO model       :", KO_MODEL, "\n")
cat("  Spots          :", ncol(seu_wt), "\n")
cat("  Genes          :", nrow(seu_wt), "\n")
cat("  DE up-regulated:", n_up, "\n")
cat("  DE down-reg    :", n_down, "\n")
cat("  SVGs lost in KO:",
    sum(svg_wt$is_svg & !svg_ko$is_svg[match(svg_wt$gene, svg_ko$gene)],
        na.rm = TRUE), "\n")
cat("\n  Output files:\n")
for (f in list.files(OUTPUT_DIR, pattern = "\\.(pdf|csv|rds)$")) {
  cat("    ", file.path(OUTPUT_DIR, f), "\n")
}
cat("\n")
