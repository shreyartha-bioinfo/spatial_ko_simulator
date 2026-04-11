# =============================================================================
# R/04_plots.R
# Visualisation Library for the Spatial KO Simulator
# =============================================================================
#
# PURPOSE:
#   Every plotting function needed to interpret and present the knockout
#   simulation results.  All functions return ggplot2 objects (or patchwork
#   composites) so they can be further modified or saved by the caller.
#
# PLOT CATALOGUE:
#   A. Tissue overview
#      plot_tissue_map()         — spots coloured by region
#      plot_spatial_feature()    — continuous gene expression on the grid
#      plot_ko_comparison()      — WT vs KO side-by-side for one gene
#      plot_ko_delta_map()       — spot-level Δexpression heatmap
#
#   B. Differential expression
#      plot_volcano()            — volcano plot (log2FC vs –log10 p-adj)
#      plot_ma()                 — MA plot (mean expr vs log2FC)
#      plot_expression_dotplot() — dot plot across regions × gene set
#
#   C. Spatial autocorrelation
#      plot_morans_scatter()     — Moran scatter plot (z vs W·z)
#      plot_lisa_map()           — local Moran's I quadrant map
#      plot_morans_comparison()  — WT vs KO Moran's I bar chart
#
#   D. GRN and network
#      plot_grn_network()        — directed GRN graph coloured by effect
#      plot_network_expression() — expression change on GRN nodes
#
#   E. Dimensionality reduction
#      plot_umap_comparison()    — WT vs KO UMAP coloured by gene / cluster
#
#   F. Heatmaps
#      plot_expression_heatmap() — genes × spots heatmap
#      plot_region_heatmap()     — average expression per region
#
#   G. Summary dashboards
#      plot_ko_summary_panel()   — 6-panel overview figure
#      plot_spatial_change_panel() — 4-panel spatial before/after
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(viridis)
  library(RColorBrewer)
  library(ggrepel)
  library(pheatmap)
  library(igraph)
  library(ggraph)
  library(reshape2)
})

# ── Shared theme ──────────────────────────────────────────────────────────────
theme_ko <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 1),
      plot.subtitle = element_text(colour = "grey40", size = base_size - 1),
      legend.key.size = unit(0.4, "cm"),
      axis.text     = element_text(size = base_size - 1)
    )
}

region_colours <- c(
  Region_A = "#E41A1C",
  Region_B = "#377EB8",
  Region_C = "#4DAF4A",
  Region_D = "#FF7F00"
)

# =============================================================================
# A. TISSUE / SPATIAL EXPRESSION MAPS
# =============================================================================

#' Plot the spatial layout with spots coloured by tissue region.
#'
#' @param seu    Seurat object with x_coord, y_coord, region in meta.data
#' @param point_size  size of each spot (default 2)
#' @return ggplot object
plot_tissue_map <- function(seu, point_size = 2.2) {
  df <- seu@meta.data |>
    tibble::rownames_to_column("spot_id") |>
    dplyr::select(spot_id, x = x_coord, y = y_coord, region)

  ggplot(df, aes(x, y, colour = region)) +
    geom_point(size = point_size, shape = 16, alpha = 0.85) +
    scale_colour_manual(values = region_colours, name = "Tissue\nregion") +
    coord_equal() +
    labs(title    = "Simulated tissue layout",
         subtitle = paste0(nrow(df), " spots · 4 regions"),
         x = "x (grid units)", y = "y (grid units)") +
    theme_ko()
}

#' Plot continuous gene expression across spatial coordinates.
#'
#' @param seu        Seurat object
#' @param gene       gene name
#' @param assay      assay to pull from (default "Spatial")
#' @param layer      data layer ("data" = log-normalised)
#' @param title      plot title (NULL → gene name)
#' @param point_size point size
#' @param low,high   colour scale endpoints
#' @return ggplot object
plot_spatial_feature <- function(seu, gene,
                                  assay      = "Spatial",
                                  layer      = "data",
                                  title      = NULL,
                                  point_size = 2.2,
                                  low        = "grey90",
                                  high       = "darkred") {
  expr <- FetchData(seu, vars = gene, layer = layer)[, 1]
  df   <- data.frame(
    x    = seu@meta.data$x_coord,
    y    = seu@meta.data$y_coord,
    expr = expr
  )

  ggplot(df, aes(x, y, colour = expr)) +
    geom_point(size = point_size, shape = 16, alpha = 0.9) +
    scale_colour_gradient(low = low, high = high,
                          name = "log-norm\nexpr") +
    coord_equal() +
    labs(title    = title %||% gene,
         x = "x", y = "y") +
    theme_ko()
}

#' Plot WT and KO spatial expression for one gene side by side.
#'
#' @param seu_wt,seu_ko  WT and KO Seurat objects
#' @param gene           gene name
#' @param ko_label       label for the KO condition
#' @return patchwork object (two panels)
plot_ko_comparison <- function(seu_wt, seu_ko, gene,
                                ko_label = "KO (spatial)") {
  # Shared colour scale range
  expr_wt <- FetchData(seu_wt, vars = gene, layer = "data")[, 1]
  expr_ko <- FetchData(seu_ko, vars = gene, layer = "data")[, 1]
  clim    <- range(c(expr_wt, expr_ko))

  make_panel <- function(seu, expr, label) {
    df <- data.frame(
      x    = seu@meta.data$x_coord,
      y    = seu@meta.data$y_coord,
      expr = expr
    )
    ggplot(df, aes(x, y, colour = expr)) +
      geom_point(size = 2, shape = 16, alpha = 0.9) +
      scale_colour_viridis_c(option = "magma", limits = clim,
                              name = "log-norm\nexpr") +
      coord_equal() +
      labs(title = label, x = "x", y = "y") +
      theme_ko()
  }

  p1 <- make_panel(seu_wt, expr_wt, paste0(gene, " — Wild-type"))
  p2 <- make_panel(seu_ko, expr_ko, paste0(gene, " — ", ko_label))
  p1 + p2 + plot_annotation(
    title    = paste0("Spatial expression: ", gene),
    subtitle = "Shared colour scale across both panels"
  )
}

#' Plot the spot-level expression delta (KO – WT) on the spatial grid.
#'
#' Positive values (red) = increased in KO; negative (blue) = decreased.
#'
#' @param seu_wt,seu_ko  WT and KO Seurat objects
#' @param gene           gene name (NULL → total library size change)
#' @return ggplot object
plot_ko_delta_map <- function(seu_wt, seu_ko, gene = NULL) {
  if (!is.null(gene)) {
    delta <- FetchData(seu_ko, vars = gene, layer = "data")[, 1] -
      FetchData(seu_wt, vars = gene, layer = "data")[, 1]
    ttl <- paste0("Δ expression: ", gene, "  (KO – WT)")
  } else {
    total <- function(s)
      colSums(as.matrix(GetAssayData(s, assay = "Spatial", layer = "data")))
    delta <- total(seu_ko) - total(seu_wt)
    ttl   <- "Δ total expression per spot  (KO – WT)"
  }

  absmax <- max(abs(delta), na.rm = TRUE)
  df <- data.frame(
    x     = seu_wt@meta.data$x_coord,
    y     = seu_wt@meta.data$y_coord,
    delta = delta
  )

  ggplot(df, aes(x, y, colour = delta)) +
    geom_point(size = 2.2, shape = 16, alpha = 0.9) +
    scale_colour_gradient2(
      low      = "#2166AC",
      mid      = "grey95",
      high     = "#B2182B",
      midpoint = 0,
      limits   = c(-absmax, absmax),
      name     = "Δ expr\n(KO−WT)"
    ) +
    coord_equal() +
    labs(title = ttl, x = "x", y = "y") +
    theme_ko()
}

# =============================================================================
# B. DIFFERENTIAL EXPRESSION PLOTS
# =============================================================================

#' Volcano plot of KO vs WT differential expression.
#'
#' @param de_df     output of run_de_analysis()
#' @param top_n     number of top genes to label
#' @param fc_thresh |log2FC| threshold line (default 0.5)
#' @param fdr_thresh FDR threshold line (default 0.05)
#' @return ggplot object
plot_volcano <- function(de_df, top_n = 20,
                          fc_thresh  = 0.5,
                          fdr_thresh = 0.05) {
  df <- de_df |>
    dplyr::mutate(
      neg_log10_padj = -log10(padj + 1e-300),
      label = ifelse(
        dplyr::row_number() <= top_n & significant, gene, ""
      )
    )

  dir_colours <- c("Up in KO"    = "#B2182B",
                   "Down in KO"  = "#2166AC",
                   "NS"          = "grey70")

  ggplot(df, aes(log2fc, neg_log10_padj, colour = direction)) +
    geom_point(size = 1.6, alpha = 0.7) +
    geom_hline(yintercept = -log10(fdr_thresh),
               linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    geom_vline(xintercept = c(-fc_thresh, fc_thresh),
               linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    ggrepel::geom_text_repel(
      aes(label = label), size = 3, max.overlaps = 30,
      segment.colour = "grey60", segment.size = 0.3
    ) +
    scale_colour_manual(values = dir_colours, name = NULL) +
    labs(title    = "Volcano plot: KO vs Wild-type",
         subtitle = paste0(sum(df$direction == "Up in KO"),   " up-regulated,  ",
                           sum(df$direction == "Down in KO"), " down-regulated"),
         x = expression(log[2]~"FC  (KO / WT)"),
         y = expression(-log[10]~"(adj. p-value)")) +
    theme_ko()
}

#' MA plot (mean expression vs log2FC).
#'
#' @param de_df  output of run_de_analysis()
#' @param top_n  genes to label
#' @return ggplot object
plot_ma <- function(de_df, top_n = 15) {
  df <- de_df |>
    dplyr::mutate(
      A     = (mean_wt + mean_ko) / 2,
      label = ifelse(dplyr::row_number() <= top_n & significant, gene, "")
    )

  ggplot(df, aes(A, log2fc, colour = direction)) +
    geom_point(size = 1.6, alpha = 0.7) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
    ggrepel::geom_text_repel(aes(label = label), size = 3,
                              max.overlaps = 25,
                              segment.colour = "grey60",
                              segment.size   = 0.3) +
    scale_colour_manual(
      values = c("Up in KO" = "#B2182B", "Down in KO" = "#2166AC",
                 "NS" = "grey70"),
      name = NULL
    ) +
    scale_x_continuous(labels = scales::number_format(accuracy = 0.1)) +
    labs(title = "MA plot: KO vs Wild-type",
         x = "Mean normalised expression  (A)",
         y = expression(log[2]~"FC  (KO / WT)")) +
    theme_ko()
}

#' Dot plot showing expression of network genes across regions × condition.
#'
#' @param seu_wt,seu_ko  WT and KO Seurat objects
#' @param genes          genes to show
#' @return ggplot object
plot_expression_dotplot <- function(seu_wt, seu_ko, genes) {
  get_region_avg <- function(seu, cond) {
    expr <- as.matrix(
      GetAssayData(seu, assay = "Spatial", layer = "data")[genes, , drop = FALSE])
    regions <- seu@meta.data$region
    lapply(unique(regions), function(r) {
      idx   <- which(regions == r)
      avg   <- rowMeans(expr[, idx, drop = FALSE])
      pct   <- rowMeans(expr[, idx, drop = FALSE] > 0) * 100
      data.frame(gene      = genes,
                 region    = r,
                 condition = cond,
                 avg_expr  = avg,
                 pct_expr  = pct,
                 row.names = NULL)
    }) |> dplyr::bind_rows()
  }

  df <- dplyr::bind_rows(
    get_region_avg(seu_wt, "WT"),
    get_region_avg(seu_ko, "KO")
  ) |>
    dplyr::mutate(condition = factor(condition, levels = c("WT", "KO")))

  ggplot(df, aes(region, gene, size = pct_expr, colour = avg_expr)) +
    geom_point() +
    facet_wrap(~condition) +
    scale_colour_viridis_c(option = "plasma", name = "Avg\nexpr") +
    scale_size_continuous(range = c(0.5, 6), name = "% spots\nexpr") +
    labs(title = "Network gene expression across regions",
         x = "Tissue region", y = NULL) +
    theme_ko() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          axis.text.y = element_text(size = 8))
}

# =============================================================================
# C. SPATIAL AUTOCORRELATION PLOTS
# =============================================================================

#' Moran scatter plot: standardised expression vs spatially lagged expression.
#'
#' The Moran scatter plot partitions spots into four quadrants (HH, LL, HL, LH).
#' Slope of the regression line = Moran's I.
#'
#' @param seu      Seurat object
#' @param gene     gene name
#' @param coords   spot coordinates
#' @param sigma    spatial weight bandwidth
#' @param title    plot title
#' @return ggplot object
plot_morans_scatter <- function(seu, gene, coords, sigma = 1.5,
                                 title = NULL) {
  W    <- build_spatial_weights(coords, sigma = sigma)
  expr <- FetchData(seu, vars = gene, layer = "data")[, 1]
  z    <- (expr - mean(expr)) / sd(expr)
  Wz   <- as.numeric(W %*% z)

  I_val <- round(cor(z, Wz), 3)
  quad  <- dplyr::case_when(
    z >= 0 & Wz >= 0 ~ "HH", z < 0 & Wz < 0 ~ "LL",
    z >= 0 & Wz < 0  ~ "HL", TRUE             ~ "LH"
  )
  df <- data.frame(z = z, Wz = Wz, quad = quad)

  ggplot(df, aes(z, Wz, colour = quad)) +
    geom_point(size = 1.4, alpha = 0.7) +
    geom_smooth(method = "lm", se = FALSE,
                colour = "black", linewidth = 0.7,
                aes(group = 1)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    scale_colour_manual(
      values = c(HH = "#B2182B", LL = "#2166AC",
                 HL = "#F4A582", LH = "#92C5DE"),
      name = "Quadrant"
    ) +
    annotate("text", x = Inf, y = Inf,
             label = paste0("Moran's I = ", I_val),
             hjust = 1.1, vjust = 1.5, size = 3.5, fontface = "italic") +
    labs(title    = title %||% paste0("Moran scatter: ", gene),
         x = "Standardised expression (z)",
         y = "Spatially lagged z  (W·z)") +
    theme_ko()
}

#' LISA (local Moran's I) quadrant map on the spatial grid.
#'
#' @param seu      Seurat object
#' @param gene     gene name
#' @param coords   spot coordinates
#' @param sigma    spatial weight bandwidth
#' @param title    plot title
#' @return ggplot object
plot_lisa_map <- function(seu, gene, coords, sigma = 1.5,
                           title = NULL) {
  W    <- build_spatial_weights(coords, sigma = sigma)
  expr <- FetchData(seu, vars = gene, layer = "data")[, 1]
  lisa <- local_morans_i(expr, W, spot_ids = rownames(seu@meta.data))

  df <- lisa |>
    dplyr::left_join(
      coords |> dplyr::select(spot_id, x, y),
      by = "spot_id"
    )

  quad_cols <- c(HH = "#B2182B", LL = "#2166AC",
                 HL = "#FDDBC7", LH = "#D1E5F0")

  ggplot(df, aes(x, y, colour = quadrant)) +
    geom_point(size = 2.2, shape = 16, alpha = 0.9) +
    scale_colour_manual(values = quad_cols, name = "LISA\nquadrant") +
    coord_equal() +
    labs(title    = title %||% paste0("LISA map: ", gene),
         subtitle = "HH = high cluster · LL = low cluster · HL/LH = spatial outlier",
         x = "x", y = "y") +
    theme_ko()
}

#' Bar chart comparing Moran's I between WT and KO for a gene set.
#'
#' @param morans_df  output of run_spatial_autocorr()
#' @param top_n      genes to show
#' @return ggplot object
plot_morans_comparison <- function(morans_df, top_n = 25) {
  df <- morans_df |>
    dplyr::slice_max(abs(delta_I), n = top_n) |>
    dplyr::select(gene, WT = I_wt, KO = I_ko) |>
    tidyr::pivot_longer(c(WT, KO), names_to = "condition", values_to = "I") |>
    dplyr::mutate(condition = factor(condition, levels = c("WT", "KO")),
                  gene      = factor(gene, levels = rev(
                    morans_df |>
                      dplyr::slice_max(abs(delta_I), n = top_n) |>
                      dplyr::pull(gene)
                  )))

  ggplot(df, aes(I, gene, fill = condition)) +
    geom_col(position = "dodge", width = 0.65) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = c(WT = "#4393C3", KO = "#D6604D"),
                      name = NULL) +
    labs(title    = "Global Moran's I: WT vs KO",
         subtitle = paste0("Top ", top_n, " genes by |ΔI|"),
         x = "Moran's I", y = NULL) +
    theme_ko()
}

# =============================================================================
# D. GRN / NETWORK PLOTS
# =============================================================================

#' Plot the Gene Regulatory Network with nodes sized by expression level.
#'
#' @param grn       GRN edge data.frame (from, to, type, strength, tier)
#' @param de_df     DE results (for log2FC colouring of nodes)
#' @param ko_target hub gene name
#' @return ggplot / ggraph object
plot_grn_network <- function(grn, de_df, ko_target) {
  # Build igraph object
  g <- igraph::graph_from_data_frame(
    d        = grn[, c("from", "to", "type", "strength", "tier")],
    directed = TRUE
  )

  # Node attributes: log2FC from DE
  node_names <- igraph::V(g)$name
  fc_map     <- setNames(de_df$log2fc, de_df$gene)
  igraph::V(g)$log2fc   <- fc_map[node_names]
  igraph::V(g)$is_hub   <- node_names == ko_target
  igraph::V(g)$node_size <- ifelse(node_names == ko_target, 10, 5)

  # Edge attributes
  igraph::E(g)$edge_col <- ifelse(grn$type == "activation", "#B2182B", "#2166AC")

  set.seed(99)
  ggraph::ggraph(g, layout = "fr") +
    ggraph::geom_edge_arc(
      aes(colour = type, width = abs(strength)),
      arrow = grid::arrow(length = unit(2.5, "mm"), type = "closed"),
      end_cap   = ggraph::circle(4, "mm"),
      strength  = 0.15,
      alpha     = 0.8
    ) +
    ggraph::geom_node_point(
      aes(size = node_size, fill = log2fc),
      shape = 21, colour = "grey20", stroke = 0.5
    ) +
    ggraph::geom_node_text(
      aes(label = name), size = 2.8, repel = TRUE,
      fontface = ifelse(igraph::V(g)$is_hub, "bold", "plain")
    ) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "grey95", high = "#B2182B",
      midpoint = 0, name = expression(log[2]~"FC")
    ) +
    ggraph::scale_edge_colour_manual(
      values = c(activation = "#B2182B", repression = "#2166AC"),
      name   = "Regulation"
    ) +
    ggraph::scale_edge_width(range = c(0.4, 2), guide = "none") +
    scale_size_identity() +
    labs(title    = paste0("Gene Regulatory Network: ", ko_target, " hub"),
         subtitle = "Node fill = log2FC (KO vs WT) · Edge width = |weight|") +
    theme_void(base_size = 10) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "grey40", size = 9))
}

# =============================================================================
# E. UMAP COMPARISON
# =============================================================================

#' UMAP coloured by a gene or cluster, WT and KO side by side.
#'
#' @param seu_wt,seu_ko   WT and KO Seurat objects
#' @param colour_by       gene name or "seurat_clusters" / "region"
#' @param recalc_ko_umap  re-run UMAP on KO object? (TRUE for honest comparison)
#' @return patchwork object
plot_umap_comparison <- function(seu_wt, seu_ko,
                                  colour_by        = "region",
                                  recalc_ko_umap   = FALSE) {

  # KO UMAP: use WT embedding projected onto KO (if recalc = FALSE)
  if (recalc_ko_umap) {
    seu_ko <- ScaleData(seu_ko, verbose = FALSE)
    seu_ko <- RunPCA(seu_ko,   verbose = FALSE)
    seu_ko <- RunUMAP(seu_ko, dims = 1:20, verbose = FALSE)
  } else {
    # Copy WT UMAP embedding to KO object (same cells, different expression)
    seu_ko[["umap"]] <- seu_wt[["umap"]]
  }

  get_df <- function(seu, cond) {
    umap <- Embeddings(seu, "umap")
    val  <- if (colour_by %in% colnames(seu@meta.data)) {
      seu@meta.data[[colour_by]]
    } else {
      FetchData(seu, vars = colour_by, layer = "data")[, 1]
    }
    data.frame(UMAP1 = umap[, 1], UMAP2 = umap[, 2],
               value = val, condition = cond)
  }

  df <- dplyr::bind_rows(
    get_df(seu_wt, "Wild-type"),
    get_df(seu_ko, "KO")
  ) |>
    dplyr::mutate(condition = factor(condition, c("Wild-type", "KO")))

  is_discrete <- is.character(df$value) || is.factor(df$value)

  p <- ggplot(df, aes(UMAP1, UMAP2, colour = value)) +
    geom_point(size = 0.8, alpha = 0.7) +
    facet_wrap(~condition) +
    labs(title    = paste0("UMAP: ", colour_by),
         subtitle = "Shared embedding (WT UMAP coordinates)",
         colour   = colour_by) +
    theme_ko() +
    theme(legend.position = "right")

  if (is_discrete) {
    if (colour_by == "region")
      p <- p + scale_colour_manual(values = region_colours)
  } else {
    p <- p + scale_colour_viridis_c(option = "inferno")
  }
  p
}

# =============================================================================
# F. HEATMAPS
# =============================================================================

#' Heatmap of network gene expression across a sample of spots.
#'
#' @param seu_wt,seu_ko  WT and KO Seurat objects
#' @param genes          genes to include
#' @param n_spots        number of spots to sample per region
#' @param save_path      if not NULL, save PNG to this path
#' @return invisible(NULL) — pheatmap side-effect
plot_expression_heatmap <- function(seu_wt, seu_ko, genes,
                                     n_spots   = 20,
                                     save_path = NULL) {
  sample_spots <- function(seu) {
    regions <- unique(seu@meta.data$region)
    lapply(regions, function(r) {
      idx <- which(seu@meta.data$region == r)
      sample(idx, min(n_spots, length(idx)))
    }) |> unlist()
  }

  idx_wt <- sample_spots(seu_wt)
  idx_ko <- sample_spots(seu_ko)

  mat_wt <- as.matrix(
    GetAssayData(seu_wt, assay = "Spatial", layer = "data")[genes, idx_wt])
  mat_ko <- as.matrix(
    GetAssayData(seu_ko, assay = "Spatial", layer = "data")[genes, idx_ko])

  mat <- cbind(mat_wt, mat_ko)
  colnames(mat) <- c(paste0("WT_",  seq_len(ncol(mat_wt))),
                     paste0("KO_",  seq_len(ncol(mat_ko))))

  ann_col <- data.frame(
    Condition = c(rep("WT", ncol(mat_wt)), rep("KO", ncol(mat_ko))),
    row.names = colnames(mat)
  )
  ann_colours <- list(Condition = c(WT = "#4393C3", KO = "#D6604D"))

  # Scale rows
  mat_scaled <- t(scale(t(mat)))
  mat_scaled[is.nan(mat_scaled)] <- 0
  mat_scaled <- pmin(pmax(mat_scaled, -2.5), 2.5)

  pheatmap::pheatmap(
    mat_scaled,
    annotation_col   = ann_col,
    annotation_colors = ann_colours,
    color            = colorRampPalette(
      rev(RColorBrewer::brewer.pal(11, "RdBu")))(100),
    cluster_cols     = FALSE,
    cluster_rows     = TRUE,
    show_colnames    = FALSE,
    fontsize_row     = 8,
    border_color     = NA,
    main             = "Network gene expression heatmap (z-scored)\nWT vs KO",
    filename         = save_path %||% NA
  )
}

#' Average expression heatmap per region × condition.
#'
#' @param seu_wt,seu_ko  Seurat objects
#' @param genes          gene set
#' @return ggplot object (tile heatmap)
plot_region_heatmap <- function(seu_wt, seu_ko, genes) {
  get_avg <- function(seu, cond) {
    expr    <- as.matrix(
      GetAssayData(seu, assay = "Spatial", layer = "data")[genes, , drop = FALSE])
    regions <- seu@meta.data$region
    do.call(cbind, lapply(sort(unique(regions)), function(r) {
      rowMeans(expr[, regions == r, drop = FALSE])
    })) |>
      as.data.frame() |>
      setNames(sort(unique(regions))) |>
      tibble::rownames_to_column("gene") |>
      tidyr::pivot_longer(-gene, names_to = "region", values_to = "avg_expr") |>
      dplyr::mutate(condition = cond)
  }

  df <- dplyr::bind_rows(
    get_avg(seu_wt, "WT"),
    get_avg(seu_ko, "KO")
  ) |>
    dplyr::mutate(
      condition = factor(condition, c("WT", "KO")),
      gene      = factor(gene, levels = rev(genes))
    )

  # Z-score per gene across all region × condition combos
  df <- df |>
    dplyr::group_by(gene) |>
    dplyr::mutate(z = (avg_expr - mean(avg_expr)) / (sd(avg_expr) + 1e-6)) |>
    dplyr::ungroup()

  ggplot(df, aes(region, gene, fill = z)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_wrap(~condition) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "grey97", high = "#B2182B",
      midpoint = 0, name = "z-score"
    ) +
    labs(title = "Region-average expression heatmap (z-scored)",
         x = "Tissue region", y = NULL) +
    theme_ko() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          axis.text.y = element_text(size = 8),
          panel.spacing = unit(0.8, "cm"))
}

# =============================================================================
# G. SUMMARY DASHBOARD PANELS
# =============================================================================

#' Six-panel KO summary figure.
#'
#' Panels (reading order):
#'   1. Tissue map          2. WT spatial expression of hub gene
#'   3. KO spatial map      4. Δ expression map
#'   5. Volcano plot        6. Moran's I comparison
#'
#' @param seu_wt,seu_ko  Seurat objects
#' @param de_df          output of run_de_analysis()
#' @param morans_df      output of run_spatial_autocorr()
#' @param ko_target      hub gene name
#' @param coords         spot coordinates
#' @return patchwork object
plot_ko_summary_panel <- function(seu_wt, seu_ko, de_df, morans_df,
                                   ko_target, coords) {
  p1 <- plot_tissue_map(seu_wt)
  p2 <- plot_spatial_feature(seu_wt, ko_target,
                              title = paste0(ko_target, " — WT"))
  p3 <- plot_spatial_feature(seu_ko, ko_target,
                              title = paste0(ko_target, " — KO"))
  p4 <- plot_ko_delta_map(seu_wt, seu_ko, gene = ko_target)
  p5 <- plot_volcano(de_df, top_n = 15)
  p6 <- plot_morans_comparison(morans_df, top_n = 15)

  (p1 | p2 | p3) / (p4 | p5 | p6) +
    plot_annotation(
      title   = paste0("Spatial KO Simulation — ", ko_target, " knockout"),
      theme   = theme(plot.title = element_text(
        face = "bold", size = 14, hjust = 0.5))
    )
}

#' Four-panel figure showing spatial expression change for 4 network genes.
#'
#' @param seu_wt,seu_ko  Seurat objects
#' @param genes          4 genes to show (hub + 3 downstream)
#' @return patchwork object
plot_spatial_change_panel <- function(seu_wt, seu_ko, genes) {
  panels <- lapply(genes, function(g) plot_ko_comparison(seu_wt, seu_ko, g))
  wrap_plots(panels, ncol = 1) +
    plot_annotation(title = "Spatial expression change: KO vs WT",
                    theme = theme(plot.title = element_text(
                      face = "bold", size = 13, hjust = 0.5)))
}
