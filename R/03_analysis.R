# =============================================================================
# R/03_analysis.R
# Downstream Statistical Analysis
# =============================================================================
#
# PURPOSE:
#   Statistical analyses that quantify *how* the knockout changes the
#   transcriptional and spatial landscape.  Three major analysis modules:
#
#   ┌──────────────────────────────────────────────────────────────────┐
#   │  MODULE A — DIFFERENTIAL EXPRESSION (WT vs KO)                   │
#   │  Wilcoxon-rank-sum test on normalised expression across all       │
#   │  spots, yielding log2FC, p-value, adjusted p-value, and effect   │
#   │  size (rank-biserial correlation r).                              │
#   └──────────────────────────────────────────────────────────────────┘
#
#   ┌──────────────────────────────────────────────────────────────────┐
#   │  MODULE B — SPATIAL AUTOCORRELATION (Moran's I)                  │
#   │  Global Moran's I measures spatial clustering of each gene:       │
#   │    I = (n/S₀) × (z'Wz)/(z'z)                                    │
#   │  where z = mean-centred expression, W = row-normalised spatial   │
#   │  weight matrix, S₀ = sum of all weights.                         │
#   │                                                                   │
#   │  Local Moran's I (LISA) pins down *which* spots drive clustering. │
#   └──────────────────────────────────────────────────────────────────┘
#
#   ┌──────────────────────────────────────────────────────────────────┐
#   │  MODULE C — SPATIALLY VARIABLE GENES (SVG)                       │
#   │  Identifies genes whose expression pattern is spatially non-      │
#   │  random using a permutation-based Moran's I test.                │
#   │  Comparing SVG lists between WT and KO reveals which spatial     │
#   │  patterns are disrupted by the knockout.                          │
#   └──────────────────────────────────────────────────────────────────┘
#
# MAIN EXPORTED FUNCTIONS:
#   run_de_analysis()             — module A
#   compute_morans_i()            — single-gene global Moran's I
#   run_spatial_autocorr()        — module B (all genes or a set)
#   local_morans_i()              — LISA map for a single gene
#   run_svg_detection()           — module C
#   summarise_ko_impact()         — consolidated per-region and per-gene report
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  library(tidyr)
})

# ─────────────────────────────────────────────────────────────────────────────
# MODULE A: Differential Expression
# ─────────────────────────────────────────────────────────────────────────────

#' Run differential expression (WT vs KO) using Wilcoxon rank-sum test.
#'
#' Rather than using Seurat::FindMarkers() — which expects group labels — we
#' treat expression of each gene across all n spots as two paired samples
#' (WT spot i vs KO spot i).  A Wilcoxon signed-rank test (paired) captures
#' consistent direction of change spot by spot.
#'
#' @param seu_wt   WT Seurat object
#' @param seu_ko   KO Seurat object
#' @param genes    genes to test (NULL → all genes with detectable expression)
#' @param padj_method multiple-testing correction ("BH" = Benjamini-Hochberg)
#' @return data.frame sorted by adjusted p-value with columns:
#'         gene, mean_wt, mean_ko, log2fc, statistic, pval, padj, effect_r
run_de_analysis <- function(seu_wt, seu_ko, genes = NULL,
                             padj_method = "BH") {
  norm_wt <- as.matrix(
    GetAssayData(seu_wt, assay = "Spatial", layer = "data"))
  norm_ko <- as.matrix(
    GetAssayData(seu_ko, assay = "Spatial", layer = "data"))

  if (is.null(genes)) {
    # Test genes expressed in ≥ 10 spots in at least one condition
    expressed <- rowSums(norm_wt > 0) >= 10 | rowSums(norm_ko > 0) >= 10
    genes <- rownames(norm_wt)[expressed]
  }

  results <- lapply(genes, function(g) {
    x_wt <- norm_wt[g, ]
    x_ko <- norm_ko[g, ]

    # Paired Wilcoxon signed-rank test
    wtest <- tryCatch(
      wilcox.test(x_ko, x_wt, paired = TRUE, exact = FALSE),
      error = function(e) list(statistic = NA_real_, p.value = NA_real_)
    )

    n     <- length(x_wt)
    # Rank-biserial correlation (effect size for Wilcoxon)
    # r = 1 – (2W)/(n*(n+1)/2)  where W is the test statistic
    r_eff <- if (!is.na(wtest$statistic))
                1 - (2 * wtest$statistic) / (n * (n + 1) / 2)
              else NA_real_

    data.frame(
      gene       = g,
      mean_wt    = mean(x_wt),
      mean_ko    = mean(x_ko),
      log2fc     = log2((mean(x_ko) + 1e-3) / (mean(x_wt) + 1e-3)),
      statistic  = wtest$statistic,
      pval       = wtest$p.value,
      effect_r   = r_eff,
      stringsAsFactors = FALSE
    )
  })

  de <- dplyr::bind_rows(results)
  de$padj <- p.adjust(de$pval, method = padj_method)
  de <- de |>
    dplyr::mutate(
      significant   = padj < 0.05 & abs(log2fc) > 0.5,
      direction     = dplyr::case_when(
        log2fc >  0.5 & padj < 0.05 ~ "Up in KO",
        log2fc < -0.5 & padj < 0.05 ~ "Down in KO",
        TRUE                         ~ "NS"
      )
    ) |>
    dplyr::arrange(padj, dplyr::desc(abs(log2fc)))

  de
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE B: Spatial Autocorrelation (Moran's I)
# ─────────────────────────────────────────────────────────────────────────────

#' Compute global Moran's I for a single gene.
#'
#' Uses the analytical approximation for the variance of I under the
#' randomisation hypothesis (Cliff & Ord 1981).  Returns I, E[I], Z-score,
#' and one-tailed p-value for spatial clustering.
#'
#' @param expr_vec  numeric vector of expression values (length = n_spots)
#' @param W         row-normalised spatial weight matrix (n × n)
#' @return named numeric vector: I, EI, varI, Z, pval
compute_morans_i <- function(expr_vec, W) {
  n  <- length(expr_vec)
  z  <- expr_vec - mean(expr_vec)           # mean-centred expression
  S0 <- sum(W)                              # sum of all weights

  # Global Moran's I
  I  <- (n / S0) * as.numeric(t(z) %*% W %*% z) / as.numeric(t(z) %*% z)

  # Expected value under randomisation (should be −1/(n−1))
  EI <- -1 / (n - 1)

  # Variance under randomisation (simplified formula)
  S1 <- 0.5 * sum((W + t(W))^2)
  S2 <- sum((rowSums(W) + colSums(W))^2)

  n2 <- n^2
  b2 <- (n * sum(z^4)) / (sum(z^2))^2  # sample kurtosis-like term

  varI <- (n * ((n^2 - 3*n + 3)*S1 - n*S2 + 3*S0^2) -
             b2 * ((n^2 - n)*S1 - 2*n*S2 + 6*S0^2)) /
    ((n - 1)*(n - 2)*(n - 3)*S0^2) - EI^2

  varI <- max(varI, 1e-12)   # numerical guard
  Z    <- (I - EI) / sqrt(varI)
  pval <- 1 - pnorm(Z)       # one-tailed: P(clustered)

  c(I = I, EI = EI, varI = varI, Z = Z, pval = pval)
}

#' Run Moran's I for a set of genes in both WT and KO objects.
#'
#' @param seu_wt   WT Seurat object
#' @param seu_ko   KO Seurat object
#' @param coords   spot coordinate data.frame (rows = spots)
#' @param genes    genes to test (NULL = top 150 variable features)
#' @param sigma    spatial weight bandwidth
#' @return data.frame with columns:
#'         gene, I_wt, Z_wt, pval_wt, I_ko, Z_ko, pval_ko, delta_I
run_spatial_autocorr <- function(seu_wt, seu_ko, coords,
                                  genes = NULL, sigma = 1.5) {
  # Build weight matrix once (expensive)
  W <- build_spatial_weights(coords, sigma = sigma)

  norm_wt <- as.matrix(
    GetAssayData(seu_wt, assay = "Spatial", layer = "data"))
  norm_ko <- as.matrix(
    GetAssayData(seu_ko, assay = "Spatial", layer = "data"))

  if (is.null(genes)) {
    vf   <- union(VariableFeatures(seu_wt), VariableFeatures(seu_ko))
    genes <- intersect(vf, rownames(norm_wt))[seq_len(min(150, length(vf)))]
  }

  rows <- lapply(genes, function(g) {
    mi_wt <- compute_morans_i(norm_wt[g, ], W)
    mi_ko <- compute_morans_i(norm_ko[g, ], W)
    data.frame(
      gene    = g,
      I_wt    = mi_wt["I"],    Z_wt    = mi_wt["Z"],    pval_wt = mi_wt["pval"],
      I_ko    = mi_ko["I"],    Z_ko    = mi_ko["Z"],    pval_ko = mi_ko["pval"],
      delta_I = mi_ko["I"] - mi_wt["I"],
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(rows) |>
    dplyr::arrange(dplyr::desc(abs(delta_I)))
}

# ─────────────────────────────────────────────────────────────────────────────
# Local Moran's I (LISA)
# ─────────────────────────────────────────────────────────────────────────────

#' Compute local Moran's I (LISA) for a single gene.
#'
#' Local I_i = z_i * Σ_j w_ij * z_j
#' Spots with high positive I_i are in "high-high" or "low-low" clusters;
#' negative I_i indicates spatial outliers.
#'
#' @param expr_vec  numeric vector of length n_spots
#' @param W         spatial weight matrix
#' @param spot_ids  optional character vector of spot names
#' @return data.frame with spot_id, expr, local_I, quadrant
local_morans_i <- function(expr_vec, W, spot_ids = NULL) {
  z     <- expr_vec - mean(expr_vec)
  Wz    <- as.numeric(W %*% z)           # spatially lagged z
  local_I <- z * Wz                      # element-wise product

  # Classify into LISA quadrants
  quadrant <- dplyr::case_when(
    z >= 0 & Wz >= 0 ~ "HH",    # high surrounded by high
    z <  0 & Wz <  0 ~ "LL",    # low  surrounded by low
    z >= 0 & Wz <  0 ~ "HL",    # high surrounded by low  (spatial outlier)
    TRUE              ~ "LH"     # low  surrounded by high (spatial outlier)
  )

  data.frame(
    spot_id  = if (!is.null(spot_ids)) spot_ids else paste0("s", seq_along(z)),
    expr     = expr_vec,
    z_score  = z,
    lag_z    = Wz,
    local_I  = local_I,
    quadrant = quadrant,
    stringsAsFactors = FALSE
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# MODULE C: Spatially Variable Gene (SVG) Detection
# ─────────────────────────────────────────────────────────────────────────────

#' Identify spatially variable genes by Moran's I permutation test.
#'
#' A gene is considered spatially variable if its global Moran's I is
#' significantly larger than expected under a random spatial permutation.
#' We use n_perm random permutations to derive an empirical p-value.
#'
#' @param seu        Seurat object
#' @param coords     spot coordinates
#' @param genes      genes to screen (NULL = all variable features)
#' @param n_perm     number of permutations for empirical p-value
#' @param sigma      spatial weight bandwidth
#' @param fdr_thresh FDR cutoff for calling SVGs
#' @return data.frame: gene, I_obs, I_mean_perm, I_sd_perm, Z_perm, pval, padj, is_svg
run_svg_detection <- function(seu, coords, genes = NULL,
                               n_perm = 199L, sigma = 1.5,
                               fdr_thresh = 0.05) {
  W     <- build_spatial_weights(coords, sigma = sigma)
  norm  <- as.matrix(GetAssayData(seu, assay = "Spatial", layer = "data"))

  if (is.null(genes))
    genes <- VariableFeatures(seu)[seq_len(min(100, length(VariableFeatures(seu))))]
  genes <- intersect(genes, rownames(norm))

  rows <- lapply(genes, function(g) {
    ev      <- norm[g, ]
    I_obs   <- compute_morans_i(ev, W)["I"]

    # Permutation distribution
    I_perm  <- vapply(seq_len(n_perm), function(k) {
      perm_ev <- sample(ev)
      compute_morans_i(perm_ev, W)["I"]
    }, numeric(1))

    I_mean <- mean(I_perm)
    I_sd   <- sd(I_perm)
    Z_perm <- (I_obs - I_mean) / max(I_sd, 1e-10)
    pval   <- mean(I_perm >= I_obs)   # empirical one-tailed p-value

    data.frame(
      gene       = g,
      I_obs      = I_obs,
      I_mean_perm = I_mean,
      I_sd_perm  = I_sd,
      Z_perm     = Z_perm,
      pval       = pval,
      row.names  = NULL,
      stringsAsFactors = FALSE
    )
  })

  svg_df <- dplyr::bind_rows(rows)
  svg_df$padj   <- p.adjust(svg_df$pval, method = "BH")
  svg_df$is_svg <- svg_df$padj < fdr_thresh & svg_df$I_obs > 0
  dplyr::arrange(svg_df, padj, dplyr::desc(I_obs))
}

# ─────────────────────────────────────────────────────────────────────────────
# Consolidated impact report
# ─────────────────────────────────────────────────────────────────────────────

#' Summarise KO impact across tissue regions and gene network tiers.
#'
#' @param ko_results  output of run_ko_simulation()
#' @param de_results  output of run_de_analysis()
#' @param sim_meta    sim_data$metadata (for gene group lists)
#' @return list: $region_summary, $network_summary, $top_hits
summarise_ko_impact <- function(ko_results, de_results, sim_meta) {

  # ── Region-level summary ─────────────────────────────────────────────
  spot_eff <- ko_results$diff_spatial$spot_effects    # prefer spatial model
  if (is.null(spot_eff)) spot_eff <- ko_results$diff_grn$spot_effects
  if (is.null(spot_eff)) spot_eff <- ko_results$diff_direct$spot_effects

  region_summary <- spot_eff |>
    dplyr::group_by(region) |>
    dplyr::summarise(
      n_spots        = dplyr::n(),
      mean_delta     = mean(delta),
      sd_delta       = sd(delta),
      mean_pct_change = mean(pct_change),
      .groups        = "drop"
    ) |>
    dplyr::arrange(mean_delta)

  # ── Network tier summary ─────────────────────────────────────────────
  tier_info <- dplyr::bind_rows(
    data.frame(gene = sim_meta$ko_target,    tier = "Hub",      stringsAsFactors = FALSE),
    data.frame(gene = setdiff(
      sim_meta$gene_groups$ko_network,
      sim_meta$ko_target),
      tier = c(rep("Tier-1", 15), rep("Tier-2", 14)),
      stringsAsFactors = FALSE)
  )

  network_summary <- de_results |>
    dplyr::inner_join(tier_info, by = "gene") |>
    dplyr::group_by(tier, direction) |>
    dplyr::summarise(
      n_genes        = dplyr::n(),
      mean_log2fc    = mean(log2fc),
      mean_abs_log2fc = mean(abs(log2fc)),
      .groups        = "drop"
    )

  # ── Top differentially expressed hits ────────────────────────────────
  top_hits <- de_results |>
    dplyr::filter(padj < 0.05) |>
    dplyr::slice_max(abs(log2fc), n = 30)

  list(
    region_summary  = region_summary,
    network_summary = network_summary,
    top_hits        = top_hits
  )
}
