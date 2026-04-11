# =============================================================================
# R/02_ko_engine.R
# Gene Knockout Simulation Engine
# =============================================================================
#
# PURPOSE:
#   Implements three complementary models for simulating the transcriptional
#   consequences of a genetic knockout.  Each model answers a different
#   biological question:
#
#   ┌─────────────────────────────────────────────────────────────────────┐
#   │  Model 1 — DIRECT KO (baseline)                                     │
#   │  The target gene expression is set to zero in all spots.            │
#   │  No secondary effects are modelled.  Use this as a lower bound.     │
#   └─────────────────────────────────────────────────────────────────────┘
#
#   ┌─────────────────────────────────────────────────────────────────────┐
#   │  Model 2 — GRN PROPAGATION (mechanistic)                            │
#   │  The knockout perturbation propagates through the Gene Regulatory   │
#   │  Network (GRN) using a linear response model:                       │
#   │                                                                     │
#   │    ΔKDIRECT = –μ_hub   (complete abolition of hub expression)       │
#   │    ΔG_i     = w_i × ΔKDIRECT × decay_i                             │
#   │                                                                     │
#   │  where w_i = signed GRN edge weight and decay_i accounts for        │
#   │  network distance (tier-1 vs tier-2 genes).                         │
#   └─────────────────────────────────────────────────────────────────────┘
#
#   ┌─────────────────────────────────────────────────────────────────────┐
#   │  Model 3 — SPATIAL DIFFUSION (neighbourhood effect)                 │
#   │  After the GRN perturbation, residual expression "diffuses" across  │
#   │  the tissue via a Gaussian kernel applied to adjacent spots.        │
#   │  This mimics paracrine signalling: cells neighbouring a KO cell     │
#   │  may partially compensate for the missing secreted factor.          │
#   └─────────────────────────────────────────────────────────────────────┘
#
# MAIN EXPORTED FUNCTIONS:
#   run_ko_simulation()   — master wrapper, returns WT and KO Seurat objects
#   apply_direct_ko()     — model 1
#   apply_grn_ko()        — model 2
#   apply_spatial_ko()    — model 3
#   compute_ko_diff()     — spot-wise and gene-wise effect sizes
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

# ─────────────────────────────────────────────────────────────────────────────
# Internal helper: build a spot × spot Gaussian neighbourhood weight matrix
# ─────────────────────────────────────────────────────────────────────────────

#' Build a row-normalised Gaussian spatial weight matrix W.
#'
#' Entry W[i, j] = exp(−d(i,j)² / (2σ²)) / ΣⱼW[i,j]
#' Diagonal set to 0 so a spot does not influence itself.
#'
#' @param coords  data.frame with columns x, y (rows = spots)
#' @param sigma   bandwidth — spots within ~2σ receive substantial weight
#' @param max_d   entries beyond this Euclidean distance are set to 0
#'                (sparse approximation; reduces runtime)
#' @return dense numeric matrix (n_spots × n_spots)
build_spatial_weights <- function(coords, sigma = 1.5, max_d = 3.0) {
  n   <- nrow(coords)
  xy  <- as.matrix(coords[, c("x", "y")])
  # Vectorised pairwise distance
  d2  <- as.matrix(dist(xy))^2
  W   <- exp(-d2 / (2 * sigma^2))
  diag(W) <- 0
  W[sqrt(d2) > max_d] <- 0
  # Row-normalise so weights sum to 1 per spot
  row_sums <- rowSums(W)
  row_sums[row_sums == 0] <- 1  # guard against isolated spots
  W <- W / row_sums
  rownames(W) <- colnames(W) <- rownames(coords)
  W
}

# ─────────────────────────────────────────────────────────────────────────────
# Model 1: Direct knockout
# ─────────────────────────────────────────────────────────────────────────────

#' Apply a direct knockout by zeroing target gene counts.
#'
#' This is the simplest possible model: the gene is deleted from the genome
#' and therefore produces no transcript.  No secondary effects are simulated.
#'
#' @param seu        Seurat object (WT)
#' @param ko_target  gene name to knock out
#' @return Seurat object with target counts set to 0 (re-normalised)
apply_direct_ko <- function(seu, ko_target) {
  ko_seu <- seu
  # Modify the counts layer
  counts <- GetAssayData(ko_seu, assay = "Spatial", layer = "counts")
  counts[ko_target, ] <- 0
  ko_seu <- SetAssayData(ko_seu, assay = "Spatial",
                         layer = "counts", new.data = counts)

  # Re-run normalisation so downstream analysis is on comparable scale
  ko_seu <- NormalizeData(ko_seu, verbose = FALSE)
  ko_seu@meta.data$ko_model <- "direct"
  ko_seu
}

# ─────────────────────────────────────────────────────────────────────────────
# Model 2: GRN propagation
# ─────────────────────────────────────────────────────────────────────────────

#' Apply GRN-propagated knockout effects.
#'
#' Steps:
#'   1. Zero the hub gene (same as direct KO).
#'   2. For each tier-1 downstream gene, compute a delta proportional to
#'      the edge weight and the spot-level hub expression that was lost.
#'   3. For tier-2 genes, apply an attenuated delta based on their tier-1
#'      parents.
#'   4. Clip all expressions to ≥ 0 (cannot have negative counts).
#'   5. Re-normalise.
#'
#' @param seu         Seurat object (WT)
#' @param ko_target   hub gene name
#' @param grn         data.frame with columns: from, to, type, strength, tier
#' @param tier1_decay  fraction of hub delta that propagates to tier-1 genes
#' @param tier2_decay  additional attenuation to tier-2 genes
#' @return Seurat object with GRN-adjusted counts
apply_grn_ko <- function(seu, ko_target, grn,
                          tier1_decay = 0.80,
                          tier2_decay = 0.45) {
  ko_seu <- seu
  counts <- as.matrix(
    GetAssayData(ko_seu, assay = "Spatial", layer = "counts"))

  # Spot-level hub expression *before* KO — this is what is lost
  hub_expr <- counts[ko_target, ]   # vector length n_spots

  # ── Tier-1 effects ───────────────────────────────────────────────────
  tier1_edges <- grn[grn$tier == 1L, ]
  tier1_delta <- matrix(0, nrow = nrow(counts), ncol = ncol(counts),
                        dimnames = dimnames(counts))

  for (i in seq_len(nrow(tier1_edges))) {
    gene   <- tier1_edges$to[i]
    w      <- tier1_edges$strength[i]     # signed: + activation, – repression
    if (!gene %in% rownames(counts)) next

    # Effect on the downstream gene in each spot:
    #   positive w: KO reduces expression → delta = –w × hub_expr × decay
    #   negative w: KO de-represses gene  → delta = +|w| × hub_expr × decay
    delta_gene          <- -w * hub_expr * tier1_decay
    tier1_delta[gene, ] <- delta_gene
    counts[gene, ]      <- pmax(counts[gene, ] + delta_gene, 0)
  }

  # ── Tier-2 effects ───────────────────────────────────────────────────
  tier2_edges <- grn[grn$tier == 2L, ]
  for (i in seq_len(nrow(tier2_edges))) {
    gene   <- tier2_edges$to[i]
    parent <- tier2_edges$from[i]
    w      <- tier2_edges$strength[i]
    if (!gene %in% rownames(counts) || !parent %in% rownames(counts)) next

    # Propagate through the tier-1 delta of the parent
    parent_delta        <- tier1_delta[parent, ]
    delta_gene          <- w * parent_delta * tier2_decay
    counts[gene, ]      <- pmax(counts[gene, ] + delta_gene, 0)
  }

  # ── Zero the hub ─────────────────────────────────────────────────────
  counts[ko_target, ] <- 0

  ko_seu <- SetAssayData(ko_seu, assay = "Spatial",
                         layer = "counts",
                         new.data = Matrix::Matrix(counts, sparse = TRUE))
  ko_seu <- NormalizeData(ko_seu, verbose = FALSE)
  ko_seu@meta.data$ko_model <- "grn"
  ko_seu
}

# ─────────────────────────────────────────────────────────────────────────────
# Model 3: Spatial diffusion layer (applied on top of model 2)
# ─────────────────────────────────────────────────────────────────────────────

#' Add spatial diffusion on top of GRN-propagated KO.
#'
#' Motivation: A secreted factor (like VEGFA) can stimulate surrounding cells
#' via paracrine signalling.  When the producing cell is knocked out, the
#' signal loss diffuses outward.  Conversely, cells far from the KO zone are
#' less affected.
#'
#' Implementation: the GRN-induced expression delta is smoothed with a
#' Gaussian spatial kernel W.  The smoothed delta is then subtracted from
#' expression of directly regulated neighbours.
#'
#' @param seu_grn   Seurat object after apply_grn_ko()
#' @param seu_wt    WT Seurat object (reference)
#' @param grn       GRN edge table
#' @param coords    spot coordinate data.frame
#' @param sigma     spatial kernel bandwidth (in coordinate units)
#' @param diffusion_strength  fraction of GRN delta that diffuses to neighbours
#' @return Seurat object with spatial diffusion applied
apply_spatial_ko <- function(seu_grn, seu_wt, grn, coords,
                              sigma               = 1.8,
                              diffusion_strength  = 0.35) {
  W <- build_spatial_weights(coords, sigma = sigma)

  counts_grn <- as.matrix(
    GetAssayData(seu_grn, assay = "Spatial", layer = "counts"))
  counts_wt  <- as.matrix(
    GetAssayData(seu_wt,  assay = "Spatial", layer = "counts"))

  # Compute gene-level delta between GRN-KO and WT
  delta <- counts_grn - counts_wt   # genes × spots; negative = reduced

  # Identify genes with non-negligible GRN effect
  affected_genes <- rownames(delta)[
    rowMeans(abs(delta)) > quantile(rowMeans(abs(delta)), 0.75)]

  # Apply spatial smoothing: diffuse the delta across the neighbourhood
  counts_spatial <- counts_grn
  for (gene in affected_genes) {
    gene_delta          <- delta[gene, ]           # vector length n_spots
    smoothed_delta      <- as.numeric(W %*% gene_delta)  # weighted avg of neighbours
    counts_spatial[gene, ] <- pmax(
      counts_grn[gene, ] + diffusion_strength * smoothed_delta, 0)
  }

  seu_sp <- seu_grn
  seu_sp <- SetAssayData(seu_sp, assay = "Spatial",
                          layer = "counts",
                          new.data = Matrix::Matrix(counts_spatial,
                                                    sparse = TRUE))
  seu_sp <- NormalizeData(seu_sp, verbose = FALSE)
  seu_sp@meta.data$ko_model <- "spatial_diffusion"
  seu_sp
}

# ─────────────────────────────────────────────────────────────────────────────
# Differential effect summary
# ─────────────────────────────────────────────────────────────────────────────

#' Compute spot-level and gene-level effect sizes between WT and KO.
#'
#' Returns a list with:
#'   $gene_effects   data.frame — per-gene mean delta, log2FC, abs_effect
#'   $spot_effects   data.frame — per-spot total expression change, region
#'
#' @param seu_wt   WT Seurat object
#' @param seu_ko   KO Seurat object (any model)
#' @param coords   spot coordinates (with region column)
#' @return named list
compute_ko_diff <- function(seu_wt, seu_ko, coords) {

  norm_wt <- as.matrix(
    GetAssayData(seu_wt, assay = "Spatial", layer = "data"))  # log-norm
  norm_ko <- as.matrix(
    GetAssayData(seu_ko, assay = "Spatial", layer = "data"))

  # ── Per-gene summary ─────────────────────────────────────────────────
  mean_wt      <- rowMeans(norm_wt)
  mean_ko      <- rowMeans(norm_ko)
  delta        <- mean_ko - mean_wt
  log2fc       <- log2((mean_ko + 0.01) / (mean_wt + 0.01))

  gene_effects <- data.frame(
    gene       = rownames(norm_wt),
    mean_wt    = mean_wt,
    mean_ko    = mean_ko,
    delta      = delta,
    log2fc     = log2fc,
    abs_effect = abs(delta),
    stringsAsFactors = FALSE
  ) |>
    dplyr::arrange(dplyr::desc(abs_effect))

  # ── Per-spot summary ─────────────────────────────────────────────────
  total_wt <- colSums(norm_wt)
  total_ko <- colSums(norm_ko)

  spot_effects <- data.frame(
    spot_id    = colnames(norm_wt),
    total_wt   = total_wt,
    total_ko   = total_ko,
    delta      = total_ko - total_wt,
    pct_change = 100 * (total_ko - total_wt) / (total_wt + 1e-6),
    stringsAsFactors = FALSE
  )

  # Attach region if available
  if ("region" %in% colnames(coords)) {
    spot_effects <- dplyr::left_join(
      spot_effects,
      coords[, c("spot_id", "region")],
      by = "spot_id"
    )
  }

  list(gene_effects = gene_effects, spot_effects = spot_effects)
}

# ─────────────────────────────────────────────────────────────────────────────
# Master wrapper
# ─────────────────────────────────────────────────────────────────────────────

#' Run the full KO simulation pipeline and return all objects.
#'
#' @param sim_data   output of simulate_spatial_seurat()
#' @param model      one of "direct", "grn", "spatial" (cumulative)
#' @param verbose    print messages?
#' @return named list:
#'   $wt            WT Seurat object
#'   $ko_direct     direct-KO Seurat object
#'   $ko_grn        GRN-propagated KO Seurat object (if model >= "grn")
#'   $ko_spatial    spatial-diffusion KO Seurat object (if model == "spatial")
#'   $diff_direct   compute_ko_diff() for direct KO
#'   $diff_grn      compute_ko_diff() for GRN KO
#'   $diff_spatial  compute_ko_diff() for spatial KO
run_ko_simulation <- function(sim_data,
                               model   = c("spatial", "grn", "direct"),
                               verbose = TRUE) {
  model <- match.arg(model)
  msg   <- function(...) if (verbose) message("[KO engine] ", ...)

  seu       <- sim_data$seurat
  grn       <- sim_data$grn
  coords    <- sim_data$coords
  ko_target <- sim_data$metadata$ko_target

  msg("Wild-type object ready: ",
      ncol(seu), " spots, ", nrow(seu), " genes")

  # Always produce the direct KO
  msg("Applying direct KO (", ko_target, " → 0) ...")
  ko_direct <- apply_direct_ko(seu, ko_target)
  diff_direct <- compute_ko_diff(seu, ko_direct, coords)
  msg("  Direct KO: ", sum(abs(diff_direct$gene_effects$log2fc) > 0.1),
      " genes with |log2FC| > 0.1")

  result <- list(
    wt           = seu,
    ko_direct    = ko_direct,
    diff_direct  = diff_direct
  )

  if (model %in% c("grn", "spatial")) {
    msg("Propagating KO through GRN (",
        nrow(grn[grn$tier == 1, ]), " tier-1, ",
        nrow(grn[grn$tier == 2, ]), " tier-2 edges) ...")
    ko_grn    <- apply_grn_ko(seu, ko_target, grn)
    diff_grn  <- compute_ko_diff(seu, ko_grn, coords)
    msg("  GRN KO: ", sum(abs(diff_grn$gene_effects$log2fc) > 0.1),
        " genes with |log2FC| > 0.1")
    result$ko_grn   <- ko_grn
    result$diff_grn <- diff_grn
  }

  if (model == "spatial") {
    msg("Applying spatial diffusion layer (σ = 1.8 grid units) ...")
    ko_sp       <- apply_spatial_ko(ko_grn, seu, grn, coords)
    diff_sp     <- compute_ko_diff(seu, ko_sp, coords)
    msg("  Spatial KO: mean |Δtotal_expr| per spot = ",
        round(mean(abs(diff_sp$spot_effects$delta)), 3))
    result$ko_spatial   <- ko_sp
    result$diff_spatial <- diff_sp
  }

  msg("Simulation complete.")
  result
}
