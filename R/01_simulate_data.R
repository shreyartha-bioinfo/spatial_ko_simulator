# =============================================================================
# R/01_simulate_data.R
# Synthetic Spatial Transcriptomics Data Generator
# =============================================================================
#
# PURPOSE:
#   Builds a realistic synthetic Seurat object that mimics a 10x Genomics
#   Visium slide.  Real Visium data is not required — the simulator produces
#   ground-truth spatial structure so that the KO effects are interpretable.
#
# TISSUE ARCHITECTURE (20 × 20 hexagonal spot grid = 400 spots):
#
#   ┌──────────────┬──────────────┐
#   │  Region_A    │  Region_B    │
#   │  "Cortex"    │  "Hippocampus│
#   │  (top-left)  │  (top-right) │
#   ├──────────────┼──────────────┤
#   │  Region_C    │  Region_D    │
#   │  "Striatum"  │  "Thalamus"  │
#   │ (bot-left)   │ (bot-right)  │
#   └──────────────┴──────────────┘
#
# GENE CATALOGUE (300 genes total):
#   • 50  housekeeping genes  — low-variance, uniformly expressed
#   • 20  Region_A markers    — high in cortex only
#   • 20  Region_B markers    — high in hippocampus only
#   • 20  Region_C markers    — high in striatum only
#   • 20  Region_D markers    — high in thalamus only
#   • 20  gradient genes      — linear spatial gradient (x or y axis)
#   •  1  KO target           — "VEGFA" (hub gene, strong spatial pattern)
#   • 29  GRN network genes   — downstream targets of VEGFA
#   •120  background genes    — Poisson noise
#
# GRN STRUCTURE (VEGFA hub):
#   VEGFA ──+──► 10 direct positive targets   (r ≈ +0.70–0.85)
#           ├──► 5  direct negative targets   (r ≈ −0.40–0.55)
#           └──► 14 second-order targets      (r ≈ +0.30–0.50, via direct)
#
# OUTPUTS:
#   Returns a named list:
#     $seurat   — Seurat object (normalised, scaled, PCA, UMAP computed)
#     $coords   — data.frame of spatial x/y for every spot
#     $grn      — data.frame describing the GRN edges
#     $metadata — list of simulation parameters
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
})

# ─────────────────────────────────────────────────────────────────────────────
# Helper: hexagonal grid coordinates
# ─────────────────────────────────────────────────────────────────────────────

#' Generate a hexagonal grid of spatial coordinates.
#'
#' In a real Visium slide spots are arranged in a hexagonal lattice.
#' Odd rows are offset by half a column width.
#'
#' @param n_rows  integer — number of rows
#' @param n_cols  integer — number of columns
#' @return data.frame with columns x, y, row, col, spot_id
make_hex_grid <- function(n_rows = 20, n_cols = 20) {
  grid <- expand.grid(row = seq_len(n_rows), col = seq_len(n_cols))
  # Offset every other row by 0.5 columns (standard hex packing)
  grid$x <- grid$col + 0.5 * ((grid$row - 1L) %% 2L)
  grid$y <- grid$row * (sqrt(3) / 2)
  grid$spot_id <- paste0("spot_", formatC(seq_len(nrow(grid)),
                                          width = nchar(nrow(grid)),
                                          flag = "0"))
  rownames(grid) <- grid$spot_id
  grid
}

# ─────────────────────────────────────────────────────────────────────────────
# Helper: assign tissue regions
# ─────────────────────────────────────────────────────────────────────────────

#' Assign each spot to one of four tissue regions.
#'
#' The grid is divided at its median x and median y into four quadrants that
#' represent biologically distinct tissue compartments.
#'
#' @param coords data.frame from make_hex_grid()
#' @return character vector of region labels
assign_regions <- function(coords) {
  xmid <- median(coords$x)
  ymid <- median(coords$y)
  dplyr::case_when(
    coords$x <= xmid & coords$y >  ymid ~ "Region_A",   # cortex-like
    coords$x >  xmid & coords$y >  ymid ~ "Region_B",   # hippocampus-like
    coords$x <= xmid & coords$y <= ymid ~ "Region_C",   # striatum-like
    TRUE                                 ~ "Region_D"    # thalamus-like
  )
}

# ─────────────────────────────────────────────────────────────────────────────
# Helper: softmax-style spatial activation function
# ─────────────────────────────────────────────────────────────────────────────

#' Gaussian "blob" activation centred at (cx, cy).
#' Returns values in [0, 1] that fall off with squared distance.
#'
#' @param x,y  coordinate vectors (length n_spots)
#' @param cx,cy centre of the Gaussian
#' @param sigma  spread parameter
gaussian_blob <- function(x, y, cx, cy, sigma = 4) {
  exp(-((x - cx)^2 + (y - cy)^2) / (2 * sigma^2))
}

# ─────────────────────────────────────────────────────────────────────────────
# Core simulator
# ─────────────────────────────────────────────────────────────────────────────

#' Build a synthetic Seurat spatial object.
#'
#' @param n_rows,n_cols   grid dimensions (default 20 × 20 = 400 spots)
#' @param seed            random seed for reproducibility
#' @param ko_target       name of the hub gene that will be knocked out
#' @param verbose         print progress messages?
#' @return named list: $seurat, $coords, $grn, $metadata
simulate_spatial_seurat <- function(
    n_rows       = 20,
    n_cols       = 20,
    seed         = 42L,
    ko_target    = "VEGFA",
    verbose      = TRUE
) {
  set.seed(seed)
  msg <- function(...) if (verbose) message("[simulate] ", ...)

  # ── 1. Spatial grid ──────────────────────────────────────────────────────
  msg("Building ", n_rows, " × ", n_cols, " hexagonal grid ...")
  coords  <- make_hex_grid(n_rows, n_cols)
  regions <- assign_regions(coords)
  n_spots <- nrow(coords)

  # Normalised [0,1] coordinates (used for gradients & Gaussians)
  xn <- (coords$x - min(coords$x)) / diff(range(coords$x))
  yn <- (coords$y - min(coords$y)) / diff(range(coords$y))

  # Rough centres of the four quadrants
  region_centres <- list(
    Region_A = c(x = 0.25, y = 0.75),
    Region_B = c(x = 0.75, y = 0.75),
    Region_C = c(x = 0.25, y = 0.25),
    Region_D = c(x = 0.75, y = 0.25)
  )

  # ── 2. Gene catalogue ────────────────────────────────────────────────────
  # Assign gene names in groups
  n_hk    <- 50    # housekeeping
  n_reg   <- 20    # markers per region  × 4 regions = 80
  n_grad  <- 20    # gradient genes
  n_net   <- 30    # KO network (1 hub + 29 targets)
  n_bg    <- 120   # background noise

  hk_genes   <- paste0("HK",   seq_len(n_hk))
  regA_genes <- paste0("RegA", seq_len(n_reg))
  regB_genes <- paste0("RegB", seq_len(n_reg))
  regC_genes <- paste0("RegC", seq_len(n_reg))
  regD_genes <- paste0("RegD", seq_len(n_reg))
  grad_genes <- paste0("Grad", seq_len(n_grad))
  bg_genes   <- paste0("BG",   seq_len(n_bg))

  # GRN: hub + downstream
  direct_pos_names <- c("KDR","FLT1","NRP1","NRP2","PDGFA",
                         "FGF2","ANGPT1","CXCL8","MMP9","HIF1A")      # 10
  direct_neg_names <- c("THBS1","PEDF","NOTCH1","CDKN1A","TP53")      # 5
  indirect_names   <- c("CDH5","PECAM1","TEK","VWF","EPCAM",
                         "ICAM1","VCAM1","ESM1","PLVAP","DLL4",
                         "JAG1","EFNB2","ROBO4","CLDN5")               # 14
  net_genes <- c(ko_target, direct_pos_names, direct_neg_names,
                 indirect_names)                                       # 30 total

  all_genes <- c(hk_genes, regA_genes, regB_genes, regC_genes,
                 regD_genes, grad_genes, net_genes, bg_genes)
  n_genes   <- length(all_genes)
  msg("Gene catalogue: ", n_genes, " genes across ", n_spots, " spots")

  # ── 3. Build mean expression matrix ────────────────────────────────────
  # We work on a log-scale mean, then add overdispersed Poisson noise.
  #
  # mu_log[gene, spot] → log-scale expected count

  mu_log <- matrix(0, nrow = n_genes, ncol = n_spots,
                   dimnames = list(all_genes, coords$spot_id))

  # Baseline (all genes get a low floor to avoid all-zero spots)
  mu_log[] <- 0.8

  # — Housekeeping: moderate, nearly uniform expression
  mu_log[hk_genes, ] <- 2.0 + matrix(rnorm(n_hk * n_spots, 0, 0.15),
                                      n_hk, n_spots)

  # — Region-specific markers
  for (rname in c("Region_A","Region_B","Region_C","Region_D")) {
    gene_set <- switch(rname,
                       Region_A = regA_genes,
                       Region_B = regB_genes,
                       Region_C = regC_genes,
                       Region_D = regD_genes)
    cx <- region_centres[[rname]]["x"]
    cy <- region_centres[[rname]]["y"]
    activation <- gaussian_blob(xn, yn, cx, cy, sigma = 0.28)
    # Scale to [1.5, 3.5] in the core region
    spatial_signal <- 1.5 + 2.0 * activation
    mu_log[gene_set, ] <- 0.5 + outer(
      rnorm(length(gene_set), mean = 1, sd = 0.2),
      spatial_signal
    )
  }

  # — Gradient genes: half vary along x, half along y
  half  <- n_grad %/% 2
  x_idx <- seq_len(half)
  y_idx <- (half + 1):n_grad
  mu_log[grad_genes[x_idx], ] <- 0.8 + outer(rep(1.5, half),   xn)
  mu_log[grad_genes[y_idx], ] <- 0.8 + outer(rep(1.5, n_grad - half), yn)

  # — KO target (VEGFA): expressed in Region_A and Region_C (simulating
  #   vascular endothelium in cortex + striatum)
  vegfa_signal <- (gaussian_blob(xn, yn, 0.25, 0.75, sigma = 0.22) +
                   gaussian_blob(xn, yn, 0.25, 0.25, sigma = 0.22)) * 2.5
  mu_log[ko_target, ] <- 0.8 + vegfa_signal

  # — GRN: direct positive targets co-expressed with hub
  for (g in direct_pos_names) {
    r    <- runif(1, 0.70, 0.85)   # target Pearson r with hub
    noise_sd <- sqrt(1 - r^2) * 0.5
    mu_log[g, ] <- r * mu_log[ko_target, ] +
                   rnorm(n_spots, 0, noise_sd) + 0.3
    mu_log[g, ] <- pmax(mu_log[g, ], 0.2)
  }

  # — GRN: direct negative targets (anti-correlated with hub)
  for (g in direct_neg_names) {
    r    <- runif(1, 0.40, 0.55)
    mu_log[g, ] <- 3.5 - r * mu_log[ko_target, ] +
                   rnorm(n_spots, 0, 0.3)
    mu_log[g, ] <- pmax(mu_log[g, ], 0.2)
  }

  # — GRN: indirect targets (correlated with average of direct positives)
  dp_mean <- colMeans(mu_log[direct_pos_names, ])
  for (g in indirect_names) {
    r    <- runif(1, 0.30, 0.50)
    noise_sd <- sqrt(1 - r^2) * 0.6
    mu_log[g, ] <- r * dp_mean + rnorm(n_spots, 0, noise_sd) + 0.4
    mu_log[g, ] <- pmax(mu_log[g, ], 0.2)
  }

  # ── 4. Convert log-mean to overdispersed counts ──────────────────────
  # Use negative binomial: mean = exp(mu_log), size = 5 (moderate dispersion)
  msg("Sampling negative-binomial counts ...")
  lambda  <- exp(mu_log)
  size_nb <- 5   # overdispersion; lower = more variable (NB → Poisson as → ∞)
  counts  <- matrix(
    rnbinom(n = n_genes * n_spots, mu = as.vector(lambda), size = size_nb),
    nrow = n_genes, ncol = n_spots,
    dimnames = list(all_genes, coords$spot_id)
  )
  counts_sp <- Matrix::Matrix(counts, sparse = TRUE)

  # ── 5. Create Seurat object ──────────────────────────────────────────
  msg("Creating Seurat object ...")
  seu <- CreateSeuratObject(
    counts   = counts_sp,
    assay    = "Spatial",
    project  = "SpatialKO_Simulator",
    min.cells   = 0,
    min.features = 0
  )

  # Store spatial coordinates + region labels in meta.data
  stopifnot(all(rownames(seu@meta.data) == coords$spot_id))
  seu@meta.data$x_coord <- coords$x
  seu@meta.data$y_coord <- coords$y
  seu@meta.data$region  <- regions

  # ── 6. Standard Seurat pre-processing ───────────────────────────────
  msg("Normalising (log-norm), finding variable features, scaling ...")

  seu <- NormalizeData(seu,
                       normalization.method = "LogNormalize",
                       scale.factor         = 1e4,
                       verbose              = FALSE)

  # Find variable features (exclude housekeeping; they are by design low-variance)
  seu <- FindVariableFeatures(seu,
                              selection.method = "vst",
                              nfeatures        = 200,
                              verbose          = FALSE)

  seu <- ScaleData(seu,
                   features = rownames(seu),
                   verbose  = FALSE)

  msg("Running PCA (50 PCs) ...")
  seu <- RunPCA(seu,
                features  = VariableFeatures(seu),
                npcs      = 50,
                verbose   = FALSE)

  msg("Running UMAP (dims 1-20) ...")
  seu <- RunUMAP(seu,
                 dims    = 1:20,
                 verbose = FALSE)

  msg("Finding neighbours & clusters ...")
  seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
  seu <- FindClusters(seu, resolution = 0.4, verbose = FALSE)

  # ── 7. Build GRN edge table ─────────────────────────────────────────
  grn <- dplyr::bind_rows(
    data.frame(from     = ko_target,
               to       = direct_pos_names,
               type     = "activation",
               strength = runif(length(direct_pos_names), 0.65, 0.85),
               tier     = 1L,
               stringsAsFactors = FALSE),
    data.frame(from     = ko_target,
               to       = direct_neg_names,
               type     = "repression",
               strength = -runif(length(direct_neg_names), 0.40, 0.55),
               tier     = 1L,
               stringsAsFactors = FALSE),
    data.frame(from     = rep(direct_pos_names,
                              length.out = length(indirect_names)),
               to       = indirect_names,
               type     = "activation",
               strength = runif(length(indirect_names), 0.30, 0.50),
               tier     = 2L,
               stringsAsFactors = FALSE)
  )

  # ── 8. Package results ──────────────────────────────────────────────
  msg("Done.  Seurat object has ",
      ncol(seu), " spots × ", nrow(seu), " genes.")

  list(
    seurat   = seu,
    coords   = coords,
    grn      = grn,
    metadata = list(
      n_rows      = n_rows,
      n_cols      = n_cols,
      n_spots     = n_spots,
      n_genes     = n_genes,
      ko_target   = ko_target,
      net_genes   = net_genes,
      seed        = seed,
      gene_groups = list(
        housekeeping   = hk_genes,
        region_A       = regA_genes,
        region_B       = regB_genes,
        region_C       = regC_genes,
        region_D       = regD_genes,
        gradient       = grad_genes,
        ko_network     = net_genes,
        background     = bg_genes
      )
    )
  )
}
