# =============================================================================
# R/00_setup.R
# Package Installation and Environment Setup
# =============================================================================
#
# PURPOSE:
#   Checks for and installs all packages required by the spatial KO simulator
#   pipeline. Run this script once before executing pipeline.R.
#
# PACKAGE INVENTORY:
#   Core biology  : Seurat, SeuratObject, Matrix
#   Data wrangling: dplyr, tidyr, tibble, purrr, reshape2
#   Visualisation : ggplot2, patchwork, ggrepel, viridis, RColorBrewer,
#                   pheatmap, ggraph, igraph
#   Spatial stats : spdep (Moran's I, LISA)
#   Misc utilities: scales, glue, progress
#
# USAGE:
#   source("R/00_setup.R")
#   # or from the command line:
#   # Rscript R/00_setup.R
# =============================================================================

cat("============================================================\n")
cat("  Spatial KO Simulator — dependency check\n")
cat("============================================================\n\n")

# ── 1. CRAN packages ─────────────────────────────────────────────────────────

cran_pkgs <- c(
  # Seurat ecosystem
  "Seurat",
  "SeuratObject",
  "Matrix",

  # Data manipulation
  "dplyr",
  "tidyr",
  "tibble",
  "purrr",
  "reshape2",

  # Visualisation
  "ggplot2",
  "patchwork",
  "ggrepel",
  "viridis",
  "RColorBrewer",
  "pheatmap",
  "scales",
  "gridExtra",
  "cowplot",

  # Network / graph
  "igraph",
  "ggraph",

  # Spatial statistics
  "spdep",

  # Utilities
  "glue",
  "progress"
)

install_if_missing <- function(pkgs, installer = install.packages,
                               repos = "https://cloud.r-project.org") {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) == 0L) {
    cat("  All", length(pkgs), "CRAN packages already installed.\n")
    return(invisible(NULL))
  }
  cat("  Installing", length(missing), "missing package(s):",
      paste(missing, collapse = ", "), "\n")
  installer(missing, repos = repos, quiet = TRUE,
             dependencies = TRUE)
}

install_if_missing(cran_pkgs)

# ── 2. Bioconductor packages (optional, for pathway enrichment) ────────────

bioc_pkgs <- c("BiocManager", "limma", "edgeR")   # lightweight & commonly available

bioc_missing <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1),
                                   quietly = TRUE)]

if (length(bioc_missing) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org",
                     quiet = TRUE)
  message("  Installing Bioconductor packages: ",
          paste(bioc_missing, collapse = ", "))
  BiocManager::install(bioc_missing, ask = FALSE, update = FALSE)
}

# ── 3. Verify critical packages load cleanly ──────────────────────────────

critical <- c("Seurat", "ggplot2", "dplyr", "Matrix", "patchwork")

ok <- vapply(critical, function(p) {
  tryCatch({ library(p, character.only = TRUE); TRUE },
           error = function(e) FALSE)
}, logical(1))

if (all(ok)) {
  cat("\n  [OK] All critical packages loaded successfully.\n")
} else {
  failed <- names(ok)[!ok]
  stop("  [FAIL] Could not load: ", paste(failed, collapse = ", "),
       "\n  Please install manually and re-run.")
}

# ── 4. Print session info for reproducibility ─────────────────────────────

cat("\n  R version : ", R.version$version.string, "\n")
cat("  Seurat    : ", as.character(packageVersion("Seurat")), "\n")
cat("  ggplot2   : ", as.character(packageVersion("ggplot2")), "\n")
cat("\n  Run pipeline.R to start the simulation.\n\n")
