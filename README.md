# Spatial KO Simulator

A fully self-contained R pipeline that simulates the transcriptional and
spatial consequences of knocking out a single hub gene in a spatially-resolved
transcriptomics dataset (Seurat object).  Works with both **synthetic data**
(built-in generator) and **real 10x Visium** or similar data.

---

## Table of Contents
1. [Background & Motivation](#background--motivation)
2. [Repository Layout](#repository-layout)
3. [Quick Start](#quick-start)
4. [Simulation Biology](#simulation-biology)
5. [KO Models Explained](#ko-models-explained)
6. [Analysis Modules](#analysis-modules)
7. [Output Figures](#output-figures)
8. [Using Your Own Data](#using-your-own-data)
9. [Key Parameters](#key-parameters)
10. [Package Requirements](#package-requirements)
11. [Interpretation Guide](#interpretation-guide)

---

## Background & Motivation

Genetic knockout experiments are a cornerstone of functional genomics, yet
predicting their spatial consequences — *which tissue regions are most
disrupted? which spatially-patterned genes lose their structure?* — is rarely
modelled explicitly.

This pipeline addresses that gap by:

- Encoding known or inferred **gene regulatory network (GRN)** structure
  so that KO effects propagate realistically to downstream targets.
- Modelling **paracrine / diffusion effects**: secreted factors knocked
  out in one spot reduce signal in neighbouring spots through a spatial
  Gaussian kernel.
- Quantifying disruption with **spatial statistics** (Moran's I, LISA)
  rather than relying solely on expression fold-changes.

---

## Repository Layout

```
spatial_ko_simulator/
│
├── pipeline.R                 ← Master script — run this
│
├── R/
│   ├── 00_setup.R             ← Package installation checker
│   ├── 01_simulate_data.R     ← Synthetic Seurat object generator
│   ├── 02_ko_engine.R         ← KO simulation (3 models)
│   ├── 03_analysis.R          ← DE, Moran's I, SVG detection
│   └── 04_plots.R             ← All visualisation functions
│
└── output/                    ← All PDFs, CSVs, and RDS files go here
    ├── *.pdf                  (17+ figures)
    ├── de_results.csv
    ├── morans_results.csv
    ├── svg_wt.csv / svg_ko.csv
    ├── wt_seurat.rds
    └── ko_seurat.rds
```

---

## Quick Start

```r
# Step 1 — install dependencies (once)
source("R/00_setup.R")

# Step 2 — run the full pipeline
source("pipeline.R")
```

All figures are saved to `output/`.  The entire run (synthetic data,
400 spots, 300 genes) takes **2–5 minutes** on a standard laptop.

---

## Simulation Biology

### Synthetic tissue

The default data generator (`R/01_simulate_data.R`) creates a **20 × 20
hexagonal grid** (400 spots) representing a simplified brain section with
four tissue compartments:

| Region   | Analogue          | Location      |
|----------|-------------------|---------------|
| Region_A | Cortex            | Top-left      |
| Region_B | Hippocampus       | Top-right     |
| Region_C | Striatum          | Bottom-left   |
| Region_D | Thalamus          | Bottom-right  |

Each region expresses 20 marker genes at elevated levels (modelled as
Gaussian activation centred on the quadrant).  Expression values are
sampled from a **negative-binomial distribution** (size = 5) to match
the overdispersion typical of single-cell / spatial RNA-seq count data.

### Gene catalogue (300 genes)

| Category          | Count | Description                               |
|-------------------|-------|-------------------------------------------|
| Housekeeping      | 50    | Low-variance, uniformly expressed         |
| Region markers    | 80    | 20 per tissue region                      |
| Gradient genes    | 20    | Linear expression along x or y axis       |
| KO network        | 30    | Hub gene + 29 regulated targets (see GRN) |
| Background        | 120   | Poisson noise                             |

### Gene Regulatory Network (GRN)

The hub gene **VEGFA** acts as a master regulator:

```
VEGFA ──(+)──► 10 direct positive targets   (KDR, FLT1, NRP1, …)
         ├──(−)──► 5  direct negative targets  (THBS1, PEDF, NOTCH1, …)
         └── via tier-1 positives:
                  ──(+)──► 14 indirect targets (CDH5, PECAM1, TEK, …)
```

Tier-1 edge weights: |r| = 0.70–0.85 (activation) or 0.40–0.55 (repression).
Tier-2 edge weights: |r| = 0.30–0.50.

---

## KO Models Explained

### Model 1: Direct KO (`model = "direct"`)

The target gene expression is set to **exactly zero** in all spots.
No secondary effects are modelled.  This is the minimum-assumption baseline.

```
VEGFA_count[all spots] = 0
```

**When to use:** as a null comparison; when no GRN information is available.

---

### Model 2: GRN Propagation (`model = "grn"`)

The KO perturbation propagates through the regulatory network:

```
ΔExpr(hub)     = −μ_hub(spot)                     [complete abolition]
ΔExpr(tier-1)  = −weight_i × ΔExpr(hub) × 0.80   [80 % propagation]
ΔExpr(tier-2)  = weight_j × ΔExpr(tier-1_parent) × 0.45
```

Positive weights = activation (KO reduces expression of target).
Negative weights = repression (KO de-represses target → expression increases).

**When to use:** when a GRN is available (e.g., inferred from CellChat,
NicheNet, SCENIC, or literature).

---

### Model 3: Spatial Diffusion (`model = "spatial"`)

Applied on top of Model 2.  The GRN-induced expression delta is smoothed
across the tissue using a row-normalised Gaussian spatial weight matrix **W**:

```
W[i,j]  = exp(−d(i,j)² / 2σ²) / Σⱼ W[i,j]       [σ = 1.8 grid units]
Δ_smooth[gene, spot_i] += α × Σⱼ W[i,j] × Δ_GRN[gene, spot_j]
```

where α = 0.35 (diffusion strength).  Spots far from VEGFA-expressing
regions are partially protected; spots adjacent to high-expressing areas
inherit a dampened version of the KO signal.

**When to use:** for secreted factors (cytokines, morphogens, growth
factors) where loss of signal is expected to propagate beyond the KO cell.

---

## Analysis Modules

### A — Differential Expression (`R/03_analysis.R: run_de_analysis`)

- **Test:** Paired Wilcoxon signed-rank (spot i WT vs spot i KO)
- **Correction:** Benjamini-Hochberg FDR
- **Effect size:** Rank-biserial correlation *r*
- **Threshold:** |log₂FC| > 0.5 and FDR < 0.05
- **Output:** `output/de_results.csv`

### B — Spatial Autocorrelation (`run_spatial_autocorr`)

**Global Moran's I** for each gene in WT and KO:

```
I = (n/S₀) × (z'Wz) / (z'z)
```

where z = mean-centred expression, W = spatial weight matrix,
S₀ = sum of all weights.

- I ≈ +1 → strong positive spatial clustering
- I ≈ −1 → regular spatial dispersion
- I ≈ 0  → spatial randomness

A **loss of Moran's I** in the KO object for a gene means the KO has
destroyed the spatial patterning of that gene.

**Local Moran's I (LISA)** assigns each spot to a quadrant:

| Quadrant | Interpretation                  |
|----------|---------------------------------|
| HH       | High expression cluster         |
| LL       | Low expression cluster          |
| HL       | High outlier in low region      |
| LH       | Low outlier in high region      |

### C — Spatially Variable Genes (`run_svg_detection`)

Genes are called spatially variable if their Moran's I exceeds the
distribution under 199 random spatial permutations (empirical FDR < 0.05).

Comparing SVG lists between WT and KO identifies genes whose spatial
patterns are **eliminated or created** by the knockout.

---

## Output Figures

| File                          | Content                                              |
|-------------------------------|------------------------------------------------------|
| `01_tissue_map.pdf`           | Spots coloured by tissue region                      |
| `02_ko_spatial_hub.pdf`       | WT vs KO spatial expression — hub gene (side-by-side)|
| `03_ko_delta_map_hub.pdf`     | Δ expression map for hub gene (KO − WT)              |
| `03b_ko_delta_map_total.pdf`  | Total Δ library size per spot                        |
| `04_volcano.pdf`              | Volcano plot — all genes KO vs WT                    |
| `05_ma_plot.pdf`              | MA plot — mean expression vs log₂FC                 |
| `06_morans_comparison.pdf`    | Moran's I bar chart WT vs KO (top genes by ΔI)       |
| `07_morans_scatter_wt.pdf`    | Moran scatter — hub gene, WT                         |
| `08_morans_scatter_ko.pdf`    | Moran scatter — hub gene, KO                         |
| `09_lisa_wt.pdf`              | LISA quadrant map — hub gene, WT                     |
| `10_lisa_ko.pdf`              | LISA quadrant map — hub gene, KO                     |
| `11_grn_network.pdf`          | Directed GRN graph, nodes coloured by log₂FC         |
| `12_umap_region.pdf`          | UMAP coloured by region — WT vs KO                   |
| `12b_umap_hub_gene.pdf`       | UMAP coloured by hub gene — WT vs KO                 |
| `13_expression_heatmap.pdf`   | Network genes × spots heatmap (z-scored)             |
| `14_region_heatmap.pdf`       | Region-average heatmap — WT vs KO                    |
| `15_dotplot.pdf`              | Dot plot: % expressed + avg expr per region          |
| `16_summary_panel.pdf`        | 6-panel overview figure (publication-ready)          |
| `17_spatial_change_panel.pdf` | Hub + top 3 downstream: full spatial comparison      |

CSV tables:

| File                  | Content                                              |
|-----------------------|------------------------------------------------------|
| `de_results.csv`      | Full DE table (log₂FC, p-value, FDR, effect size)   |
| `morans_results.csv`  | Moran's I per gene: WT, KO, ΔI                       |
| `svg_wt.csv`          | SVG test results — WT                               |
| `svg_ko.csv`          | SVG test results — KO                               |

---

## Using Your Own Data

1. Set `USE_REAL_DATA <- TRUE` in `pipeline.R`.
2. Set `YOUR_SEURAT_RDS <- "path/to/your.rds"`.
3. Ensure your Seurat object has:
   - Assay `"Spatial"` with a `"data"` (log-normalised) layer.
   - `meta.data` columns `x_coord` and `y_coord` (numeric spatial
     coordinates).  If absent, the pipeline auto-extracts from the
     Visium image coordinates.
   - Optional: `meta.data$region` for region-level summaries.
4. Set `KO_TARGET` to any gene present in the object.
5. With real data and no GRN, the pipeline automatically falls back to
   `model = "direct"`.  To enable GRN propagation, supply a data.frame
   matching the `grn` format (columns: `from`, `to`, `type`, `strength`,
   `tier`) and assign it to `sim_data$grn`.

---

## Key Parameters

Edit the `PARAMETERS` block at the top of `pipeline.R`:

| Parameter          | Default      | Description                              |
|--------------------|--------------|------------------------------------------|
| `USE_REAL_DATA`    | `FALSE`      | Use your own Seurat RDS?                 |
| `YOUR_SEURAT_RDS`  | —            | Path to real data RDS                   |
| `KO_TARGET`        | `"VEGFA"`    | Gene to knock out                        |
| `KO_MODEL`         | `"spatial"`  | `"direct"` / `"grn"` / `"spatial"`      |
| `OUTPUT_DIR`       | `"output"`   | Where to save figures and tables         |
| `SEED`             | `42`         | Random seed for reproducibility          |
| `N_ROWS` / `N_COLS`| `20` / `20`  | Grid size for synthetic data             |
| `SAVE_RDS`         | `TRUE`       | Save WT and KO Seurat objects as RDS?    |

---

## Package Requirements

| Package       | Version  | Role                                   |
|---------------|----------|----------------------------------------|
| Seurat        | ≥ 4.0    | Seurat object, normalisation, UMAP     |
| SeuratObject  | ≥ 4.0    | S4 class infrastructure                |
| Matrix        | ≥ 1.5    | Sparse matrices                        |
| ggplot2       | ≥ 3.4    | All base plots                         |
| patchwork     | ≥ 1.1    | Combining plots                        |
| ggrepel       | ≥ 0.9    | Non-overlapping text labels            |
| viridis       | ≥ 0.6    | Perceptually-uniform colour scales     |
| RColorBrewer  | ≥ 1.1    | Diverging colour palettes              |
| pheatmap      | ≥ 1.0    | Clustered heatmaps                     |
| igraph        | ≥ 1.4    | Graph data structure                   |
| ggraph        | ≥ 2.1    | Network visualisation                  |
| dplyr         | ≥ 1.1    | Data manipulation                      |
| tidyr         | ≥ 1.3    | Data reshaping                         |
| tibble        | ≥ 3.2    | Modern data frames                     |
| scales        | ≥ 1.2    | Axis formatting                        |

Run `source("R/00_setup.R")` to install any missing packages automatically.

---

## Interpretation Guide

### What a large |ΔI| (Moran's I change) means

A large **decrease** in Moran's I for a downstream gene after KO means the
knockout has dissolved the spatial clustering of that gene — the tissue can
no longer maintain a localised expression domain for it.

A large **increase** in Moran's I can occur for repression targets: removing
the repressor allows those genes to now cluster in the same spatial domain
previously occupied by the hub.

### Reading the GRN network plot (Fig 11)

- **Node fill colour:** log₂FC — red nodes are up-regulated in KO, blue
  nodes are down-regulated.
- **Edge colour:** red = activation, blue = repression.
- **Edge width:** proportional to regulatory strength |weight|.
- The **hub node** (VEGFA) is plotted larger; expect it to be dark blue
  (strong down-regulation, since it is zeroed out).

### Reading the Moran scatter plot (Figs 7–8)

The **slope of the regression line = Moran's I**.  In the WT plot you
should see a positive slope for VEGFA (spatially clustered).  In the KO
plot the slope should collapse toward zero (spatially random, because all
values are 0).  For de-repressed targets, the slope may *increase* in the
KO.

### LISA quadrant maps (Figs 9–10)

HH (red) spots are high-expression clusters — these should disappear for
the hub and its positive targets after KO.  Appearance of new HH clusters
for a repression target confirms de-repression in the previously-suppressed
spatial domain.
