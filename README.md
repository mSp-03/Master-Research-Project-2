# Multi-Omics Integration Benchmark Suite

This repository contains the R codebase and written report for a master's research project evaluating multi-omics data integration algorithms across synthetic generative data worlds and varying levels of assumption violation.

---

## Overview

Multi-omics integration methods rely on distinct statistical assumptions (e.g., orthogonality, sparsity, non-negativity, or supervised class separation). This benchmark systematically evaluates **home-turf advantage** and cross-world generalization by testing each algorithm on synthetic datasets generated under its own native assumptions as well as under competing generative models.

### Evaluated Algorithms
1. **JIVE** (*Joint and Individual Variation Explained* — `r.jive`)
2. **MOFA / MOFA2** (*Multi-Omics Factor Analysis* — variational Bayes approximation & `MOFA2`)
3. **DIABLO** (*Data Integration Analysis for Biomarker discovery using Latent cOmponents* — `mixOmics`)
4. **Joint NMF** (*Joint Non-Negative Matrix Factorization* — multiplicative updates)
5. **iCluster+** (*Integrative Clustering* — `iClusterPlus`)

---

## Repository Structure

```text
├── code/
│   ├── Experiment1_v4.R    # Latent subspace recovery benchmark (RV2 & permutation tests)
│   ├── Experiment2_v9.R    # Cross-grid clustering benchmark across 3 noise scenarios (ARI & NMI)
│   └── Experiment3_v3.R    # Unified final benchmark combining RV2, ARI, and NMI metrics
└── README.md
```

---

## Script Descriptions

### 1. `Experiment1_v4.R` — Latent Subspace Recovery (`RV2`)
* **Objective:** Evaluates how accurately each of the 5 algorithms recovers ground-truth latent factor matrices ($Z$) across 5 generative data worlds (`JIVE`, `MOFA`, `DIABLO`, `JointNMF`, `iCluster`).
* **Design:** Compares **Easy** (weak assumption violation) vs. **Hard** (strong assumption violation, e.g., $15^\circ$ subspace misalignment, factor leakage, or batch offsets) variants across `N_SEEDS = 10` random seeds.
* **Metrics & Outputs:** Computes bias-corrected `RV2` coefficients, empirical permutation $p$-values (`N_PERM = 99`), and `ARI` for `iCluster+`. Generates `rv2_heatmap_v3.png`, `home_advantage_v3.png`, and `ari_icluster_v3.png`.

### 2. `Experiment2_v9.R` — Cross-Grid Clustering Benchmark (`ARI` & `NMI`)
* **Objective:** Evaluates sample clustering accuracy across 4 generative data worlds (`JIVE_data`, `DIABLO_data`, `JointNMF_data`, `iCluster_data`) under 3 progressive difficulty regimes: **Friendly**, **Intermediate**, and **Challenging**.
* **Design:** Runs `Joint NMF`, `DIABLO` (supervised `block.splsda` on home turf; unsupervised `block.pls` off-diagonal), `JIVE`, and `iCluster+` across `N_SEEDS = 15` (`N_SEEDS_ICLUSTER = 5` due to MCMC cost).
* **Metrics & Outputs:** Computes Adjusted Rand Index (`ARI`) and Normalized Mutual Information (`NMI`). Exports CSV summaries, heatmaps, boxplots, and a compiled Excel workbook (`v9_Cross_Grid_Benchmark.xlsx`).

### 3. `Experiment3_v3.R` — Unified Final Benchmark (`RV2`, `ARI`, & `NMI`)
* **Objective:** Combines the latent-space recovery metrics of Experiment 1 with the multi-scenario clustering evaluation of Experiment 2 into a single unified pipeline across all **5 algorithms** and **5 generative worlds**.
* **Design:** Evaluates **Friendly**, **Intermediate**, and **Challenging** scenarios (including $45^\circ$ orthogonality violation, 50% cross-view factor leakage, and 30% batch effects) with optional Gaussian copula within-view noise (`USE_COPULA`) and full Python-backed `MOFA2` (`USE_MOFA2`).
* **Metrics & Outputs:** Outputs `RV2`, permutation $p$-values, `ARI`, and `NMI` across all cells, saving high-resolution plots (`benchmark_final_*.png`), CSV tables, and a master Excel workbook (`Master_Final_Benchmark.xlsx`).

---

## Installation & Requirements

All scripts are written in **R** (tested on R $\ge$ 4.2). Install the required CRAN and Bioconductor packages before running:

```r
# CRAN packages
install.packages(c(
  "r.jive", "MatrixCorrelation", "mclust", "aricode",
  "ggplot2", "reshape2", "dplyr", "tidyr", "openxlsx"
))

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("mixOmics", "iClusterPlus"))
```

### Optional: Full `MOFA2` Backend
By default, `Experiment1_v4.R` and `Experiment3_v3.R` use a pure-R variational Bayes approximation (`run_mofa_approx()`). To use the full `MOFA2` package (`USE_MOFA2 <- TRUE`), install:

```r
BiocManager::install("MOFA2")
reticulate::py_install("mofapy2", pip = TRUE)
```

---

## Usage

1. Clone or download this repository and set your working directory to the `code/` folder.
2. Adjust global configuration flags at the top of any script if desired (e.g., `N_SEEDS`, `USE_COPULA`, `USE_MOFA2`).
3. Run an experiment from R or the terminal:

```bash
Rscript Experiment3_v3.R
```

*Note: Because `iClusterPlus` performs MCMC sampling across multiple seeds and scenarios, full runs of `Experiment2_v9.R` and `Experiment3_v3.R` may take several minutes to complete.*
