[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

# Manifold-Constrained Bayesian SVD for Zero-Inflated Negative Binomial Models

Daeun Hwangbo, Ick Hoon Jin, and Min Jin Ha

This repository contains the R/C++ implementation of MC-BSVD and the code for
the simulation studies and the single-cell RNA sequencing application in
"Manifold-Constrained Bayesian SVD for Zero-Inflated Negative Binomial Models
with Application to Single-Cell RNA Sequencing Data"
<!-- TODO: link to the paper -->.
MC-BSVD models a count matrix with a zero-inflated negative binomial
likelihood whose log mean is a low-rank term UDV' plus row and column effects.
The singular vectors lie on centered Stiefel manifolds, and a spike-and-slab
prior on the singular values selects the rank. Posterior inference uses a
Fisher-preconditioned Metropolis-adjusted Langevin algorithm on the manifold
within a Gibbs sampler, implemented in C++ with Rcpp and OpenMP.

## Dependencies

R (>= 4.3) and a C++ compiler with OpenMP support. The sampler and the example
need

```r
install.packages(c("Rcpp", "RcppArmadillo", "RcppEigen", "mvtnorm", "clue",
                   "coda", "posterior", "pROC"))
```

The scripts for the paper also use

- Figures: ggplot2, patchwork, scales, png, ggrepel, cowplot, uwot.
- Real-data summaries: Matrix, RANN, igraph, plotly, htmlwidgets.
- Preprocessing: data.table, Matrix, Seurat.
- ZINB-WaVE comparison: zinbwave, SummarizedExperiment, BiocParallel (Bioconductor).

Simulations were run with R 4.3.1, Rcpp 1.0.14 and GCC 11.4 on Ubuntu 22.04.3;
the real-data fit and `scripts/reproduce.R` with R 4.5.1 on macOS. Font rendering
and UMAP coordinates can differ slightly across platforms.

## Installation

The code is not an R package; clone the repository and run scripts from its
root. The C++ sampler is compiled by `Rcpp::sourceCpp` on first use.

```sh
git clone https://github.com/hwangdabb/MCBSVD.git
cd MCBSVD
```

## Example

`example/example.R` simulates a 300 x 100 count matrix with three true
dimensions, fits MC-BSVD with K = 8 candidate dimensions, and summarizes the
posterior. The wrappers in `example/mcbsvd_wrappers.R` call the sampler with
the hyperparameters of the simulation study.

```r
source("example/mcbsvd_wrappers.R")

# Simulated ZINB counts: 300 x 100, three true dimensions, about half of the
# zeros structural.
set.seed(1)
sim <- generate_zinb_data(n = 300, p = 100, K0 = 3, target_pi = 0.5)
sim$d0
#>>> [1] 136.4  83.8  66.1

# One chain with K = 8 candidate dimensions; 2,000 retained draws.
obj <- fit_mcbsvd(sim$Y, K = 8, niter = 30000, nburn = 10000, nthin = 10, seed = 1)
#>>> Completed 30000 iterations in 5m 28.23s (10.9410 ms per iteration, 1 threads).

print_mcbsvd(obj)
#>>> 2000 draws, 328 s on 1 thread(s)
#>>> selected dimensions (pip > 0.5): 3
#>>>
#>>>          pip    mean    sd    2.5%   97.5%      ess
#>>> d[1]   1.000 133.041 3.160 127.535 139.737  272.396
#>>> d[2]   1.000  80.588 2.952  74.979  86.353  283.268
#>>> d[3]   1.000  63.893 3.181  57.827  70.070  183.535
#>>> d[4]   0.035   0.164 1.108   0.000   1.906  214.790
#>>> d[5]   0.013   0.046 0.478   0.000   0.000  411.262
#>>> d[6]   0.012   0.034 0.423   0.000   0.000  888.801
#>>> d[7]   0.000   0.003 0.143   0.000   0.000 2004.012
#>>> d[8]   0.000   0.000 0.000   0.000   0.000
#>>> beta0          0.118 0.036   0.042   0.184  302.128
#>>> beta_r        -1.140 0.038  -1.218  -1.069  355.333
#>>> beta_c        -1.060 0.036  -1.130  -0.988  356.551

plot_mcbsvd(obj, truth = sim, file = "images/example_diag.png")
```

<img src="images/example_diag.png" width="100%" />

The posterior selects the three true dimensions, and the 95% intervals of the
selected singular values contain the true values (red).

```r
plot_factors_mcbsvd(obj, truth = sim, file = "images/example_factors.png")
```

<img src="images/example_factors.png" width="100%" />

The first two rows trace one entry of each selected column of U and V, after
the draws are aligned to a common reference. The bottom row shows that every
draw satisfies the manifold constraints (unit norm, orthogonality and
centering) to machine precision, and the geodesic distance between
consecutive draws of the first column of U. The run took about five and a
half minutes on one thread (`OMP_NUM_THREADS=1`); the trace plots in
`mcbsvd/mcbsvd_plot.R` cover the remaining parameters.

## Repository Layout

| Folder | Contents |
|---|---|
| `mcbsvd/` | MC-BSVD sampler (`mcbsvd.cpp`), posterior summaries (`mcbsvd_post.cpp`), utilities and diagnostic plots |
| `example/` | The example above |
| `scripts/simulation/` | Simulation fitting (`*_fit.R`) and reporting (`*_report.R`) scripts |
| `scripts/real_data/` | Preprocessing, model fitting, posterior summaries, and figures for the pancreatic islet data |
| `scripts/paths.R` | Paths relative to the repository root; sourced by every script |
| `scripts/reproduce.R` | Runs the reporting scripts that produce the figures and tables of the paper |
| `data/` | Processed input for the real-data analysis and the PanglaoDB marker list |
| `images/` | Figures shown in this README |

All scripts are run from the repository root. Fitting scripts write to
`results/` and reporting scripts to `output/`; neither folder is part of the
repository. The saved results used in the paper are distributed with its
supplementary material.

## Simulation Studies and Real-Data Application

### Simulations

Numerical validation (Figure 1, Figure S1, Table S1):

```sh
Rscript --vanilla scripts/simulation/grid_fit.R
Rscript --vanilla scripts/simulation/uniform_fit.R
Rscript --vanilla scripts/simulation/grid_report.R
Rscript --vanilla scripts/simulation/uniform_report.R
```

Estimation (Figures S2-S3, Tables S3-S4), one configuration:

```sh
OMP_NUM_THREADS=1 Rscript --vanilla scripts/simulation/estimation_fit.R 300 100 0.5 100 1 0 1
Rscript --vanilla scripts/simulation/estimation_combine.R
Rscript --vanilla scripts/simulation/estimation_report.R
```

Arguments of `estimation_fit.R`: n p target_pi ndat nchain n_plot first_dat.
The study uses (n,p) = (300,100), (500,200), (700,300), (1000,500) and
target_pi = 0.3, 0.4, 0.5, 0.6, 0.7, with 100 datasets per configuration.
The reported runs were single-threaded; `OMP_NUM_THREADS` must be set before
R starts.

Multiple chains (Table S2), one configuration:

```sh
Rscript --vanilla scripts/simulation/multichain_fit.R 300 100 0.5 10 4 0 1
Rscript --vanilla scripts/simulation/multichain_report.R
```

Repeat for the four matrix sizes at target_pi = 0.5.

ZINB-WaVE comparison (Figure 2, Table S5), one configuration:

```sh
Rscript --vanilla scripts/simulation/zinbwave_fit.R 300 100 0.5 1 100
Rscript --vanilla scripts/simulation/zinbwave_report.R
Rscript --vanilla scripts/simulation/comparison_signal_recovery.R
```

Arguments of `zinbwave_fit.R`: n p target_pi first_dat ndat [output_directory].
It regenerates each dataset from the seed used by `estimation_fit.R` and checks
it against the saved MC-BSVD results, so the estimation results must exist.

### Real data

Human pancreas donor 1 of Baron et al. (2016), GEO GSE84133, sample
GSM2230757. Marker annotations are from `PanglaoDB_markers_27_Mar_2020.tsv`.
After preprocessing, the data contain 533 genes and 1,895 cells. The processed
input `data/realdata_input.RData` is included; to rerun the preprocessing,
first download the raw counts from GEO:

```sh
curl -o data/GSM2230757_human1_umifm_counts.csv.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230757/suppl/GSM2230757_human1_umifm_counts.csv.gz
```

MC-BSVD was fitted as a single chain with K = 100, 100,000 iterations,
burn-in 50,000 and thinning 25 (2,000 retained draws); 40 dimensions were
selected. A full fit takes several days.

```sh
Rscript --vanilla scripts/real_data/preprocess.R
OMP_NUM_THREADS=2 Rscript --vanilla scripts/real_data/fit.R full 1 100 1 2
Rscript --vanilla scripts/real_data/summarize.R
Rscript --vanilla scripts/real_data/figures.R
Rscript --vanilla scripts/real_data/cocluster_sensitivity.R
```

`fit.R` arguments: mode nchain K workers threads. The command above reproduces
the reported run (run index 5), saved as `results/real_data/mcbsvd_run.RData`.
With nchain > 1, `fit.R` also runs independent chains with run indices 6, 7,
..., saved as `mcbsvd_run_chain<index>.RData`, and `summarize.R` then reports
between-chain diagnostics; the reported estimates and figures still use the
first run. `cocluster_sensitivity.R` prints the distribution of the number of
Louvain clusters across draws and the Louvain seed sensitivity reported in the
paper.

The reported run used two OpenMP threads. Parallel updates draw from one
random-number stream per thread, so the draws depend on the thread count as
well as the seed. `OMP_NUM_THREADS` must be set before R starts: `fit.R` sets
it for forked workers (nchain > 1 with workers > 1), but a value set inside a
running R session does not change the thread count of that session.

`fit.R` stores its settings in `results/real_data/settings.rds`. If a run file
already exists it is loaded instead of refitted, and `fit.R` stops if it is
called with different settings. Start a new fit with an empty
`results/real_data/`: `figures.R` and `cocluster_sensitivity.R` reuse the
`main_*.rds` caches whenever they exist and do not check them against the run.

`preprocess.R` overwrites `data/realdata_input.RData`; `plot_preprocessing.R`
redraws Figure S4 from the saved preprocessing statistics.

### Figures and tables

With the results in place, the reporting scripts can be run together:

```sh
Rscript --vanilla scripts/reproduce.R
```

This does not rerun MCMC. It writes the nine figures to `output/figures/` and
the six supplementary tables (LaTeX rows) to `output/tables/`. Values quoted
in the text are printed to the console when a report script is run on its own.

| | File | Script |
|---|---|---|
| Figure 1 | `fig_main_sim_gridcheck.png` | `simulation/grid_report.R` |
| Figure 2 | `fig_main_sim_signal_recovery.png` | `simulation/comparison_signal_recovery.R` |
| Figure 3 | `fig_main_real_marker_signal.png` | `real_data/figures.R` |
| Figure 4 | `fig_main_real_coclustering.png` | `real_data/figures.R` |
| Figure S1 | `fig_supp_sim_prior_only.png` | `simulation/uniform_report.R` |
| Figure S2 | `fig_supp_sim_rank_selection.png` | `simulation/estimation_report.R` |
| Figure S3 | `fig_supp_sim_rank_pip.png` | `simulation/estimation_report.R` |
| Figure S4 | `fig_supp_prep_hvg.png` | `real_data/plot_preprocessing.R` |
| Figure S5 | `fig_supp_real_biplot_umap.png` | `real_data/figures.R` |
| Table S1 | `tab_supp_S1_uniform.tex` | `simulation/uniform_report.R` |
| Table S2 | `tab_supp_S2_multichain.tex` | `simulation/multichain_report.R` |
| Table S3 | `tab_supp_S3_estimation.tex` | `simulation/estimation_report.R` |
| Table S4 | `tab_supp_S4_additive.tex` | `simulation/estimation_report.R` |
| Table S5 | `tab_supp_S5_structural_zeros.tex` | `simulation/zinbwave_report.R` |
| Table S6 | `tab_supp_S6_markers.tex` | `real_data/figures.R` |

Script paths are relative to `scripts/`.

## License

The code is released under the MIT License (see `LICENSE`). The raw counts
are from GEO (GSE84133) and the marker list from PanglaoDB; both remain
subject to the terms of their sources.
