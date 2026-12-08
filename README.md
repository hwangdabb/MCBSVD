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
the hyperparameters and chain length of the simulation study.

```r
source("example/mcbsvd_wrappers.R")

# Simulated ZINB counts: 300 x 100, three true dimensions, average dropout
# probability 0.5 (half of the entries are structural zeros).
set.seed(1)
sim <- generate_zinb_data(n = 300, p = 100, K0 = 3, target_pi = 0.5)

# One chain with K = 8 candidate dimensions and the chain length of the
# simulation study (3,000 retained draws).
obj <- fit_mcbsvd(sim$Y, K = 8, niter = 60000, nburn = 30000, nthin = 10, seed = 1)
#>>> Completed 60000 iterations in 10m 44.68s (10.7447 ms per iteration, 1 threads).

print_mcbsvd(obj, truth = sim)
#>>> 3000 draws, 645 s on 1 thread(s)
#>>> selected dimensions (pip > 0.5): 3
#>>>
#>>>          pip    true    mean    sd    2.5%   97.5%      ess
#>>> d[1]   1.000 136.426 133.346 3.421 126.892 140.142  319.160
#>>> d[2]   1.000  83.809  80.914 3.071  75.134  87.409  378.350
#>>> d[3]   1.000  66.060  63.254 3.247  57.358  70.032  228.805
#>>> d[4]   0.053   0.000   0.282 1.472   0.000   5.115   65.130
#>>> d[5]   0.034   0.000   0.226 1.345   0.000   4.537   22.958
#>>> d[6]   0.001   0.000   0.002 0.082   0.000   0.000 3008.018
#>>> d[7]   0.000   0.000   0.001 0.035   0.000   0.000 3004.008
#>>> d[8]   0.000   0.000   0.000 0.000   0.000   0.000
#>>> U[1,1]         0.052   0.058 0.016   0.025   0.090  779.006
#>>> U[1,2]        -0.073  -0.051 0.024  -0.099  -0.002  336.469
#>>> U[1,3]        -0.046  -0.063 0.032  -0.127   0.004  445.592
#>>> V[1,1]         0.096   0.076 0.012   0.053   0.099   61.646
#>>> V[1,2]         0.177   0.179 0.026   0.130   0.228   13.849
#>>> V[1,3]        -0.224  -0.247 0.031  -0.305  -0.185   19.115
#>>> a[1]          -0.767  -0.739 0.263  -1.243  -0.198  420.241
#>>> b[1]           3.289   3.315 0.107   3.100   3.522   42.805
#>>> phi[1]         2.124   1.296 0.450   0.654   2.431 2274.107
#>>> beta0          0.017   0.114 0.036   0.042   0.183  355.151
#>>> beta_r        -1.000  -1.143 0.040  -1.217  -1.064  537.277
#>>> beta_c        -1.000  -1.056 0.038  -1.132  -0.983  400.928
#>>>
#>>> median ess over entries: U 464, V 286 (selected columns), a 332, b 104, phi 1905
#>>> acceptance: U 0.58, V 0.58 (target 0.574); d 0.19, a 0.24, b 0.24, phi 0.24 (target 0.234)

plot_mcbsvd(obj, truth = sim, file = "images/example_diag.png")
```

The posterior selects the three true dimensions. The table lists every
singular value, the first entry of each selected column of U and V and of a,
b and phi, and the dropout coefficients; the signs of the true U and V are
matched to the posterior. The run took about eleven minutes on one thread
(`OMP_NUM_THREADS=1`).

<img src="images/example_diag.png" width="100%" />

Traces of the log posterior, the number of selected dimensions, and the
selected singular values, with the posterior inclusion probabilities. True
values are in red; the blue lines are the posterior mean and 95% interval.

```r
plot_factors_mcbsvd(obj, truth = sim, file = "images/example_factors.png")
```

<img src="images/example_factors.png" width="100%" />

The singular vectors, U on the left and V on the right. The first two rows
trace the first entry of the first two selected columns, after the draws are
aligned to a common reference. The third row shows that every draw satisfies
the manifold constraints (unit norm, orthogonality and centering) to machine
precision, and the last row the geodesic distance between consecutive draws
of the first column. The trace plots in `mcbsvd/mcbsvd_plot.R` cover the
remaining parameters.

## Repository Layout

| Folder | Contents |
|---|---|
| `mcbsvd/` | MC-BSVD sampler (`mcbsvd.cpp`), posterior summaries (`mcbsvd_post.cpp`), utilities and diagnostic plots |
| `example/` | The example above |
| `scripts/simulation/` | Simulation fitting (`*_fit.R`) and reporting (`*_report.R`) scripts |
| `scripts/real_data/` | Preprocessing, model fitting, posterior summaries, and figures for the pancreatic islet data |
| `scripts/paths.R` | Paths relative to the repository root; sourced by every script |
| `scripts/reproduce.R` | Runs all reporting scripts |
| `data/` | Processed input for the real-data analysis and the PanglaoDB marker list |
| `images/` | Figures shown in this README |

All scripts are run from the repository root. Fitting scripts write their
results to `results/` and reporting scripts write figures and tables to
`output/`; both folders are created when the scripts run. The saved results
used in the paper are distributed with its supplementary material.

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

The real-data analysis (Figures 3-4, Figures S4-S5, Table S6) uses human
pancreas donor 1 of Baron et al. (2016), GEO GSE84133, sample GSM2230757.
Marker annotations are from `PanglaoDB_markers_27_Mar_2020.tsv`. After
preprocessing, the data contain 533 genes and 1,895 cells. The processed input
`data/realdata_input.RData` is included; to rerun the preprocessing, first
download the raw counts from GEO:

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

Each reporting script writes its figures and tables to `output/`. Once the
results of all fitting scripts exist, they can be run together:

```sh
Rscript --vanilla scripts/reproduce.R
```

Values quoted in the text are printed to the console when a reporting script
is run on its own.

## License

The code is released under the MIT License (see `LICENSE`). The raw counts
are from GEO (GSE84133) and the marker list from PanglaoDB; both remain
subject to the terms of their sources.
