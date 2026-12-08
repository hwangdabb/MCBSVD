# Example in README.md. Run from the repository root:
#   OMP_NUM_THREADS=1 Rscript --vanilla example/example.R

source("example/mcbsvd_wrappers.R")

# Simulated ZINB counts: 300 x 100, three true dimensions, about half of the
# zeros structural.
set.seed(1)
sim <- generate_zinb_data(n = 300, p = 100, K0 = 3, target_pi = 0.5)

# One chain with K = 8 candidate dimensions; 2,000 retained draws.
obj <- fit_mcbsvd(sim$Y, K = 8, niter = 30000, nburn = 10000, nthin = 10, seed = 1)

print_mcbsvd(obj)
plot_mcbsvd(obj, truth = sim, file = "images/example_diag.png")
plot_factors_mcbsvd(obj, truth = sim, file = "images/example_factors.png")
