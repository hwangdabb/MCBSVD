# Number of Louvain clusters across draws and sensitivity to the Louvain seed
# (main text, cell co-clustering; Supplementary Material, Additional Results).
# Run from the repository root after figures.R, which creates main_cocluster.rds.
# Reads posterior draws from mcbsvd_run.RData; prints results to the console only.

rm(list = ls())
source("scripts/paths.R")
suppressPackageStartupMessages(library(Matrix))

cc <- readRDS(file.path(PATHS$real, "main_cocluster.rds"))   # parts (S x n), P, best
parts <- cc$parts; P <- cc$P
S <- nrow(parts); n <- ncol(parts)

# Clusters with at least ten cells in each posterior draw.
n_clust <- apply(parts, 1, function(cl) sum(tabulate(cl) >= 10))
cat("Clusters with at least ten cells, number of draws:\n"); print(table(n_clust))
cat(sprintf("Draws with ten clusters: %.1f%% | representative partition: %d clusters\n",
            100 * mean(n_clust == 10), sum(tabulate(cc$best) >= 10)))

# Same SNN graph and Louvain clustering as in figures.R.
KNN <- 20
louvain <- function(E, seed){
  nn <- RANN::nn2(E, k = KNN)$nn.idx
  A  <- sparseMatrix(i = rep(seq_len(n), KNN), j = as.vector(nn), x = 1, dims = c(n, n))
  J  <- tcrossprod(A); J@x <- J@x / (2 * KNN - J@x)
  J@x[J@x < 1/15] <- 0; diag(J) <- 0; J <- drop0(J)
  g  <- igraph::graph_from_adjacency_matrix(J, mode = "undirected", weighted = TRUE, diag = FALSE)
  set.seed(seed); as.integer(igraph::membership(igraph::cluster_louvain(g, resolution = 1)))
}
co_cluster <- function(cl){ Z <- outer(cl, seq_len(max(cl)), "==") * 1; tcrossprod(Z) }
pair_var <- function(Q){ q <- Q[upper.tri(Q)]; mean(q * (1 - q)) }

# Five evenly spaced draws, each clustered with 100 seeds for a fixed embedding.
e <- new.env(); load(file.path(PATHS$real, "mcbsvd_run.RData"), envir = e)
V <- e$fit$draws$V; D <- e$fit$draws$D; rm(e); invisible(gc())
stopifnot(nrow(D) == S, dim(V)[2] == n)
seed_draws <- round(seq(1, S, length.out = 5))
n_seed <- 100
var_seed <- sapply(seed_draws, function(s){
  E <- sweep(V[s, , ], 2, sqrt(D[s, ]), "*")[, D[s, ] > 0, drop = FALSE]
  Q <- matrix(0, n, n)
  for(r in seq_len(n_seed)) Q <- Q + co_cluster(louvain(E, r))
  pair_var(Q / n_seed)
})

cat("\nMean of q(1 - q) over distinct cell pairs\n")
print(data.frame(draw = seed_draws, seed_only = round(var_seed, 4)), row.names = FALSE)
cat(sprintf("Seed only, average over the five draws: %.4f\n", mean(var_seed)))
cat(sprintf("Posterior draws and seeds, %d partitions: %.4f\n", S, pair_var(P)))
