# MC-BSVD data generation, initialization, posterior alignment, and diagnostics.
# Sourced by the fitting and summary scripts. Y has genes in rows and cells in columns.
# R draw arrays use draw x row x component; C++ summary calls reorder these axes.

suppressPackageStartupMessages({
  library(mvtnorm)
  library(clue)
  library(coda)
  library(posterior)
  library(pROC)
})

# ------------------------------------------------------------
# Basic helpers
# ------------------------------------------------------------

# Orthogonal factor of the polar decomposition of M.
# Applied to a posterior mean of U or V, this is the extrinsic Frechet mean
# on the semi-orthogonal manifold with respect to the Frobenius distance.
polar_factor <- function(M){
  sv <- svd(M)
  sv$u %*% t(sv$v)
}

# Number of dimensions accounting for a given share of the squared spectrum.
eff_dim <- function(sv, thr, eps = 1e-12){
  e <- sv^2
  tot <- sum(e)
  if(tot < eps) return(0L)
  as.integer(which(cumsum(e) / tot >= thr)[1])
}

# ------------------------------------------------------------
# Dropout covariates
#   x_row: standardized log mean of the library-size-normalized counts
#   x_col: standardized log library size
# ------------------------------------------------------------
make_covariates <- function(Y){
  lib  <- pmax(colSums(Y), 1)
  Ynrm <- sweep(Y, 2, lib, "/")
  list(x_row = as.numeric(scale(log(rowMeans(Ynrm) + 1e-8))),
       x_col = as.numeric(scale(log(lib))))
}

# ------------------------------------------------------------
# Data generation, Supplementary Material, Data Generation
# ------------------------------------------------------------
generate_zinb_data <- function(n, p, K0, target_pi, tau = 1, beta_r = -1, beta_c = -1){
  
  # factor matrices on the centered semi-orthogonal manifolds
  mu0 <- rep(1 / sqrt(K0), K0)
  draw_factor <- function(m){
    B <- matrix(0, m, K0)
    for(i in seq_len(m)){
      B[i, ] <- if(runif(1) < 0.5) rmvnorm(1,  mu0, diag(0.1^2, K0))
      else                rmvnorm(1, -mu0, diag(0.1^2, K0))
    }
    qr.Q(qr(cbind(1, B)))[, 2:(K0 + 1), drop = FALSE]
  }
  U0 <- draw_factor(n); V0 <- draw_factor(p)
  
  # singular values: relative sizes, then overall scale so that
  # sum(d^2) / (np) = tau^2
  rho <- abs(rnorm(K0, 2, 1)); rho <- rho / sqrt(sum(rho^2))
  d0  <- tau * sqrt(n * p) * rho
  ord <- order(d0, decreasing = TRUE)
  d0  <- d0[ord]
  U0  <- U0[, ord, drop = FALSE]; V0 <- V0[, ord, drop = FALSE]
  M0  <- U0 %*% diag(d0, K0, K0) %*% t(V0)
  
  # additive effects and dispersions
  a0     <- rnorm(n, 0, 1)
  b0     <- rnorm(p, 0, 1.5)
  phi0   <- rlnorm(n, meanlog = 0, sdlog = 0.5)
  mu_mat <- exp(M0 + outer(a0, b0, "+"))
  
  # preliminary counts, before dropout
  Y0 <- matrix(rnbinom(n * p, mu = as.vector(mu_mat), size = rep(phi0, p)), n, p)
  
  # Dropout covariates computed from the pre-dropout counts Y0.
  cov0 <- make_covariates(Y0)
  
  # calibrate beta0 so that the average dropout probability is target_pi
  base  <- outer(beta_r * cov0$x_row, beta_c * cov0$x_col, "+")
  beta0 <- uniroot(function(z) mean(plogis(z + base)) - target_pi,
                   lower = -20, upper = 20)$root
  pi_mat <- plogis(beta0 + base)
  
  W0 <- matrix(rbinom(n * p, 1, as.vector(pi_mat)), n, p)
  Y  <- (1 - W0) * Y0
  
  list(Y = Y, Y0 = Y0, M0 = M0, U0 = U0, V0 = V0, d0 = d0,
       a0 = a0, b0 = b0, phi0 = phi0, W0 = W0, pi_mat = pi_mat,
       beta0 = beta0, beta_r = beta_r, beta_c = beta_c,
       x_row0 = cov0$x_row, x_col0 = cov0$x_col,
       struct_zero_prop = mean(W0 == 1),
       total_zero_prop  = mean(Y == 0))
}

# ------------------------------------------------------------
# Initialization, Supplementary Material, Parameter Initialization
#   Uses the observed counts alone, with independent perturbations so
#   that chains start apart. Z_k = 1 for all k, hence d_tilde = diag(D).
# ------------------------------------------------------------
get_init_values <- function(Y, K, chain_id = 1, noise_scale = 0.1, n_svd_iter = 5){
  set.seed(chain_id * 42)
  n <- nrow(Y); p <- ncol(Y)
  
  O    <- (Y > 0) * 1
  Ytil <- log1p(Y)
  ybar <- sum(O * Ytil) / sum(O)
  
  # additive effects, centered twice because O is unbalanced
  a_hat <- rowSums(O * Ytil) / pmax(rowSums(O), 1) - ybar
  b_hat <- colSums(O * Ytil) / pmax(colSums(O), 1) - ybar
  a_hat <- a_hat - mean(a_hat); b_hat <- b_hat - mean(b_hat)
  a_init <- a_hat + rnorm(n, 0, noise_scale * sd(a_hat)); a_init <- a_init - mean(a_init)
  b_init <- b_hat + rnorm(p, 0, noise_scale * sd(b_hat)); b_init <- b_init - mean(b_init)
  
  # residual matrix, filled in by truncated SVD imputation
  R_obs  <- O * (Ytil - ybar - outer(a_init, rep(1, p)) - outer(rep(1, n), b_init))
  R_fill <- R_obs
  for(it in seq_len(n_svd_iter)){
    sv <- svd(R_fill, nu = K, nv = K)
    R_fill <- R_obs + (1 - O) * (sv$u %*% diag(sv$d[1:K], K, K) %*% t(sv$v))
  }
  sv <- svd(R_fill, nu = K, nv = K)
  
  # project onto the centered semi-orthogonal manifolds
  U_pert <- sv$u + matrix(rnorm(n * K, 0, noise_scale / sqrt(n)), n, K)
  V_pert <- sv$v + matrix(rnorm(p * K, 0, noise_scale / sqrt(p)), p, K)
  U_init <- qr.Q(qr(cbind(rep(1, n), U_pert)))[, 2:(K + 1), drop = FALSE]
  V_init <- qr.Q(qr(cbind(rep(1, p), V_pert)))[, 2:(K + 1), drop = FALSE]
  
  d_raw  <- diag(t(U_init) %*% R_fill %*% V_init)
  V_init <- sweep(V_init, 2, sign(d_raw + 1e-300), "*")
  d_vec  <- pmax(abs(d_raw), 1e-6) * exp(rnorm(K, 0, noise_scale))
  
  ord    <- order(d_vec, decreasing = TRUE)
  d_vec  <- d_vec[ord]
  U_init <- U_init[, ord, drop = FALSE]
  V_init <- V_init[, ord, drop = FALSE]
  
  # dispersions by method of moments on the positive counts
  phi_init <- numeric(n)
  for(i in seq_len(n)){
    yi <- Y[i, ][Y[i, ] > 0]
    if(length(yi) >= 5){
      m <- mean(yi); v <- var(yi)
      phi_init[i] <- if(is.finite(v) && v > m + 1e-8) max(m^2 / (v - m), 1e-2) else 50
    } else phi_init[i] <- 5
  }
  phi_init <- pmax(phi_init * exp(rnorm(n, 0, 0.1)), 1e-3)
  
  # dropout coefficients; the covariates are standardized, so beta0 is the
  # dropout logit at the average gene and cell
  zbar  <- mean(Y == 0)
  beta0 <- max(min(qlogis(min(max(zbar / 2, 1e-4), 1 - 1e-4)), 5), -5)
  
  list(U = U_init, V = V_init, D = diag(d_vec, K, K), d_tilde = d_vec,
       a = a_init, b = b_init, phi = phi_init,
       beta0 = beta0, beta_r = rnorm(1, 0, 0.1), beta_c = rnorm(1, 0, 0.1))
}

# ------------------------------------------------------------
# Posterior alignment and point estimates
#   Draws are aligned to the highest log-posterior draw by a signed
#   permutation, then dimensions are ordered by selection probability.
#   M is identified without alignment and is averaged directly.
#   Point estimates for U and V are extrinsic Frechet means.
# ------------------------------------------------------------
post_process <- function(fit){
  U <- fit$draws$U; V <- fit$draws$V
  D <- fit$draws$D; Z <- fit$draws$Z
  Dt <- fit$draws$d_tilde
  nsamp <- dim(U)[1]; n <- dim(U)[2]; p <- dim(V)[2]; K <- dim(U)[3]
  
  # K = 1 leaves a vector when a slice is taken, so every slice is kept
  # two-dimensional explicitly
  slab <- function(A, s) matrix(A[s, , , drop = FALSE], nrow = dim(A)[2])
  
  ref <- which.max(fit$draws$logpost)
  U0 <- slab(U, ref); V0 <- slab(V, ref)
  
  for(s in seq_len(nsamp)){
    Us <- slab(U, s); Vs <- slab(V, s)
    C    <- abs(t(U0) %*% Us + t(V0) %*% Vs)
    perm <- as.integer(clue::solve_LSAP(C, maximum = TRUE))
    sgn  <- sign(diag(t(U0) %*% Us[, perm, drop = FALSE] +
                        t(V0) %*% Vs[, perm, drop = FALSE]))
    sgn[sgn == 0] <- 1
    U[s, , ] <- Us[, perm, drop = FALSE] %*% diag(sgn, K, K)
    V[s, , ] <- Vs[, perm, drop = FALSE] %*% diag(sgn, K, K)
    D[s, ] <- D[s, perm]; Z[s, ] <- Z[s, perm]; Dt[s, ] <- Dt[s, perm]
  }
  
  sel <- colMeans(Z)
  ord <- order(sel, colMeans(D), decreasing = TRUE)
  U <- U[, , ord, drop = FALSE]; V <- V[, , ord, drop = FALSE]
  D <- D[, ord, drop = FALSE]; Z <- Z[, ord, drop = FALSE]
  Dt <- Dt[, ord, drop = FALSE]
  sel <- sel[ord]
  
  list(U = U, V = V, D = D, Z = Z, d_tilde = Dt, Z_all_raw = fit$draws$Z_all,
       U_hat = polar_factor(apply(U, c(2,3), mean)),
       V_hat = polar_factor(apply(V, c(2,3), mean)),
       d_hat = colMeans(D), sel = sel, ord = ord, K_hat = sum(sel > 0.5))
}

# ------------------------------------------------------------
# Posterior mean, relative error, and entry-wise coverage over every entry,
# for M and for the additive part a_i + b_j. The draws at a subset of entries
# are returned for the effective sample sizes.
# ------------------------------------------------------------
summarize_post <- function(pp, fit, sim, level = 0.95,
                           ncol_block = 20, n_ess = 5000, seed = 1){
  posterior_summaries(
    U_cube = aperm(pp$U, c(2, 3, 1)),
    V_cube = aperm(pp$V, c(2, 3, 1)),
    D_mat  = pp$D, M0 = sim$M0,
    a_mat  = fit$draws$a, b_mat = fit$draws$b,
    a0     = sim$a0, b0 = sim$b0,
    level  = level, ncol_block = ncol_block, n_ess = n_ess, seed = seed)
}

# Squared relative error, ||est - true||_F^2 / ||true||_F^2
# Note the squares: this is not ||.||_F / ||.||_F.
rel_err <- function(est, true){
  stopifnot(length(est) == length(true))
  sum((est - true)^2) / max(sum(true^2), 1e-12)
}

# ------------------------------------------------------------
# Evaluation against the truth, simulation performance experiments
#   mm holds the summaries of M and of the additive part a_i + b_j, computed
#   over every entry by summarize_post; the remaining parameters are cheap
#   enough to handle directly.
# ------------------------------------------------------------
evaluate_fit <- function(fit, pp, sim, cov, mm, level = 0.95){
  n <- nrow(sim$Y); p <- ncol(sim$Y); K <- ncol(pp$D)
  nsamp <- dim(pp$U)[1]
  a_lo <- (1 - level) / 2; a_hi <- 1 - a_lo
  
  # singular values, with the truth padded to length K so that a selected rank
  # different from K0 is reflected rather than hidden
  K0    <- length(sim$d0)
  d_pad <- c(sim$d0, rep(0, K - K0))
  rel_D <- rel_err(pp$d_hat, d_pad)
  
  cover <- function(draws, truth){
    ci <- t(apply(draws, 2, quantile, probs = c(a_lo, a_hi), type = 8))
    mean(truth >= ci[, 1] & truth <= ci[, 2])
  }
  cover1 <- function(draws, truth){
    ci <- quantile(as.numeric(draws), c(a_lo, a_hi), type = 8, names = FALSE)
    truth >= ci[1] && truth <= ci[2]
  }
  cp_beta <- c(beta0  = cover1(fit$draws$beta0,  sim$beta0),
               beta_r = cover1(fit$draws$beta_r, sim$beta_r),
               beta_c = cover1(fit$draws$beta_c, sim$beta_c))
  
  # dropout component, restricted to the observed zeros: a positive count
  # determines w_ij, so including those entries would inflate the AUC with
  # cases that require no inference
  zero_idx <- which(sim$Y == 0)
  w_obs    <- sim$W0[zero_idx]
  
  rc <- arrayInd(zero_idx, dim(sim$Y))
  ri <- rc[, 1]; ci <- rc[, 2]

  # posterior probability that each observed zero is structural,
  #   q_ij = Pr(w_ij = 1 | y_ij = 0, Theta) = pi_ij / {pi_ij + (1 - pi_ij) f_NB(0; mu_ij, phi_i)},
  q_zero <- fit$W_prob[zero_idx]
  
  # oracle: the same quantity at the true mu, phi and pi, which is the Bayes
  # rule for w_ij given y_ij = 0
  eta0    <- sim$M0[zero_idx] + sim$a0[ri] + sim$b0[ci]
  phi0    <- sim$phi0[ri]
  lognb0  <- phi0 * (log(phi0) - log(phi0 + exp(eta0)))
  pi0     <- sim$pi_mat[zero_idx]
  q_oracle <- 1 / (1 + exp(log1p(-pi0) - log(pi0) + lognb0))
  
  brier_model  <- mean((q_zero   - w_obs)^2)
  brier_oracle <- mean((q_oracle - w_obs)^2)
  
  auc_model <- auc_oracle <- NA_real_
  if(length(unique(w_obs)) == 2){
    auc_model  <- as.numeric(pROC::auc(pROC::roc(w_obs, q_zero,   levels = c(0, 1), direction = "<", quiet = TRUE)))
    auc_oracle <- as.numeric(pROC::auc(pROC::roc(w_obs, q_oracle, levels = c(0, 1), direction = "<", quiet = TRUE)))
  }
  auc_ratio <- if(is.finite(auc_oracle) && auc_oracle > 0.5) (auc_model - 0.5) / (auc_oracle - 0.5) else NA_real_
  
  list(
    K_hat = pp$K_hat, K0 = K0, correct = (pp$K_hat == K0),
    rel_M   = mm$rel_M,
    rel_D   = rel_D,
    rel_a   = rel_err(colMeans(fit$draws$a),   sim$a0),
    rel_b   = rel_err(colMeans(fit$draws$b),   sim$b0),
    rel_ab  = mm$rel_AB,
    rel_phi = rel_err(colMeans(fit$draws$phi), sim$phi0),
    cp_M    = mm$cp_M,
    cp_a    = cover(fit$draws$a,   sim$a0),
    cp_b    = cover(fit$draws$b,   sim$b0),
    cp_ab   = mm$cp_AB,
    cp_phi  = cover(fit$draws$phi, sim$phi0),
    cp_beta = cp_beta,
    beta    = c(beta0  = mean(fit$draws$beta0),
                beta_r = mean(fit$draws$beta_r),
                beta_c = mean(fit$draws$beta_c)),
    beta_true = c(sim$beta0, sim$beta_r, sim$beta_c),
    auc_model = auc_model, auc_oracle = auc_oracle, auc_ratio = auc_ratio,
    brier_model = brier_model, brier_oracle = brier_oracle
  )
}

# Rank-normalized bulk effective sample size (Vehtari et al., 2021), computed
# on identifiable quantities only; see ess_summary below.
ess_1d  <- function(x) posterior::ess_bulk(as.matrix(x))  # x: (niter, nchain=1)
ess_mat <- function(X) apply(X, 2, ess_1d)

# ------------------------------------------------------------
# Effective sample sizes of the signal and model parameters.
# Computed on entries of M rather than on the columns of U and V,
# which are identified only up to sign and permutation.
# ------------------------------------------------------------
ess_summary <- function(pp, fit, mm){
  rt <- fit$setting$runtime_sec
  
  summarize <- function(x){
    v <- as.numeric(x); v <- v[is.finite(v)]
    if(!length(v)) return(c(min=NA, median=NA, mean=NA, max=NA, per_sec=NA))
    c(min = min(v), median = median(v), mean = mean(v), max = max(v),
      per_sec = if(is.finite(rt) && rt > 0) median(v) / rt else NA)
  }
  blank <- c(min=NA, median=NA, mean=NA, max=NA, per_sec=NA)
  
  act <- which(pp$sel > 0.5)
  
  rbind(
    M       = summarize(ess_mat(mm$M_ess)),
    D       = if(length(act)) summarize(ess_mat(pp$D[, act, drop = FALSE])) else blank,
    d_tilde = if(length(act)) summarize(ess_mat(pp$d_tilde[, act, drop = FALSE])) else blank,
    a       = summarize(ess_mat(fit$draws$a)),
    b       = summarize(ess_mat(fit$draws$b)),
    phi     = summarize(ess_mat(fit$draws$phi)),
    beta0   = summarize(ess_1d(fit$draws$beta0)),
    betar   = summarize(ess_1d(fit$draws$beta_r)),
    betac   = summarize(ess_1d(fit$draws$beta_c)),
    logpost = summarize(ess_1d(fit$draws$logpost))
  )
}

# ------------------------------------------------------------
# Rank-normalized split R-hat and bulk ESS across independent chains.
# fits: list of MCBSVD outputs, one per chain, all with the same dimensions.
# ------------------------------------------------------------
rhat_summary <- function(fits, block = 25){
  ns <- dim(fits[[1]]$draws$U)[1]
  n  <- dim(fits[[1]]$draws$U)[2]
  p  <- dim(fits[[1]]$draws$V)[2]
  K  <- dim(fits[[1]]$draws$U)[3]
  nc <- length(fits)
  stopifnot(length(unique(vapply(fits, function(f) dim(f$draws$U)[1], integer(1)))) == 1L,
            length(unique(vapply(fits, function(f) dim(f$draws$U)[3], integer(1)))) == 1L)
  
  rh <- function(mats)
    vapply(seq_len(ncol(mats[[1]])),
           function(q) posterior::rhat(vapply(mats, function(m) m[, q], numeric(ns))),
           numeric(1))
  es <- function(mats)
    vapply(seq_len(ncol(mats[[1]])),
           function(q) posterior::ess_bulk(vapply(mats, function(m) m[, q], numeric(ns))),
           numeric(1))
  
  # U D, formed once per chain: ns x n x K
  UD <- lapply(fits, function(f){
    A <- f$draws$U
    for(k in seq_len(K)) A[, , k] <- A[, , k] * f$draws$D[, k]
    A
  })
  
  M_rhat <- matrix(NA_real_, n, p)
  M_ess  <- matrix(NA_real_, n, p)
  for(j0 in seq(1, p, by = block)){ # j0 =  1, 26, 51, ...
    j1 <- min(j0 + block - 1, p)    # j1 = 25, 50, 75, ...
    jj <- j0:j1
    
    # draws of M[, jj] for every chain, as a list of ns x (n * nb) matrices
    Mb <- lapply(seq_len(nc), function(cc){
      Vc  <- fits[[cc]]$draws$V[, jj, , drop = FALSE]
      out <- matrix(0, ns, n * length(jj))
      for(s in seq_len(ns))
        out[s, ] <- as.vector(matrix(UD[[cc]][s, , ], n, K) %*% t(matrix(Vc[s, , ], length(jj), K)))
      out
    })
    
    M_rhat[, jj] <- matrix(rh(Mb), n, length(jj))
    M_ess[,  jj] <- matrix(es(Mb), n, length(jj))
  }
  
  d       <- lapply(fits, function(f) t(apply(f$draws$D, 1, sort, decreasing = TRUE)))
  a       <- lapply(fits, function(f) f$draws$a)
  b       <- lapply(fits, function(f) f$draws$b)
  phi     <- lapply(fits, function(f) f$draws$phi)
  beta0   <- lapply(fits, function(f) as.matrix(f$draws$beta0))
  beta_r  <- lapply(fits, function(f) as.matrix(f$draws$beta_r))
  beta_c  <- lapply(fits, function(f) as.matrix(f$draws$beta_c))
  K_sum   <- lapply(fits, function(f) as.matrix(rowSums(f$draws$Z)))
  logpost <- lapply(fits, function(f) as.matrix(f$draws$logpost))
  
  list(
    rhat = list(M = M_rhat, a = rh(a), b = rh(b), phi = rh(phi), d = rh(d),
                beta0 = rh(beta0), beta_r = rh(beta_r), beta_c = rh(beta_c),
                K_sum = rh(K_sum), logpost = rh(logpost)),
    ess  = list(M = M_ess, a = es(a), b = es(b), phi = es(phi), d = es(d),
                beta0 = es(beta0), beta_r = es(beta_r), beta_c = es(beta_c),
                K_sum = es(K_sum), logpost = es(logpost)),
    K_hat = vapply(fits, function(f) sum(colMeans(f$draws$Z) > 0.5), numeric(1))
  )
}