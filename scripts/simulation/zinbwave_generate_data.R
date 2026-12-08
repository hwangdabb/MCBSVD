# Regenerate the paired simulation data using the MC-BSVD seeds and design.
# Sourced by zinbwave_fit.R, which checks the regenerated truth against the saved blocks.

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

