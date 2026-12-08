// MC-BSVD sampler with constrained, Fisher-preconditioned column updates.
// Compiled via Rcpp::sourceCpp() by the fitting scripts; MCBSVD() returns draws and diagnostics.

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
// [[Rcpp::depends(RcppEigen)]]
// [[Rcpp::plugins(openmp)]]

#include <RcppArmadillo.h>
#include <omp.h>
#include <random>
#include <cmath>
#include <chrono>
#include <iostream>
#include <iomanip>
#include <sstream>

using namespace arma;
using namespace Rcpp;


//////////////////////////////////
//////// Helper Functions ////////
//////////////////////////////////

// Format a duration in seconds as h/m/s, dropping the leading units when zero.
inline std::string format_elapsed(double total_sec){
  long   hours   = static_cast<long>(total_sec / 3600.0);
  double rem     = total_sec - hours * 3600.0;
  long   minutes = static_cast<long>(rem / 60.0);
  double seconds = rem - minutes * 60.0;

  // guard against rounding pushing seconds to 60
  if(seconds >= 59.995){ seconds = 0.0; minutes += 1; }
  if(minutes >= 60){ minutes -= 60; hours += 1; }

  std::ostringstream out;
  out << std::fixed << std::setprecision(2);
  if(hours > 0){
    out << hours << "h " << std::setw(2) << std::setfill('0') << minutes << "m "
        << std::setw(5) << std::setfill('0') << seconds << "s";
  } else if(minutes > 0){
    out << minutes << "m " << std::setw(5) << std::setfill('0') << seconds << "s";
  } else {
    out << seconds << "s";
  }
  return out.str();
}

// Robbins-Monro style revision of a log-scale proposal parameter from the
// acceptance rate observed over one adaptation batch. Applied only during
// burn-in, after which the scale is held fixed.
inline void adapt_scale(double& scale, double acc, double att, double target, double gain, double lo, double hi){
  if(att <= 0.0 || scale <= 0.0) return;
  double ls = std::log(scale) + 0.5 * gain * (acc / att - target);
  ls = std::min(std::max(ls, lo), hi);
  scale = std::exp(ls);
}

// min(1, r) from a log acceptance ratio. The adaptation counters accumulate
// this rather than the accept indicator, as in the definition of the batch
// acceptance rate in Andrieu and Thoms (2008, Sec. 4.2.1).
inline double acc_prob(double log_ratio){
  return std::isfinite(log_ratio) ? std::exp(std::min(0.0, log_ratio)) : 0.0;
}

// log(exp(a) + exp(b)),
// computed by factoring out the larger exponent so that neither exp() call can overflow
inline double logsumexp2(double a, double b){
  if(a == b) return a + std::log(2);           // also covers a = b = -inf
  const double m = std::max(a, b);
  if(!std::isfinite(m)) return m;              // both -inf, or one +inf
  return m + std::log1p(std::exp(-std::abs(a - b)));
}

// log of the logistic function, log{1 / (1 + exp(-x))},
// evaluated on whichever branch keeps the exponent negative
inline double log_sigmoid(double x){
  return (x >= 0.0) ? -std::log1p(std::exp(-x)) : x - std::log1p(std::exp(x));
}

// log f_NB(y; mu, phi) up to terms not involving mu, with eta = log mu.
// log_phi = log(phi) supplied by the caller so that it is not recomputed inside the inner loop.
inline double lognb_eta(double y, double phi, double log_phi, double eta){
  return y * eta - (phi + y) * logsumexp2(log_phi, eta);
}

// Full log f_NB(y; mu, phi), dropping only -log Gamma(y+1).
// The caller supplies log_phi and lgam_phi = log Gamma(phi), both constant within a row.
inline double lognb_full(double y, double phi, double log_phi, double lgam_phi, double eta){
  return std::lgamma(y + phi) - lgam_phi + phi * log_phi + y * eta - (phi + y) * logsumexp2(log_phi, eta);
}

// -------------------------------------------------------------------------------------------------------------------
// Gradient and diagonal expected Fisher information for the factor column u_k, evaluated at u_k + shift/d_k. 
// The shift enters the linear predictor as shift_i * v_jk, so passing a zero vector evaluates at the current state. 
// When the shift is nonzero the routine also returns the log-likelihood difference relative to the current state, 
// accumulated entry by entry so that two large sums are never subtracted.
// -------------------------------------------------------------------------------------------------------------------
inline double grad_fisher_u(const arma::mat& Y, const arma::mat& W_mat, const arma::mat& UDV,
                            const arma::vec& a_vec, const arma::vec& b_vec,
                            const arma::vec& phi_vec, const arma::vec& log_phi_vec,
                            const arma::vec& v_k, double d_k, const arma::vec& shift,
                            arma::vec& g, arma::vec& Gd){
  const int n = Y.n_rows;
  const int p = Y.n_cols;
  double diff = 0.0;

  #pragma omp parallel for reduction(+:diff) schedule(static)
  for(int i = 0; i < n; i++){
    const double phi_i   = phi_vec(i);
    const double log_phi = log_phi_vec(i);
    const double a_i     = a_vec(i);
    const double s_i     = shift(i);                      // d_k * (u_new - u_old)

    double gs = 0.0, fs = 0.0, ds = 0.0;
    for(int j = 0; j < p; j++){
      if(W_mat(i,j) == 1) continue;
      const double y    = Y(i,j);
      const double v_jk = v_k(j);
      const double sh   = s_i * v_jk;                     // d_k * (u_new - u_old) * v_jk
      const double eta  = UDV(i,j) + a_i + b_vec(j) + sh; // eta_new
      const double ld    = logsumexp2(log_phi, eta);      // log(phi + mu)
      const double ratio = std::exp(eta - ld);            // mu / (phi + mu)

      gs += (y - (y + phi_i) * ratio) * v_jk;
      fs += phi_i * ratio * v_jk * v_jk;
      if(sh != 0.0) ds += (y * eta - (phi_i + y) * ld) - lognb_eta(y, phi_i, log_phi, eta - sh);
    }
    g(i)  = d_k * gs;
    Gd(i) = d_k * d_k * fs;
    diff += ds;
  }
  return diff;
}

// ---------------------------------------------------------------------------
// Counterpart of grad_fisher_u for the factor column v_k, with the roles of the
// two indices exchanged. The shift enters the linear predictor as
// u_ik * shift_j, and the loop runs over columns so that the entries of g and
// Gd are written without conflict.
// ---------------------------------------------------------------------------
inline double grad_fisher_v(const arma::mat& Y, const arma::mat& W_mat, const arma::mat& UDV,
                            const arma::vec& a_vec, const arma::vec& b_vec,
                            const arma::vec& phi_vec, const arma::vec& log_phi_vec,
                            const arma::vec& u_k, double d_k, const arma::vec& shift,
                            arma::vec& g, arma::vec& Gd){
  const int n = Y.n_rows;
  const int p = Y.n_cols;
  double diff = 0.0;

  #pragma omp parallel for reduction(+:diff) schedule(static)
  for(int j = 0; j < p; j++){
    const double b_j = b_vec(j);
    const double s_j = shift(j);

    double gs = 0.0, fs = 0.0, ds = 0.0;
    for(int i = 0; i < n; i++){
      if(W_mat(i,j) == 1) continue;
      const double y       = Y(i,j);
      const double phi_i   = phi_vec(i);
      const double log_phi = log_phi_vec(i);
      const double u_ik    = u_k(i);
      const double sh      = u_ik * s_j;
      const double eta     = UDV(i,j) + a_vec(i) + b_j + sh;
      const double ld      = logsumexp2(log_phi, eta);
      const double ratio   = std::exp(eta - ld);          // mu / (phi + mu)

      gs += (y - (y + phi_i) * ratio) * u_ik;
      fs += phi_i * ratio * u_ik * u_ik;
      if(sh != 0.0) ds += (y * eta - (phi_i + y) * ld) - lognb_eta(y, phi_i, log_phi, eta - sh);
    }
    g(j)  = d_k * gs;
    Gd(j) = d_k * d_k * fs;
    diff += ds;
  }
  return diff;
}

// ---------------------------------------------------------------------------
// The three routines below implement the basis-free form in Supplementary Material, Basis-Free Implementation of the Column Update.
// X = [U, 1_n / sqrt(n)] is orthonormal by the constraints on U, and
// [X, F_k] is an n x n orthogonal matrix whose second block spans the tangent
// space T_k. Every quantity the proposal needs follows from Psi = X' Omega^{-1} X,
// of order K+1, so neither B_k nor N_k is ever formed.
// ---------------------------------------------------------------------------

// Psi = X' Omega^{-1} X and its lower Cholesky factor, with Omega diagonal.
inline void build_psi(const arma::mat& X, const arma::vec& omega, arma::mat& L){
  arma::mat Xs = X;
  Xs.each_col() /= omega;
  arma::mat Psi = X.t() * Xs;
  // X' Omega^{-1} X is symmetric, but the product is not exactly so in floating point; symmetrize before factorizing
  Psi = 0.5 * (Psi + Psi.t());
  if(!arma::chol(L, Psi, "lower")){
    Rcpp::stop("Cholesky of Psi failed; the Fisher information is singular. "
                 "Increase lambda.");
  }
}

// Sigma v, with Sigma = Omega^{-1} - Omega^{-1} X Psi^{-1} X' Omega^{-1}.
// Sigma satisfies X' Sigma = 0, so the result lies in T_k with no further
// projection, and Sigma = F_k (F_k' Omega F_k)^{-1} F_k' exactly.
inline arma::vec apply_sigma(const arma::mat& X, const arma::vec& omega,
                             const arma::mat& L, const arma::vec& v){
    const arma::vec w = v / omega;
    arma::vec c = arma::solve(arma::trimatl(L), X.t() * w);
    c = arma::solve(arma::trimatu(L.t()), c);
    arma::vec res = w - (X * c) / omega;
    res -= X * (X.t() * res);
    return res;
}

// A draw with covariance Sigma, from zeta ~ N(0, I_n): set y = Omega^{-1/2} zeta
// and remove its component along Omega^{-1} X, which leaves X' xi = 0 and
// Cov(xi) = Sigma.
inline arma::vec sample_tangent(const arma::mat& X, const arma::vec& omega,
                                const arma::mat& L, const arma::vec& zeta){
    const arma::vec y = zeta / arma::sqrt(omega);
    arma::vec c = arma::solve(arma::trimatl(L), X.t() * y);
    c = arma::solve(arma::trimatu(L.t()), c);
    arma::vec res = y - (X * c) / omega;
    res -= X * (X.t() * res);
    return res;
}

// Log density of the tangent-space Gaussian proposal, evaluated at t in R^n.
// The quadratic form reduces to a weighted sum since t - m lies in T_k
// (Supplementary Material, Basis-Free Implementation of the Column Update), and log det(F_k' Omega F_k) = log det Omega + log det Psi.
inline double log_q_tangent(const arma::vec& t, const arma::vec& m,
                            const arma::vec& omega, const arma::mat& L,
                            double eps, int df){
  double quad = 0.0;
  for(arma::uword i = 0; i < t.n_elem; i++){
    const double r = t(i) - m(i);
    quad += omega(i) * r * r;
  }
  quad /= (eps * eps);
  const double logdet = arma::accu(arma::log(omega)) + 2.0 * arma::accu(arma::log(L.diag()));
  return -0.5 * (quad - logdet + (double)df * std::log(eps * eps));
}

// ---------------------------------------------------------------------------
// Log posterior with the dropout indicators W integrated out and terms constant in the parameters dropped.
//
// Collapsing W gives, entry by entry,
//   y_ij = 0 : log{ pi_ij + (1 - pi_ij) f_NB(0; mu_ij, phi_i) }
//   y_ij > 0 : log(1 - pi_ij) + log f_NB(y_ij; mu_ij, phi_i)
// which is the ZINB mass function. 
// ---------------------------------------------------------------------------
inline double log_posterior(const arma::mat& Y, const arma::mat& UDV,
                           const arma::vec& a_vec, const arma::vec& b_vec, const arma::vec& phi_vec,
                           double beta0, double beta_r, double beta_c,
                           const arma::vec& x_row, const arma::vec& x_col,
                           const arma::vec& d_tilde_vec, const arma::vec& z_vec,
                           const arma::vec& nu_vec, const arma::vec& theta_vec,
                           double pr_a_s2, double pr_b_s2, double pr_phi_mu, double pr_phi_s2,
                           double pr_beta0_s2, double pr_beta_s2,
                           double pr_d_c, double pr_nu_gamma, double pr_nu_kappa){

  const int n = Y.n_rows;
  const int p = Y.n_cols;
  const int K = d_tilde_vec.n_elem;

  //---------------------------------------------
  // ZINB log-likelihood, summed over all entries
  //---------------------------------------------
  double loglik = 0.0;

  #pragma omp parallel for reduction(+:loglik) schedule(static)
  for(int i = 0; i < n; i++){
    const double phi_i    = phi_vec(i);
    const double log_phi  = std::log(phi_i);
    const double lgam_phi = std::lgamma(phi_i);
    const double a_i      = a_vec(i);
    const double br_i     = beta_r * x_row(i);

    double row_sum = 0.0;
    for(int j = 0; j < p; j++){
      const double y     = Y(i,j);
      const double eta   = UDV(i,j) + a_i + b_vec(j);        // log mu_ij
      const double logit = beta0 + br_i + beta_c * x_col(j);

      const double log_nb = lognb_full(y, phi_i, log_phi, lgam_phi, eta);

      if(y > 0.0){
        row_sum += log_sigmoid(-logit) + log_nb;
      } else {
        row_sum += logsumexp2(log_sigmoid(logit), log_sigmoid(-logit) + log_nb);
      }
    }
    loglik += row_sum;
  }

  //--------------
  // Prior terms
  //--------------
  double logprior = 0.0;

  // additive effects and dispersions; the dispersion prior is written as a density in log phi_i
  for(int i = 0; i < n; i++){
    logprior -= 0.5 * a_vec(i) * a_vec(i) / pr_a_s2;
    const double lphi = std::log(phi_vec(i));
    logprior -= 0.5 * (lphi - pr_phi_mu) * (lphi - pr_phi_mu) / pr_phi_s2;
  }
  for(int j = 0; j < p; j++){
    logprior -= 0.5 * b_vec(j) * b_vec(j) / pr_b_s2;
  }

  // dropout coefficients
  logprior -= 0.5 * beta0  * beta0  / pr_beta0_s2;
  logprior -= 0.5 * beta_r * beta_r / pr_beta_s2;
  logprior -= 0.5 * beta_c * beta_c / pr_beta_s2;

  // Spike-and-slab block after integrating out the scale: exponential slab
  // with mean pr_d_c, Bernoulli inclusion, and stick-breaking weights.
  for(int k = 0; k < K; k++){
    logprior -= d_tilde_vec(k) / pr_d_c;
    const double th = theta_vec(k);
    logprior += (z_vec(k) == 1.0) ? std::log(th) : std::log1p(-th);

    logprior += (pr_nu_gamma - 1.0) * std::log(nu_vec(k));
    if(k == 0) logprior += pr_nu_kappa * std::log1p(-nu_vec(k));
  }

  return loglik + logprior;
}

// Log-likelihood contribution of the dropout indicators under a proposed set of coefficients, relative to the current set.
// All indicators involve pi_ij, so the sum runs over all (i,j).
//
//   sum_ij { w_ij log pi_ij + (1 - w_ij) log(1 - pi_ij) }
//
// evaluated at (b0_new, br_new, bc_new) minus the same at (b0_old, br_old, bc_old).
// Only one of the three coefficients differs in any single call.
inline double dropout_loglik_diff(const arma::mat& W_mat, const arma::vec& x_row, const arma::vec& x_col,
                                  double b0_old, double br_old, double bc_old,
                                  double b0_new, double br_new, double bc_new){
  const int n = W_mat.n_rows;
  const int p = W_mat.n_cols;
  double diff = 0.0;

  #pragma omp parallel for reduction(+:diff) schedule(static)
  for(int i = 0; i < n; i++){
    const double row_old = b0_old + br_old * x_row(i);
    const double row_new = b0_new + br_new * x_row(i);

    double row_sum = 0.0;
    for(int j = 0; j < p; j++){
      const double logit_old = row_old + bc_old * x_col(j);        // logit_pi_old
      const double logit_new = row_new + bc_new * x_col(j);        // logit_pi_new
      row_sum += (W_mat(i,j) == 1.0) ? (log_sigmoid(logit_new)  - log_sigmoid(logit_old)) 
                                     : (log_sigmoid(-logit_new) - log_sigmoid(-logit_old));
    }
    diff += row_sum;
  }
  return diff;
}


/////////////////////////////////
//////// Main Function //////////
/////////////////////////////////
// Manifold-Constrained Bayesian SVD for ZINB counts (MC-BSVD)
//
//   y_ij | w_ij ~ (1 - w_ij) * NB(mu_ij, phi_i) + w_ij * delta_0
//   log mu_ij   = [U D V']_ij + a_i + b_j
//   logit pi_ij = beta0 + beta_r * x_row_i + beta_c * x_col_j
//
// Y is n x p (rows = genes, columns = cells), matching the manuscript.
//
// Main argument groups:
//   factor columns   u_eps, v_eps are Langevin step sizes; lambda is the Fisher ridge
//   singular values  d_k = Z_k * d_tilde_k, updated through d_jump
//   SS-IBP           nu_1 ~ Be(gamma, kappa+1) and nu_q ~ Be(gamma, 1) for q >= 2
//   slab mean        pr_d_c = c; the marginal slab is exponential with mean c
//   dropout          beta0, beta_r, beta_c are shared scalars; x_row and x_col are fixed
//   additive effects a_vec, b_vec
//   dispersions      log phi_i ~ N(pr_phi_mu, pr_phi_s2)
//   adaptation       scales adapt until adapt_iter <= nburn; warmup_iter holds Z at one
// [[Rcpp::export]]
Rcpp::List MCBSVD(const arma::mat& Y,
                  arma::mat U, arma::mat V, arma::mat D, arma::vec d_tilde,
                  int K, int niter, int nburn, int nthin, int nprint,
                  int warmup_iter, int adapt_iter, int seed,
                  double u_eps, double v_eps, double lambda,
                  double d_jump,
                  double pr_nu0, double pr_nu_gamma, double pr_nu_kappa, double nu_jump,
                  double beta0, double pr_beta0_s2, double beta0_jump,
                  double beta_r, double beta_r_jump, const arma::vec& x_row,
                  double beta_c, double beta_c_jump, const arma::vec& x_col,
                  double pr_beta_s2, double pr_d_c,
                  arma::vec a_vec, double pr_a_s2, double a_jump,
                  arma::vec b_vec, double pr_b_s2, double b_jump,
                  arma::vec phi_vec, double pr_phi_mu, double pr_phi_s2, double phi_jump,
                  bool adapt, double target_acc_uv, double target_acc_rw, int adapt_batch,
                  bool precondition, bool fix_rank, bool prior_only){
    
    auto start_time = std::chrono::high_resolution_clock::now();

    //=====================
    // Argument validation
    //=====================
    if(warmup_iter > nburn) Rcpp::stop("warmup_iter must not exceed nburn.");
    if(adapt_iter  > nburn) Rcpp::stop("adapt_iter must not exceed nburn.");
    if(nthin <= 0 || niter <= nburn) Rcpp::stop("Require nthin > 0 and niter > nburn.");
    if(adapt && adapt_batch <= 0) Rcpp::stop("adapt_batch must be positive when adapt = true.");
    if((int)d_tilde.n_elem != K) Rcpp::stop("d_tilde must have length K.");
    if(d_tilde.min() <= 0.0)     Rcpp::stop("d_tilde must be strictly positive.");

    const int adapt_stop = adapt ? adapt_iter : 0;   // no adaptation when adapt = false

    // Declare Variables
    int iter, k;
    int samp = 0;
    const int nsamp = (niter - nburn) / nthin;

    // Setup Dimensions
    const int n = Y.n_rows;   // n : genes
    const int p = Y.n_cols;   // p : cells

    if((int)x_row.n_elem != n) Rcpp::stop("x_row must have length nrow(Y).");
    if((int)x_col.n_elem != p) Rcpp::stop("x_col must have length ncol(Y).");
    if(n < K + 2 || p < K + 2) Rcpp::stop("Require min(n, p) >= K + 2.");

    //========================
    // Initialize Parameters
    //========================
    arma::mat U_mat = U;
    arma::mat V_mat = V;
    arma::mat D_mat = D;
    arma::vec d_tilde_vec = d_tilde;

    arma::mat W_mat    (n, p, fill::zeros);   // dropout indicators w_ij
    arma::mat W_prob(n, p, fill::zeros);      // Pr(w_ij = 1 | rest)
    double n_wprob = 0.0;
    
    arma::vec nu_vec   (K, fill::zeros); nu_vec.fill(pr_nu0);
    arma::vec theta_vec(K, fill::zeros); theta_vec(0) = nu_vec(0);
    for(k = 1; k < K; k++){ theta_vec(k) = theta_vec(k-1) * nu_vec(k); }
    arma::vec z_vec (K, fill::ones);

    //=================
    // Sample Storage
    //=================
    arma::cube samp_U      (nsamp, n, K, fill::zeros);
    arma::cube samp_V      (nsamp, p, K, fill::zeros);
    arma::mat  samp_D      (nsamp, K,     fill::zeros);
    arma::mat  samp_d_tilde(nsamp, K,     fill::zeros);
    arma::mat  samp_Z      (nsamp, K,     fill::zeros);
    arma::mat  samp_nu     (nsamp, K,     fill::zeros);
    arma::mat  samp_theta  (nsamp, K,     fill::zeros);
    arma::mat  samp_a      (nsamp, n,     fill::zeros);
    arma::mat  samp_b      (nsamp, p,     fill::zeros);
    arma::mat  samp_phi    (nsamp, n,     fill::zeros);
    arma::vec  samp_beta0  (nsamp,        fill::zeros);
    arma::vec  samp_beta_r (nsamp,        fill::zeros);
    arma::vec  samp_beta_c (nsamp,        fill::zeros);
    arma::vec  samp_logpost(nsamp,        fill::zeros);

    // Constraint violation
    // Columns: max |u_k'u_k - 1|, max |u_k'u_l| for k != l, max |u_k'1_n|.
    arma::mat samp_viol_U(nsamp, 3, fill::zeros);
    arma::mat samp_viol_V(nsamp, 3, fill::zeros);
    
    // Inclusion indicators at full resolution.
    arma::umat samp_Z_all(niter, K, fill::zeros);
    arma::uvec flip_burn(K, fill::zeros), flip_post(K, fill::zeros);

    //=======================================
    // Acceptance and attempt counters
    //   post-burn-in counts are the ones
    //   reported; burn-in counts drive the
    //   adaptation and are kept separately
    //=======================================
    arma::dvec acc_U(K, fill::zeros),  try_U(K, fill::zeros);
    arma::dvec acc_V(K, fill::zeros),  try_V(K, fill::zeros);
    arma::dvec acc_D(K, fill::zeros),  try_D(K, fill::zeros);
    arma::dvec acc_nu(K, fill::zeros), try_nu(K, fill::zeros);
    arma::dvec acc_a(n, fill::zeros);
    arma::dvec acc_b(p, fill::zeros);
    arma::dvec acc_phi(n, fill::zeros);
    double acc_beta0 = 0.0, acc_beta_r = 0.0, acc_beta_c = 0.0;
    double npost_ab  = 0.0;   // attempts for blocks updated every post-burn-in sweep

    // running counters used only during adaptation, reset at each batch
    arma::dvec ad_acc_U(K, fill::zeros),  ad_try_U(K, fill::zeros);
    arma::dvec ad_acc_V(K, fill::zeros),  ad_try_V(K, fill::zeros);
    arma::dvec ad_acc_D(K, fill::zeros),  ad_try_D(K, fill::zeros);
    arma::dvec ad_acc_nu(K, fill::zeros), ad_try_nu(K, fill::zeros);
    arma::dvec ad_acc_a(n, fill::zeros);
    arma::dvec ad_acc_b(p, fill::zeros);
    arma::dvec ad_acc_phi(n, fill::zeros);
    double ad_acc_beta0 = 0.0, ad_acc_beta_r = 0.0, ad_acc_beta_c = 0.0;
    double ad_n = 0.0;        // sweeps in the current adaptation batch

    //===================================================
    // Proposal scales: adapted while iter < adapt_iter,
    // then held fixed, so the post-burn-in kernel is
    // time-homogeneous
    //===================================================
    arma::vec u_eps_vec (K); u_eps_vec.fill(u_eps);
    arma::vec v_eps_vec (K); v_eps_vec.fill(v_eps);
    arma::vec d_jump_vec(K); d_jump_vec.fill(d_jump);
    arma::vec nu_jump_vec(K); nu_jump_vec.fill(nu_jump);
    double beta0_jump_cur  = beta0_jump;
    double beta_r_jump_cur = beta_r_jump;
    double beta_c_jump_cur = beta_c_jump;
    double a_jump_cur      = a_jump;
    double b_jump_cur      = b_jump;
    double phi_jump_cur    = phi_jump;

    const double log_scale_lo = -8.0; // bounds on log proposal scale
    const double log_scale_hi =  4.0;

    // number of completed adaptation batches; one row of trace per batch
    const int n_batch = std::max((adapt_stop > 0) ? (adapt_stop / adapt_batch) : 0, 1);
    arma::mat trace_u_eps (n_batch, K, fill::zeros);
    arma::mat trace_v_eps (n_batch, K, fill::zeros);
    arma::mat trace_d_jump(n_batch, K, fill::zeros);
    int batch = 0;

    //==============================
    // Setup for parallel computing
    //==============================
    const int max_threads = omp_get_max_threads();
    std::vector<std::mt19937> rng_engines(max_threads);
    for(int t = 0; t < max_threads; t++){
      rng_engines[t].seed((unsigned int)seed + 7919u * (unsigned int)t);
    }
    std::mt19937 rng_main(seed + 104729u);   // serial blocks and U/V proposals

    arma::mat UDV = U_mat * D_mat * V_mat.t();
    arma::vec log_phi_vec = arma::log(phi_vec);   // kept in sync with phi_vec

    /////////////////////////////////////
    ////////// Start MCMC Loop //////////
    /////////////////////////////////////

    for(iter = 0; iter < niter; iter++){

        const bool warmup   = (iter < warmup_iter) || fix_rank;   // Z_k held at 1
        const bool adapting = (iter <  adapt_stop);    // proposal scales still moving
        const bool post     = (iter >= nburn);         // counted toward reported rates

        if(adapting) ad_n += 1.0;                      // sweeps in the current adaptation batch
        if(iter % 500 == 0) UDV = U_mat * D_mat * V_mat.t();

        //--------------------------------------------------------------
        // Step 1. Dropout indicators w_ij        
        //--------------------------------------------------------------
        // A positive count cannot be a structural zero, so w_ij = 0 whenever y_ij > 0. 
        // For an observed zero the full conditional weighs the dropout probability 
        // against the probability that the negative binomial component returns a zero on its own.
        //--------------------------------------------------------------
        if(prior_only){
          W_mat.zeros();
        } else{
          #pragma omp parallel
          {
            const int tid = omp_get_thread_num();
            std::uniform_real_distribution<double> runif(0.0, 1.0);
            
            #pragma omp for schedule(static)
            for(int ii = 0; ii < n; ii++){
              const double phi_i   = phi_vec(ii);
              const double log_phi = log_phi_vec(ii);
              const double a_i     = a_vec(ii);
              const double br_i    = beta_r * x_row(ii);
              
              for(int jj = 0; jj < p; jj++){
                if(Y(ii,jj) > 0.0){ W_mat(ii,jj) = 0.0; continue; }
                
                const double eta = UDV(ii,jj) + a_i + b_vec(jj);                        // log mu_ij
                const double log_nb0 = phi_i * (log_phi - logsumexp2(log_phi, eta));    // log f_NB(0; mu, phi) = phi * {log phi - log(phi + mu)}
              
                const double post_logit = beta0 + br_i + beta_c * x_col(jj) - log_nb0;
                const double q = 1.0 / (1.0 + std::exp(-post_logit));
                if(post) W_prob(ii,jj) += q; 
                W_mat(ii,jj) = (runif(rng_engines[tid]) < q) ? 1.0 : 0.0;
              }
            }
          } 
          if(post) n_wprob += 1.0;
        }

        //--------------------------------------------------------------
        // Step 2. Dropout coefficients beta0, beta_r, beta_c
        //         Gaussian random-walk MH; sums run over all (i,j)
        //--------------------------------------------------------------
        {
            std::normal_distribution<double> rnorm(0.0, 1.0);
            std::uniform_real_distribution<double> runif(0.0, 1.0);

            // intercept beta0
            {
                const double new_beta0 = beta0 + beta0_jump_cur * rnorm(rng_main);
                double log_ratio = dropout_loglik_diff(W_mat, x_row, x_col, beta0,     beta_r, beta_c, 
                                                                            new_beta0, beta_r, beta_c);
                log_ratio -= 0.5 * (new_beta0 * new_beta0 - beta0 * beta0) / pr_beta0_s2;
                
                if(adapting) ad_acc_beta0 += acc_prob(log_ratio);
                if(std::log(runif(rng_main)) < log_ratio){
                    beta0 = new_beta0;
                    if(post) acc_beta0 += 1.0;
                }
            }

            // gene-level slope beta_r
            {
            const double new_beta_r = beta_r + beta_r_jump_cur * rnorm(rng_main);
            double log_ratio = dropout_loglik_diff(W_mat, x_row, x_col, beta0, beta_r,     beta_c, 
                                                                        beta0, new_beta_r, beta_c);
            log_ratio -= 0.5 * (new_beta_r * new_beta_r - beta_r * beta_r) / pr_beta_s2;
            
            if(adapting) ad_acc_beta_r += acc_prob(log_ratio);
            if(std::log(runif(rng_main)) < log_ratio){
                beta_r = new_beta_r;
                if(post) acc_beta_r += 1.0;
            }
            }

            // cell-level slope beta_c
            {
            const double new_beta_c = beta_c + beta_c_jump_cur * rnorm(rng_main);
            double log_ratio = dropout_loglik_diff(W_mat, x_row, x_col, beta0, beta_r, beta_c, 
                                                                        beta0, beta_r, new_beta_c);
            log_ratio -= 0.5 * (new_beta_c * new_beta_c - beta_c * beta_c) / pr_beta_s2;
            
            if(adapting) ad_acc_beta_c += acc_prob(log_ratio);
            if(std::log(runif(rng_main)) < log_ratio){
                beta_c = new_beta_c;
                if(post) acc_beta_c += 1.0;
            }
            }
        }

        //--------------------------------------------------------------
        // Step 3. Latent dimensions k = 1, ..., K       
        //--------------------------------------------------------------
        {
            std::normal_distribution<double> rnorm(0.0, 1.0);
            std::uniform_real_distribution<double> runif(0.0, 1.0);

            for(k = 0; k < K; k++){
                // stick-breaking weight nu_k, on the logit scale.
                // nu_k enters only through theta_q with q >= k, so the target involves those dimensions alone.
                // Skipped during warm-up, when Z is held at 1 and carries no information about the inclusion probabilities.
                if(!warmup){
                    const double old_nu = nu_vec(k);
                    const double tmp    = std::log(old_nu / (1.0 - old_nu)) + nu_jump_vec(k) * rnorm(rng_main);
                    const double new_nu = 1.0 / (1.0 + std::exp(-tmp));
                    const double scale  = new_nu / old_nu;

                    double sumZ1 = 0.0, log_ratio_nu = 0.0;
                    for(int q = k; q < K; q++){
                        sumZ1 += z_vec(q);
                        if(z_vec(q) == 0.0){
                           log_ratio_nu += std::log1p(-theta_vec(q) * scale) - std::log1p(-theta_vec(q));
                        }
                    }
                    log_ratio_nu += (pr_nu_gamma + sumZ1 - 1.0) * (std::log(new_nu) - std::log(old_nu));
                    if(k == 0){ log_ratio_nu += pr_nu_kappa * (std::log1p(-new_nu) - std::log1p(-old_nu));  }
                    // Jacobian of the logit-scale proposal
                    log_ratio_nu += std::log(new_nu * (1.0 - new_nu)) - std::log(old_nu * (1.0 - old_nu));

                    if(post)     try_nu(k)    += 1.0;
                    if(adapting) ad_try_nu(k) += 1.0;
                    if(adapting) ad_acc_nu(k) += acc_prob(log_ratio_nu);

                    if(std::log(runif(rng_main)) < log_ratio_nu){
                        nu_vec(k) = new_nu;
                        for(int q = k; q < K; q++) theta_vec(q) *= scale;
                        if(post) acc_nu(k) += 1.0;
                    }
                }


                // inclusion indicator Z_k
                // The prior density of d_tilde_k appears in both terms and cancels, 
                // so the comparison is between the likelihood with and without the k-th dimension. 
                // Held at 1 during warm-up.
                const double d_tilde_k = d_tilde_vec(k);
                const double old_z     = z_vec(k);
                double new_z = 1.0;

                if(!warmup){
                    double diff_z = 0.0;   // loglik at d_k = d_tilde_k minus that at d_k = 0

                    #pragma omp parallel for reduction(+:diff_z) schedule(static)
                    for(int ii = 0; ii < n; ii++){
                        const double phi_i   = phi_vec(ii);
                        const double log_phi = log_phi_vec(ii);
                        const double du_ik = d_tilde_k * U_mat(ii,k);

                        double row_sum = 0.0;
                        for(int jj = 0; jj < p; jj++){
                            if(W_mat(ii,jj) == 1) continue;
                            const double contrib = du_ik * V_mat(jj,k);
                            // current linear predictor, stripped of the k-th component
                            const double eta_0 = UDV(ii,jj) + a_vec(ii) + b_vec(jj) - old_z * contrib;
                            row_sum += lognb_eta(Y(ii,jj), phi_i, log_phi, eta_0 + contrib) 
                                        - lognb_eta(Y(ii,jj), phi_i, log_phi, eta_0);
                        }
                        diff_z += row_sum;
                    }

                    const double log_num = std::log(theta_vec(k)) + diff_z;
                    const double log_den = logsumexp2(log_num, std::log1p(-theta_vec(k)));
                    new_z = (std::log(runif(rng_main)) < log_num - log_den) ? 1.0 : 0.0;
                }

                if(new_z != old_z){
                    const double delta = (new_z - old_z) * d_tilde_k;
                    UDV += delta * (U_mat.col(k) * V_mat.col(k).t());
                }
                z_vec(k)   = new_z;
                D_mat(k,k) = new_z * d_tilde_k;

                // latent scale d_tilde_k
                // Log-scale random-walk MH if Z_k = 1; draw from the exponential slab otherwise.
                if(new_z == 1.0){
                    const double old_d = d_tilde_vec(k);
                    const double new_d = std::exp(std::log(old_d) + d_jump_vec(k) * rnorm(rng_main));
                    const double d_diff = new_d - old_d;

                    double log_ratio_d = 0.0;
                    #pragma omp parallel for reduction(+:log_ratio_d) schedule(static)
                    for(int ii = 0; ii < n; ii++){
                        const double phi_i   = phi_vec(ii);
                        const double log_phi = log_phi_vec(ii);
                        const double dd_ik = d_diff * U_mat(ii,k);

                        double row_sum = 0.0;
                        for(int jj = 0; jj < p; jj++){
                        if(W_mat(ii,jj) == 1) continue;
                            const double eta_old = UDV(ii,jj) + a_vec(ii) + b_vec(jj);
                            const double shift = dd_ik * V_mat(jj,k);
                            row_sum += lognb_eta(Y(ii,jj), phi_i, log_phi, eta_old + shift) 
                                        - lognb_eta(Y(ii,jj), phi_i, log_phi, eta_old);
                        }
                        log_ratio_d += row_sum;
                    }
                    // Marginal exponential slab with mean pr_d_c, plus the
                    // Jacobian of the log-scale proposal.
                    log_ratio_d -= (new_d - old_d) / pr_d_c;
                    log_ratio_d += std::log(new_d) - std::log(old_d);

                    if(post)     try_D(k)    += 1.0;
                    if(adapting) ad_try_D(k) += 1.0;
                    if(adapting) ad_acc_D(k) += acc_prob(log_ratio_d);

                    if(std::log(runif(rng_main)) < log_ratio_d){
                        d_tilde_vec(k) = new_d;
                        D_mat(k,k)     = new_d;
                        UDV += d_diff * (U_mat.col(k) * V_mat.col(k).t());
                        if(post) acc_D(k) += 1.0;
                    }
                } else {
                    // With Z_k = 0, the likelihood is independent of d_tilde_k.
                    // Draw from the exponential slab and keep D_mat(k,k) at zero.
                    std::exponential_distribution<double> rexp(1.0 / pr_d_c);
                    d_tilde_vec(k) = rexp(rng_main);
                    D_mat(k,k)     = 0.0;
                }

                // factor columns u_k, v_k : manifold update if Z_k = 1, retained
                // otherwise. The retained case is the identity kernel, which
                // leaves the conditional posterior invariant.
                if(new_z == 1.0){
                    const double d_k = d_tilde_vec(k);

                    //---------------------------------------------------------
                    // u_k on C_k, in the basis-free form in Supplementary Material, Basis-Free Implementation of the Column Update
                    //---------------------------------------------------------
                    if(u_eps_vec(k) > 0.0){
                        const double eps_u = u_eps_vec(k);
                        const int    df_u  = n - K - 1;
                        const arma::vec u_old = U_mat.col(k);

                        // X_u = [U, 1_n / sqrt(n)], orthonormal by the constraints
                        arma::mat X_u(n, K + 1);
                        X_u.cols(0, K - 1) = U_mat;
                        X_u.col(K).fill(1.0 / std::sqrt((double)n));

                        // current state
                        arma::vec g_u_old(n, fill::zeros), Gd_u_old(n, fill::zeros);
                        const arma::vec no_shift_u(n, fill::zeros);
                        grad_fisher_u(Y, W_mat, UDV, a_vec, b_vec, phi_vec, log_phi_vec, V_mat.col(k), d_k, no_shift_u, g_u_old, Gd_u_old);
                        
                        const double ridge_u_old = lambda * arma::mean(Gd_u_old);
                        const arma::vec omega_u_old = precondition ? arma::vec(Gd_u_old + ridge_u_old) : arma::ones<arma::vec>(n);
                        arma::mat L_u_old;
                        build_psi(X_u, omega_u_old, L_u_old);

                        // forward proposal: t = m + eps * xi, both in T_k
                        const arma::vec m_u_old = 0.5 * eps_u * eps_u * apply_sigma(X_u, omega_u_old, L_u_old, g_u_old);
                        arma::vec zeta_u(n);
                        for(int ii = 0; ii < n; ii++) zeta_u(ii) = rnorm(rng_main);
                        const arma::vec t_u_fwd = m_u_old + eps_u * sample_tangent(X_u, omega_u_old, L_u_old, zeta_u);

                        // normalization retraction
                        arma::vec u_new = u_old + t_u_fwd;
                        u_new /= arma::norm(u_new, 2);
                        const double cval_u = arma::dot(u_old, u_new);

                        if(post)     try_U(k)    += 1.0;
                        if(adapting) ad_try_U(k) += 1.0;

                        // t_u_fwd is orthogonal to u_old, so cval_u > 0 always holds;
                        // the check guards against rounding only
                        if(cval_u > 1e-10){
                            arma::mat X_u_new = X_u;
                            X_u_new.col(k) = u_new;   // still orthonormal: u_new is a unit
                                                      // vector in T_k + span(u_old)

                            const arma::vec shift_u = d_k * (u_new - u_old);
                            arma::vec g_u_new(n, fill::zeros), Gd_u_new(n, fill::zeros);
                            const double loglik_diff_u = grad_fisher_u(Y, W_mat, UDV, a_vec, b_vec, phi_vec, log_phi_vec, V_mat.col(k), d_k, shift_u, g_u_new, Gd_u_new);

                            const double ridge_u_new = lambda * arma::mean(Gd_u_new);
                            const arma::vec omega_u_new = precondition ? arma::vec(Gd_u_new + ridge_u_new) : arma::ones<arma::vec>(n);
                            arma::mat L_u_new;
                            build_psi(X_u_new, omega_u_new, L_u_new);

                            const arma::vec m_u_new = 0.5 * eps_u * eps_u * apply_sigma(X_u_new, omega_u_new, L_u_new, g_u_new);
                            // inverse retraction; lies in the tangent space at u_new
                            const arma::vec t_u_bwd = u_old / cval_u - u_new;

                            const double log_alpha_u = (prior_only ? 0.0 : loglik_diff_u) + log_q_tangent(t_u_bwd, m_u_new, omega_u_new, L_u_new, eps_u, df_u)
                                                                                         - log_q_tangent(t_u_fwd, m_u_old, omega_u_old, L_u_old, eps_u, df_u);
                            
                            if(adapting) ad_acc_U(k) += acc_prob(log_alpha_u);
                            if(std::log(runif(rng_main)) < log_alpha_u){
                                UDV += (u_new - u_old) * (d_k * V_mat.col(k).t());
                                U_mat.col(k) = u_new;
                                if(post) acc_U(k) += 1.0;
                            }
                        }
                    }

                    //---------------------------------------------------------
                    // v_k, the same steps with the two indices exchanged. The
                    // current u_k is used, so an accepted move above is already
                    // reflected in UDV.
                    //---------------------------------------------------------
                    if(v_eps_vec(k) > 0.0){
                        const double eps_v = v_eps_vec(k);
                        const int    df_v  = p - K - 1;
                        const arma::vec v_old = V_mat.col(k);

                        arma::mat X_v(p, K + 1);
                        X_v.cols(0, K - 1) = V_mat;
                        X_v.col(K).fill(1.0 / std::sqrt((double)p));

                        arma::vec g_v_old(p, fill::zeros), Gd_v_old(p, fill::zeros);
                        const arma::vec no_shift_v(p, fill::zeros);
                        grad_fisher_v(Y, W_mat, UDV, a_vec, b_vec, phi_vec, log_phi_vec, U_mat.col(k), d_k, no_shift_v, g_v_old, Gd_v_old);
                        
                        const double ridge_v_old = lambda * arma::mean(Gd_v_old);
                        const arma::vec omega_v_old = precondition ? arma::vec(Gd_v_old + ridge_v_old) : arma::ones<arma::vec>(p);
                        arma::mat L_v_old;
                        build_psi(X_v, omega_v_old, L_v_old);

                        const arma::vec m_v_old = 0.5 * eps_v * eps_v * apply_sigma(X_v, omega_v_old, L_v_old, g_v_old);
                        arma::vec zeta_v(p);
                        for(int jj = 0; jj < p; jj++) zeta_v(jj) = rnorm(rng_main);
                        const arma::vec t_v_fwd = m_v_old + eps_v * sample_tangent(X_v, omega_v_old, L_v_old, zeta_v);

                        arma::vec v_new = v_old + t_v_fwd;
                        v_new /= arma::norm(v_new, 2);
                        const double cval_v = arma::dot(v_old, v_new);

                        if(post)     try_V(k)    += 1.0;
                        if(adapting) ad_try_V(k) += 1.0;

                        if(cval_v > 1e-10){
                            arma::mat X_v_new = X_v;
                            X_v_new.col(k) = v_new;

                            const arma::vec shift_v = d_k * (v_new - v_old);
                            arma::vec g_v_new(p, fill::zeros), Gd_v_new(p, fill::zeros);
                            const double loglik_diff_v = grad_fisher_v(Y, W_mat, UDV, a_vec, b_vec, phi_vec, log_phi_vec, U_mat.col(k), d_k, shift_v, g_v_new, Gd_v_new);
                            
                            const double ridge_v_new = lambda * arma::mean(Gd_v_new);
                            const arma::vec omega_v_new = precondition ? arma::vec(Gd_v_new + ridge_v_new) : arma::ones<arma::vec>(p);
                            arma::mat L_v_new;
                            build_psi(X_v_new, omega_v_new, L_v_new);

                            const arma::vec m_v_new = 0.5 * eps_v * eps_v * apply_sigma(X_v_new, omega_v_new, L_v_new, g_v_new);
                            const arma::vec t_v_bwd = v_old / cval_v - v_new;

                            const double log_alpha_v = (prior_only ? 0.0 : loglik_diff_v) + log_q_tangent(t_v_bwd, m_v_new, omega_v_new, L_v_new, eps_v, df_v) 
                                                                                         - log_q_tangent(t_v_fwd, m_v_old, omega_v_old, L_v_old, eps_v, df_v);

                            if(adapting) ad_acc_V(k) += acc_prob(log_alpha_v);
                            if(std::log(runif(rng_main)) < log_alpha_v){
                                UDV += (d_k * U_mat.col(k)) * (v_new - v_old).t();
                                V_mat.col(k) = v_new;
                                if(post) acc_V(k) += 1.0;
                            }
                        }
                    }

                }

            } // end latent dimension update k
            
            theta_vec(0) = nu_vec(0);
            for(int q = 1; q < K; q++) theta_vec(q) = theta_vec(q-1) * nu_vec(q);
            
            // full-resolution Z trace and the number of 0 <-> 1 moves
            for(int q = 0; q < K; q++){
              samp_Z_all(iter, q) = (arma::uword)z_vec(q);
              if(iter > 0 && samp_Z_all(iter, q) != samp_Z_all(iter - 1, q))
                (post ? flip_post(q) : flip_burn(q)) += 1;
            }
        }

        //--------------------------------------------------------------
        // Step 4. Additive effects a_i, b_j and dispersions phi_i
        //--------------------------------------------------------------

        // gene effects a_i. 
        // Rows are conditionally independent, so the loop parallelizes over i; 
        // phi does not vary within the inner loop and is read from the precomputed log_phi_vec.
        #pragma omp parallel
        {
            const int tid = omp_get_thread_num();
            std::normal_distribution<double> rnorm(0.0, 1.0);
            std::uniform_real_distribution<double> runif(0.0, 1.0);

            #pragma omp for schedule(static)
            for(int ii = 0; ii < n; ii++){
                const double old_a   = a_vec(ii);
                const double new_a   = old_a + a_jump_cur * rnorm(rng_engines[tid]);
                const double phi_i   = phi_vec(ii);
                const double log_phi = log_phi_vec(ii);
                const double delta_a = new_a - old_a;

                double log_ratio_a = 0.0;
                for(int jj = 0; jj < p; jj++){
                    if(W_mat(ii,jj) == 1) continue;          // structural zero is uninformative about mu
                    const double eta_old = UDV(ii,jj) + old_a + b_vec(jj);
                    log_ratio_a += lognb_eta(Y(ii,jj), phi_i, log_phi, eta_old + delta_a) 
                                    - lognb_eta(Y(ii,jj), phi_i, log_phi, eta_old);
                }
                log_ratio_a -= 0.5 * (new_a * new_a - old_a * old_a) / pr_a_s2;
                
                if(adapting) ad_acc_a(ii) += acc_prob(log_ratio_a);
                if(std::log(runif(rng_engines[tid])) < log_ratio_a){
                    a_vec(ii) = new_a;
                    if(post) acc_a(ii) += 1.0;
                }
            }
        }

        // cell effects b_j. 
        // Columns are conditionally independent, so the loop parallelizes over j; 
        // phi varies within the inner loop and is read from the precomputed log_phi_vec.
        #pragma omp parallel
        {
            const int tid = omp_get_thread_num();
            std::normal_distribution<double> rnorm(0.0, 1.0);
            std::uniform_real_distribution<double> runif(0.0, 1.0);

            #pragma omp for schedule(static)
            for(int jj = 0; jj < p; jj++){
                const double old_b   = b_vec(jj);
                const double new_b   = old_b + b_jump_cur * rnorm(rng_engines[tid]);
                const double delta_b = new_b - old_b;

                double log_ratio_b = 0.0;
                for(int ii = 0; ii < n; ii++){
                    if(W_mat(ii,jj) == 1) continue;
                    const double eta_old = UDV(ii,jj) + a_vec(ii) + old_b;
                    log_ratio_b += lognb_eta(Y(ii,jj), phi_vec(ii), log_phi_vec(ii), eta_old + delta_b) 
                                    - lognb_eta(Y(ii,jj), phi_vec(ii), log_phi_vec(ii), eta_old);
                }
                log_ratio_b -= 0.5 * (new_b * new_b - old_b * old_b) / pr_b_s2;
  
                if(adapting) ad_acc_b(jj) += acc_prob(log_ratio_b);
                if(std::log(runif(rng_engines[tid])) < log_ratio_b){
                    b_vec(jj) = new_b;
                    if(post) acc_b(jj) += 1.0;
                }
            }
        }

        // dispersions phi_i, updated on the log scale. 
        // The mean is held fixed here, so the terms of the negative binomial mass function
        // that involve phi alone do not cancel and the full density is needed, unlike in a and b.
        #pragma omp parallel
        {
            const int tid = omp_get_thread_num();
            std::normal_distribution<double> rnorm(0.0, 1.0);
            std::uniform_real_distribution<double> runif(0.0, 1.0);

            #pragma omp for schedule(static)
            for(int ii = 0; ii < n; ii++){
                const double old_phi     = phi_vec(ii);
                const double old_log_phi = log_phi_vec(ii);
                const double new_log_phi = old_log_phi + phi_jump_cur * rnorm(rng_engines[tid]);
                const double new_phi     = std::exp(new_log_phi);

                const double old_lgam = std::lgamma(old_phi);
                const double new_lgam = std::lgamma(new_phi);

                double log_ratio_phi = 0.0;
                for(int jj = 0; jj < p; jj++){
                    if(W_mat(ii,jj) == 1) continue;
                    const double y   = Y(ii,jj);
                    const double eta = UDV(ii,jj) + a_vec(ii) + b_vec(jj);
                    log_ratio_phi += lognb_full(y, new_phi, new_log_phi, new_lgam, eta) 
                                      - lognb_full(y, old_phi, old_log_phi, old_lgam, eta);
                }

                // log-normal prior in log phi; the Jacobian of the log-scale proposal
                // and that of the prior cancel, leaving a Gaussian kernel in log phi
                log_ratio_phi -= 0.5 * ((new_log_phi - pr_phi_mu) * (new_log_phi - pr_phi_mu) - (old_log_phi - pr_phi_mu) * (old_log_phi - pr_phi_mu)) / pr_phi_s2;
    
                if(adapting) ad_acc_phi(ii) += acc_prob(log_ratio_phi);
                if(std::log(runif(rng_engines[tid])) < log_ratio_phi){
                    phi_vec(ii)     = new_phi;
                    log_phi_vec(ii) = new_log_phi;
                    if(post) acc_phi(ii) += 1.0;
                }
            }
        }

        if(post) npost_ab += 1.0;

        //--------------------------------------------------------------
        // Adaptation of proposal scales (burn-in only). The scales stop
        // moving at adapt_stop <= nburn, so the retained draws come from
        // a time-homogeneous kernel.
        //--------------------------------------------------------------
        if(adapting && (iter + 1) % adapt_batch == 0){

            // gain decays over adaptation so that later batches make smaller
            // revisions, which keeps the scales from oscillating
            const double gain = 1.0 / std::sqrt(1.0 + (double)batch);

            for(k = 0; k < K; k++){
                adapt_scale(u_eps_vec(k),  ad_acc_U(k),  ad_try_U(k), target_acc_uv, gain, log_scale_lo, log_scale_hi);
                adapt_scale(v_eps_vec(k),  ad_acc_V(k),  ad_try_V(k), target_acc_uv, gain, log_scale_lo, log_scale_hi);
                adapt_scale(d_jump_vec(k), ad_acc_D(k),  ad_try_D(k), target_acc_rw, gain, log_scale_lo, log_scale_hi);
                adapt_scale(nu_jump_vec(k), ad_acc_nu(k), ad_try_nu(k), target_acc_rw, gain, log_scale_lo, log_scale_hi);
            }

            // scalar blocks, attempted once per sweep
            adapt_scale(beta0_jump_cur,  ad_acc_beta0,  ad_n, target_acc_rw, gain, log_scale_lo, log_scale_hi);
            adapt_scale(beta_r_jump_cur, ad_acc_beta_r, ad_n, target_acc_rw, gain, log_scale_lo, log_scale_hi);
            adapt_scale(beta_c_jump_cur, ad_acc_beta_c, ad_n, target_acc_rw, gain, log_scale_lo, log_scale_hi);

            // a, b and phi share one scale across their entries, so the batch
            // acceptance rate is pooled over all of them
            adapt_scale(a_jump_cur,   arma::accu(ad_acc_a),   ad_n * (double)n, target_acc_rw, gain, log_scale_lo, log_scale_hi);
            adapt_scale(b_jump_cur,   arma::accu(ad_acc_b),   ad_n * (double)p, target_acc_rw, gain, log_scale_lo, log_scale_hi);
            adapt_scale(phi_jump_cur, arma::accu(ad_acc_phi), ad_n * (double)n, target_acc_rw, gain, log_scale_lo, log_scale_hi);

            if(batch < (int)trace_u_eps.n_rows){
                trace_u_eps.row(batch)  = u_eps_vec.t();
                trace_v_eps.row(batch)  = v_eps_vec.t();
                trace_d_jump.row(batch) = d_jump_vec.t();
            }
            batch++;

            ad_acc_U.zeros();  ad_try_U.zeros();
            ad_acc_V.zeros();  ad_try_V.zeros();
            ad_acc_D.zeros();  ad_try_D.zeros();
            ad_acc_nu.zeros(); ad_try_nu.zeros();
            ad_acc_a.zeros();  ad_acc_b.zeros(); ad_acc_phi.zeros();
            ad_acc_beta0 = 0.0; ad_acc_beta_r = 0.0; ad_acc_beta_c = 0.0;
            ad_n = 0.0;
        }
        
        //--------------------------------------------------------------
        // Store draws
        //--------------------------------------------------------------
        if(post && (iter - nburn) % nthin == 0 && samp < nsamp){

            samp_U.row(samp)       = U_mat;
            samp_V.row(samp)       = V_mat;
            samp_D.row(samp)       = D_mat.diag().t();
            samp_d_tilde.row(samp) = d_tilde_vec.t();
            samp_Z.row(samp)       = z_vec.t();
            samp_nu.row(samp)      = nu_vec.t();
            samp_theta.row(samp)   = theta_vec.t();
            samp_a.row(samp)       = a_vec.t();
            samp_b.row(samp)       = b_vec.t();
            samp_phi.row(samp)     = phi_vec.t();
            samp_beta0(samp)       = beta0;
            samp_beta_r(samp)      = beta_r;
            samp_beta_c(samp)      = beta_c;

            samp_logpost(samp) = log_posterior(Y, UDV, a_vec, b_vec, phi_vec,
                                            beta0, beta_r, beta_c, x_row, x_col,
                                            d_tilde_vec, z_vec,
                                            nu_vec, theta_vec,
                                            pr_a_s2, pr_b_s2, pr_phi_mu, pr_phi_s2,
                                            pr_beta0_s2, pr_beta_s2,
                                            pr_d_c, pr_nu_gamma, pr_nu_kappa);

            {
                const arma::mat GU = U_mat.t() * U_mat;
                const arma::vec du = arma::vec(GU.diag()) - 1.0;
                samp_viol_U(samp, 0) = arma::abs(du).max();
                samp_viol_U(samp, 1) = (K > 1) ? arma::abs(GU - arma::diagmat(arma::vec(GU.diag()))).max() : 0.0;
                samp_viol_U(samp, 2) = arma::abs(U_mat.t() * arma::ones<arma::vec>(n)).max();

                const arma::mat GV = V_mat.t() * V_mat;
                const arma::vec dv = arma::vec(GV.diag()) - 1.0;
                samp_viol_V(samp, 0) = arma::abs(dv).max();
                samp_viol_V(samp, 1) = (K > 1) ? arma::abs(GV - arma::diagmat(arma::vec(GV.diag()))).max() : 0.0;
                samp_viol_V(samp, 2) = arma::abs(V_mat.t() * arma::ones<arma::vec>(p)).max();
            }

            samp++;
        }

        //--------------------------------------------------------------
        // Progress report
        //--------------------------------------------------------------
        if(nprint > 0 && (iter % nprint == 0 || iter == niter - 1)){
            auto now = std::chrono::high_resolution_clock::now();
            double el = std::chrono::duration<double>(now - start_time).count();
            double eta = (iter > 0) ? el * (double)(niter - iter - 1) / (double)(iter + 1) : 0.0;

            std::ostringstream tag;
            if(warmup)      tag << " [warm-up]";
            else if(adapting) tag << " [adapting]";
            else if(!post)  tag << " [burn-in]";
            else            tag << " [sampling]";

            Rcpp::Rcout << "iter " << std::setw(7) << (iter + 1) << " / " << niter
                        << tag.str()
                        << " | K_hat = " << (int)arma::accu(z_vec)
                        << " | flips " << arma::accu(flip_burn) + arma::accu(flip_post)
                        << " (post " << arma::accu(flip_post) << ")"
                        << " | elapsed " << format_elapsed(el)
                        << " | eta " << format_elapsed(eta)
                        << std::endl;
            Rcpp::checkUserInterrupt();
        }

    } // end MCMC loop

    //=================
    // Timing summary
    //=================
    auto end_time = std::chrono::high_resolution_clock::now();
    const double total_sec = std::chrono::duration<double>(end_time - start_time).count();

    Rcpp::Rcout << "\nCompleted " << niter << " iterations in "
                << format_elapsed(total_sec) << " ("
                << std::fixed << std::setprecision(4)
                << 1000.0 * total_sec / (double)niter << " ms per iteration, "
                << max_threads << " threads)." << std::endl;

    //=================
    // Output Results
    //=================
    Rcpp::List draws = Rcpp::List::create(
      Rcpp::Named("U")       = samp_U,
      Rcpp::Named("V")       = samp_V,
      Rcpp::Named("D")       = samp_D,
      Rcpp::Named("d_tilde") = samp_d_tilde,
      Rcpp::Named("Z")       = samp_Z,
      Rcpp::Named("nu")      = samp_nu,
      Rcpp::Named("theta")   = samp_theta,
      Rcpp::Named("a")       = samp_a,
      Rcpp::Named("b")       = samp_b,
      Rcpp::Named("phi")     = samp_phi,
      Rcpp::Named("beta0")   = samp_beta0,
      Rcpp::Named("beta_r")  = samp_beta_r,
      Rcpp::Named("beta_c")  = samp_beta_c,
      Rcpp::Named("logpost") = samp_logpost,
      Rcpp::Named("Z_all")   = samp_Z_all
    );

    // Acceptance rates over attempts made after burn-in. Blocks tied to a latent
    // dimension are attempted only while that dimension is active, so their
    // denominators differ from the number of sweeps; entries with no attempt are
    // returned as NA.
    auto safe_ratio = [](const arma::dvec& acc, const arma::dvec& att){
      arma::dvec out(acc.n_elem);
      for(arma::uword q = 0; q < acc.n_elem; q++){
        out(q) = (att(q) > 0.0) ? acc(q) / att(q) : NA_REAL;
      }
      return out;
    };
    const double den = (npost_ab > 0.0) ? npost_ab : NA_REAL;

    Rcpp::List acc_rate = Rcpp::List::create(
      Rcpp::Named("U")      = safe_ratio(acc_U,  try_U),
      Rcpp::Named("V")      = safe_ratio(acc_V,  try_V),
      Rcpp::Named("d_tilde")= safe_ratio(acc_D,  try_D),
      Rcpp::Named("nu")     = safe_ratio(acc_nu, try_nu),
      Rcpp::Named("a")      = acc_a   / den,
      Rcpp::Named("b")      = acc_b   / den,
      Rcpp::Named("phi")    = acc_phi / den,
      Rcpp::Named("beta0")  = acc_beta0  / den,
      Rcpp::Named("beta_r") = acc_beta_r / den,
      Rcpp::Named("beta_c") = acc_beta_c / den
    );

    Rcpp::List n_attempt = Rcpp::List::create(
      Rcpp::Named("U")      = try_U,
      Rcpp::Named("V")      = try_V,
      Rcpp::Named("d_tilde")= try_D,
      Rcpp::Named("nu")     = try_nu,
      Rcpp::Named("sweeps") = npost_ab,
      Rcpp::Named("flip_burn") = flip_burn,
      Rcpp::Named("flip_post") = flip_post
    );

    // Final proposal scales, held fixed after adapt_iter
    Rcpp::List scale = Rcpp::List::create(
      Rcpp::Named("u_eps")   = u_eps_vec,
      Rcpp::Named("v_eps")   = v_eps_vec,
      Rcpp::Named("d_jump")  = d_jump_vec,
      Rcpp::Named("nu_jump") = nu_jump_vec,
      Rcpp::Named("beta0_jump")  = beta0_jump_cur,
      Rcpp::Named("beta_r_jump") = beta_r_jump_cur,
      Rcpp::Named("beta_c_jump") = beta_c_jump_cur,
      Rcpp::Named("a_jump")   = a_jump_cur,
      Rcpp::Named("b_jump")   = b_jump_cur,
      Rcpp::Named("phi_jump") = phi_jump_cur
    );

    Rcpp::List trace = Rcpp::List::create(
      Rcpp::Named("u_eps")  = trace_u_eps.head_rows(std::max(batch, 1)),
      Rcpp::Named("v_eps")  = trace_v_eps.head_rows(std::max(batch, 1)),
      Rcpp::Named("d_jump") = trace_d_jump.head_rows(std::max(batch, 1))
    );

    Rcpp::List setting = Rcpp::List::create(
      Rcpp::Named("fix_rank") = fix_rank,
      Rcpp::Named("prior_only") = prior_only,
      Rcpp::Named("n") = n, Rcpp::Named("p") = p, Rcpp::Named("K") = K,
      Rcpp::Named("niter") = niter, Rcpp::Named("nburn") = nburn,
      Rcpp::Named("nthin") = nthin, Rcpp::Named("nsamp") = nsamp,
      Rcpp::Named("warmup_iter") = warmup_iter,
      Rcpp::Named("adapt_iter")  = adapt_stop,
      Rcpp::Named("adapt_batch") = adapt_batch,
      Rcpp::Named("seed") = seed,
      Rcpp::Named("n_threads") = max_threads,
      Rcpp::Named("lambda") = lambda,
      Rcpp::Named("runtime_sec") = total_sec
    );

    Rcpp::List constraint = Rcpp::List::create(
      Rcpp::Named("U") = samp_viol_U,
      Rcpp::Named("V") = samp_viol_V,
      Rcpp::Named("columns") = Rcpp::CharacterVector::create("norm", "orthogonality", "centering")
    );

    return Rcpp::List::create(
      Rcpp::Named("draws")     = draws,
      Rcpp::Named("acc_rate")  = acc_rate,
      Rcpp::Named("n_attempt") = n_attempt,
      Rcpp::Named("scale")     = scale,
      Rcpp::Named("trace")     = trace,
      Rcpp::Named("constraint") = constraint,
      Rcpp::Named("W_prob")    = (n_wprob > 0.0) ? arma::mat(W_prob / n_wprob) : arma::mat(n, p, fill::value(NA_REAL)),
      Rcpp::Named("setting")   = setting
    );

}
