// Blockwise posterior summaries of the low-rank signal and additive effects.
// U_cube: n x K x S; V_cube: p x K x S; D_mat: S x K, with S retained draws.
// Called through summarize_post() or summarize_real() after Rcpp::sourceCpp().

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
// [[Rcpp::plugins(openmp)]]

#include <RcppArmadillo.h>
#include <omp.h>
#include <algorithm>
#include <random>
#include <vector>

using namespace arma;
using namespace Rcpp;

// ---------------------------------------------------------------------------
// Posterior summaries over every entry, for the low-rank signal M and for the
// additive part a_i + b_j.
//
// Storing either quantity for every draw would need S * n * p doubles, which
// is 12 GB at (n,p) = (1000,500) with S = 3000. The entries are processed a
// block of columns at a time instead: the reconstruction for a block touches
// only the columns in it, so the total work over all blocks is one pass, and
// memory stays at O(S * n * ncol_block).
//
// M is identified without alignment, and so is a_i + b_j, which the common
// shift of Proposition 1 (ii) leaves invariant even though a and b separately
// are determined only up to it.
// ---------------------------------------------------------------------------

// Hyndman-Fan type-8 quantile; the input vector may be reordered.
inline double quant8(std::vector<double>& v, double a){
  const int    S = (int)v.size();
  const double m = (a + 1.0) / 3.0;
  const double h = (double)S * a + m - 1.0;
  const int    j = (int)std::floor(h);
  const double g = h - j;
  const int    j0 = std::min(std::max(j,     0), S - 1);
  const int    j1 = std::min(std::max(j + 1, 0), S - 1);
  std::nth_element(v.begin(), v.begin() + j0, v.end());
  const double x0 = v[j0];
  double x1 = x0;
  if(j1 > j0){
    x1 = *std::min_element(v.begin() + j0 + 1, v.end());
  }
  return (1.0 - g) * x0 + g * x1;
}

// [[Rcpp::export]]
Rcpp::List posterior_summaries(const arma::cube& U_cube, const arma::cube& V_cube,
                               const arma::mat& D_mat, const arma::mat& M0,
                               const arma::mat& a_mat, const arma::mat& b_mat,
                               const arma::vec& a0, const arma::vec& b0,
                               double level = 0.95, int ncol_block = 20,
                               int n_ess = 5000, int seed = 1){
  
  const int n = U_cube.n_rows, p = V_cube.n_rows;
  const int K = U_cube.n_cols, S = U_cube.n_slices;
  
  if((int)V_cube.n_cols != K || (int)V_cube.n_slices != S) Rcpp::stop("U_cube and V_cube must have the same K and S.");
  if((int)D_mat.n_rows != S || (int)D_mat.n_cols != K)     Rcpp::stop("D_mat must be S x K.");
  if((int)M0.n_rows != n || (int)M0.n_cols != p)           Rcpp::stop("M0 must be n x p.");
  if((int)a_mat.n_rows != S || (int)a_mat.n_cols != n)     Rcpp::stop("a_mat must be S x n.");
  if((int)b_mat.n_rows != S || (int)b_mat.n_cols != p)     Rcpp::stop("b_mat must be S x p.");
  if((int)a0.n_elem != n || (int)b0.n_elem != p)           Rcpp::stop("a0 and b0 must have lengths n and p.");
  
  const double a_lo = (1.0 - level) / 2.0, a_hi = 1.0 - a_lo;
  ncol_block = std::min(std::max(ncol_block, 1), p);
  
  //-------------------------------------------------------------------
  // Posterior means. M is accumulated over draws; E[a_i + b_j] is
  // obtained directly by adding the marginal means of a_i and b_j.
  //-------------------------------------------------------------------
  arma::mat M_hat(n, p, arma::fill::zeros);
  const arma::vec a_bar  = arma::mean(a_mat, 0).t();
  const arma::vec b_bar  = arma::mean(b_mat, 0).t();
  const arma::mat AB_hat = arma::repmat(a_bar, 1, p) + arma::repmat(b_bar.t(), n, 1);
  const arma::mat AB0    = arma::repmat(a0, 1, p)    + arma::repmat(b0.t(), n, 1);
  
  //-------------------------------------------------------------------
  // Entries whose draws are returned, for the effective sample sizes.
  // A one-value-per-entry summary is represented well enough by a subset,
  // and computing it over every entry would need np calls in R.
  //-------------------------------------------------------------------
  const arma::uword np = (arma::uword)n * (arma::uword)p;
  if(n_ess < 1) Rcpp::stop("n_ess must be at least 1.");
  n_ess = std::min<int>(n_ess, (int)np);
  std::mt19937 rng((unsigned int)seed);
  std::vector<arma::uword> perm(np);
  for(arma::uword q = 0; q < np; q++) perm[q] = q;
  std::shuffle(perm.begin(), perm.end(), rng);
  std::vector<arma::uword> ess_idx(perm.begin(), perm.begin() + n_ess);
  std::sort(ess_idx.begin(), ess_idx.end());
  arma::mat M_ess(S, n_ess, arma::fill::zeros);
  
  //-------------------------------------------------------------------
  // Column blocks
  //-------------------------------------------------------------------
  arma::mat M_lo (n, p, fill::zeros);
  arma::mat M_hi (n, p, fill::zeros);
  arma::mat AB_lo(n, p, fill::zeros);
  arma::mat AB_hi(n, p, fill::zeros);
  int e_next = 0;
  
  for(int j0 = 0; j0 < p; j0 += ncol_block){      // j0 =  0, 20, 40, ...
    const int j1 = std::min(j0 + ncol_block, p);  // j1 = 20, 40, ...
    const int nb = j1 - j0;
    
    arma::cube BM(S, n, nb);
    for(int s = 0; s < S; s++){
      BM.row(s) = U_cube.slice(s) * arma::diagmat(D_mat.row(s))
      * V_cube.slice(s).rows(j0, j1 - 1).t();
    }
      
    #pragma omp parallel for collapse(2) schedule(static)
    for(int q = 0; q < nb; q++){
      for(int i = 0; i < n; i++){
        std::vector<double> v(S);
        double acc = 0.0;
        for(int s = 0; s < S; s++){ v[s] = BM(s, i, q); acc += v[s]; }
        M_hat(i, j0 + q) = acc / (double)S;
        M_lo (i, j0 + q) = quant8(v, a_lo);
        M_hi (i, j0 + q) = quant8(v, a_hi);
        // the additive part is formed entry by entry, so no second cube is needed
        for(int s = 0; s < S; s++) v[s] = a_mat(s, i) + b_mat(s, j0 + q);
        AB_lo(i, j0 + q) = quant8(v, a_lo);
        AB_hi(i, j0 + q) = quant8(v, a_hi);
      }
    }

    // draws retained for the effective sample sizes; the index set is sorted
    // and the blocks are visited in order, so a single cursor suffices
    while(e_next < n_ess){
      const arma::uword lin = ess_idx[e_next];
      const int jj = (int)(lin / (arma::uword)n);
      if(jj >= j1) break;
      const int ii = (int)(lin % (arma::uword)n);
      for(int s = 0; s < S; s++) M_ess(s, e_next) = BM(s, ii, jj - j0);
      e_next++;
    }
  }
  //-------------------------------------------------------------------
  // Coverage and relative error
  //-------------------------------------------------------------------
  arma::uword cov_M = 0, cov_AB = 0;
  for(arma::uword q = 0; q < np; q++){
    if(M0(q)  >= M_lo(q)  && M0(q)  <= M_hi(q))  cov_M++;
    if(AB0(q) >= AB_lo(q) && AB0(q) <= AB_hi(q)) cov_AB++;
  }
  
  const double rel_M  = arma::accu(arma::square(M_hat  - M0)) / std::max(arma::accu(arma::square(M0)),  1e-12);
  const double rel_AB = arma::accu(arma::square(AB_hat - AB0)) / std::max(arma::accu(arma::square(AB0)), 1e-12);
  
  arma::uvec ess_out(n_ess, arma::fill::zeros);
  for(int e = 0; e < n_ess; e++) ess_out(e) = ess_idx[e] + 1;   // 1-based for R
  
  return Rcpp::List::create(
    Rcpp::Named("M_hat")       = M_hat,
    Rcpp::Named("rel_M")       = rel_M,
    Rcpp::Named("cp_M")        = (double)cov_M / (double)np,
    Rcpp::Named("M_lo")        = M_lo,
    Rcpp::Named("M_hi")        = M_hi,
    Rcpp::Named("AB_hat")      = AB_hat,
    Rcpp::Named("rel_AB")      = rel_AB,
    Rcpp::Named("cp_AB")       = (double)cov_AB / (double)np,
    Rcpp::Named("M_ess")       = M_ess,
    Rcpp::Named("ess_idx")     = ess_out,
    Rcpp::Named("n_entry")     = (double)np,
    Rcpp::Named("n")           = n,
    Rcpp::Named("p")           = p,
    Rcpp::Named("ncol_block")  = ncol_block
  );
}