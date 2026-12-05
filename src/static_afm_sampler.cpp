#include <RcppArmadillo.h>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;
using namespace std;

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// =================================================================================
// 0. Utility functions (slice sampler, math, and rotations)
// =================================================================================

// Inverse-Gamma
double rinv_gamma(double alpha, double beta){
  return 1.0 / R::rgamma(alpha, 1.0 / beta);
}

// Givens Rotation for Columns (Q updated)
inline void givens_rotate_cols(arma::mat& Q, int u, int v, double c, double s, double eps1){
  arma::vec cu = Q.col(u);
  arma::vec cv = Q.col(v);
  Q.col(u) =  eps1 * (c * cu + s * cv);
  Q.col(v) =  -s * cu + c * cv;
}

inline double logsumexp2(double a, double b){
  double m = std::max(a,b);
  return m + std::log(std::exp(a-m) + std::exp(b-m));
}

// Givens Rotation for Symmetric Matrix M update (M = R^T M R)
// Efficient O(p) update
inline void rotate_sym_matrix(arma::mat& M, int u, int v, double c, double s){
  int p = M.n_rows;
  
  arma::vec Mu = M.col(u); // copy
  arma::vec Mv = M.col(v); // copy
  
  double m_uu = M(u,u);
  double m_vv = M(v,v);
  double m_uv = M(u,v);
  
  double m_uu_new = c*c*m_uu + 2.0*c*s*m_uv + s*s*m_vv;
  double m_vv_new = s*s*m_uu - 2.0*c*s*m_uv + c*c*m_vv;
  double m_uv_new = c*s*(m_vv - m_uu) + (c*c - s*s)*m_uv;
  
  for(int k=0; k<p; ++k){
    if(k == u || k == v) continue;
    double muk = Mu(k);
    double mvk = Mv(k);
    
    M(k,u) = M(u,k) = c * muk + s * mvk;
    M(k,v) = M(v,k) = -s * muk + c * mvk;
  }
  
  M(u,u) = m_uu_new;
  M(v,v) = m_vv_new;
  M(u,v) = M(v,u) = m_uv_new;
}

// Random Pairs generator
inline std::vector<std::pair<int,int>> make_random_pairs(int p){
  arma::uvec perm = arma::randperm(p);
  std::vector<std::pair<int,int>> pairs;
  for(int i=0; i+1<p; i+=2)
    pairs.emplace_back( (int)perm[i], (int)perm[i+1] );

  return pairs;
}

// Cut the circle at the first uniform proposal. Zero is the current angle.
inline double slice_sample_theta(const std::function<double(double)>& logp) {
  const double log_current = logp(0.0);
  if (!std::isfinite(log_current)) Rcpp::stop("Invalid initial circular slice density");
  const double height = log_current - R::rexp(1.0);
  double theta = R::runif(0.0, 2.0 * M_PI);
  double left = theta - 2.0 * M_PI, right = theta;
  while (true) {
    if (logp(theta) >= height) return theta;
    if (theta < 0.0) left = theta; else right = theta;
    theta = R::runif(left, right);
    Rcpp::checkUserInterrupt();
  }
}

// The full, fixed support is also a valid initial bracket for disconnected slices.
inline double slice_sample_interval(const std::function<double(double)>& logp,
                                    double current, double left, double right) {
  const double log_current = logp(current);
  if (!std::isfinite(log_current)) Rcpp::stop("Invalid initial slice density");
  const double height = log_current - R::rexp(1.0);
  while (true) {
    const double proposal = R::runif(left, right);
    if (logp(proposal) >= height) return proposal;
    if (proposal < current) left = proposal; else right = proposal;
    Rcpp::checkUserInterrupt();
  }
}

// =================================================================================
// 1. MAIN GIBBS FUNCTION (With Timing)
// =================================================================================

// [[Rcpp::export]]
Rcpp::List gibbs_factor_full_sigma_timed(
    const arma::mat &X, int k,
    int iter, int burnin, int thin,
    arma::vec &a_vec, double q_hyper,
    double nu0, const arma::mat &S0,
    double b0, double b1, // Eigenvalue constraints
    const arma::mat &Gamma_init,
    const arma::vec &Lambda_init,
    const arma::mat &Z_init,
    const arma::mat &Sigma_init,
    bool verbose = false
){
  // Set up timers
  using clk = std::chrono::steady_clock;
  auto wall_start = clk::now(); // start wall-clock timer
  
  // Accumulated timing variables (seconds)
  double t_Z = 0.0;
  double t_Lambda = 0.0;
  double t_Gamma = 0.0;
  double t_Sigma_Setup = 0.0; // E and Spost calculations
  double t_Sigma_Vec = 0.0;   // eigenvector rotations (Step A)
  double t_Sigma_Val = 0.0;   // eigenvalue sampling (Step B)
  
  // Basic setup
  int n = X.n_rows, p = X.n_cols;
  arma::mat Y = X.t(); 
  
  if (k < 1 || k >= p || iter < 1 || burnin < 0 || burnin >= iter || thin < 1)
    stop("Require 1 <= k < p, 0 <= burnin < iter, and thin >= 1");
  if (a_vec.n_elem == 0 || a_vec(0) == 0) {
    if (k >= std::min(n, p)) stop("A5 requires a nonempty sample noise spectrum");
    // A5 permits the mean of the trailing min(n,p)-k sample eigenvalues for t.
    arma::vec values;
    if (p > n) eig_sym(values, X * X.t() / n);
    else eig_sym(values, X.t() * X / n);
    values = reverse(values);
    double t = mean(values.tail(values.n_elem - k));
    if (!(t > 0.0 && values(k - 1) > t)) stop("A5 requires positive, separated spikes");
    a_vec = 2.0 + (n * t / 2.0) / (values.head(k) - t);
  }
  if (a_vec.n_elem != static_cast<unsigned>(k) || !a_vec.is_finite() ||
      any(a_vec <= 1.0) || !(q_hyper > 0.0))
    stop("Require k inverse-gamma shapes a_j > 1 and h > 0");

  // Public nu0 is conventional IW degrees of freedom. The paper uses the
  // determinant exponent (nu0 + p + 1)/2 for the same prior.
  const double posterior_exponent = 0.5 * (nu0 + p + 1.0) + 0.5 * n;

  // Initial values
  arma::mat Gamma = Gamma_init;
  arma::vec Lambda = Lambda_init;
  arma::mat Z = Z_init;
  
  // Sigma State (Eigen-decomposition)
  arma::vec d_u; 
  arma::mat Gamma_u; 
  eig_sym(d_u, Gamma_u, Sigma_init); 
  if (!(b0 > 0 && b1 > b0) || d_u.min() < b0 || d_u.max() > b1)
    stop("Initial residual eigenvalues must lie within the positive prior bounds");
  // Identity starts have tied eigenvalues, where the spectral Jacobian is zero.
  if (any(diff(d_u) == 0.0))
    d_u = 0.9999 * d_u + 0.0001 * linspace<vec>(b0, b1, p);
  arma::vec inv_d_u = 1.0 / d_u;
  arma::mat Sigma = Sigma_init; 
  
  // Gamma Null Space
  arma::mat Gamma_perp = null(Gamma.t());
  
  // Storage
  std::vector<arma::mat> out_Gamma, out_Sigma;
  std::vector<arma::vec> out_Lambda;
  
  // Workspace
  arma::mat SInvY(p, n), Vmat(k, k), Ck(k, k), MU(k, n), S_Z(k, k);
  
  Rcpp::RNGScope scope;
  
  for(int it=0; it < iter; ++it){
    
    // -------------------------------------------------------
    // 1. Update Z (latent factors)
    // -------------------------------------------------------
    auto t0 = clk::now(); // start timer
    
    arma::mat tmp = Gamma_u.t() * Y; 
    tmp.each_col() %= inv_d_u;       
    SInvY = Gamma_u * tmp;           
    
    arma::vec inv_sqrt_d = sqrt(inv_d_u);
    arma::mat W = Gamma_u.t() * Gamma; 
    W.each_col() %= inv_sqrt_d;
    arma::mat GtSigInvG = W.t() * W;
    
    arma::mat Lminv = diagmat(1.0 / Lambda);
    Vmat = inv_sympd(Lminv + GtSigInvG);
    if(!chol(Ck, Vmat, "lower")) stop("Cholesky failed in Z-step");
    
    MU = Vmat * (Gamma.t() * SInvY);
    for(int i=0; i<n; i++) Z.col(i) = MU.col(i) + Ck * randn<vec>(k);
    
    t_Z += std::chrono::duration<double>(clk::now() - t0).count(); // stop timer and accumulate
    
    // -------------------------------------------------------
    // 2. Update Lambda
    // -------------------------------------------------------
    t0 = clk::now();
    
    for(int j=0; j<k; j++){
      double alpha_post = a_vec(j) - 1.0 + 0.5 * n;
      double beta_post  = 0.5 * q_hyper + 0.5 * accu(square(Z.row(j)));
      Lambda(j) = rinv_gamma(alpha_post, beta_post);
    }
    
    t_Lambda += std::chrono::duration<double>(clk::now() - t0).count();
    
    // -------------------------------------------------------
    // 3. Update Gamma (factor loadings)
    // -------------------------------------------------------
    t0 = clk::now();
    
    // Keep the basic Gamma update structure
    S_Z = Z * Z.t();
    arma::vec eigval_Sz; arma::mat eigvec_Sz;
    eig_sym(eigval_Sz, eigvec_Sz, S_Z);
    eigval_Sz = arma::reverse(eigval_Sz); 
    eigvec_Sz = arma::fliplr(eigvec_Sz);
    
    arma::mat F = SInvY * Z.t();
    arma::mat mod_F = join_horiz(F * eigvec_Sz, arma::zeros<arma::mat>(p, p - k));
    arma::mat mod_Q = join_horiz(Gamma * eigvec_Sz, Gamma_perp);
    arma::vec diag_D_k = arma::join_cols(eigval_Sz , arma::zeros<arma::vec>(p - k));
    
    arma::mat T_A = Gamma_u.t() * mod_Q;
    T_A.each_col() %= inv_d_u;
    arma::mat AQ = Gamma_u * T_A;
    const arma::mat QtF = mod_Q.t() * mod_F;   // p×p
    
    // Detailed rotation logic follows the same structure as before
    auto pairs_g = make_random_pairs(p);
    for(const auto& pr : pairs_g){
      int u = std::min(pr.first, pr.second);
      int v = std::max(pr.first, pr.second);
      if(u >= k && v >= k) { 
        double th = R::runif(-M_PI, M_PI);
        double eps1  = (R::runif(0.0, 1.0) < 0.5) ? -1.0 : 1.0;
        double c = std::cos(th), s = std::sin(th);
        givens_rotate_cols(mod_Q, u, v, c, s, eps1);
        givens_rotate_cols(AQ, u, v, c, s, eps1);
        
        continue;
      }
      // Loading rotation logic; extend here if needed
      // Log-likelihood contribution using only scalar summaries
      const arma::vec& g1 = mod_Q.col(u);
      const arma::vec& g2 = mod_Q.col(v);
      double t11 = arma::dot(g1, AQ.col(u));
      double t22 = arma::dot(g2, AQ.col(v));
      double t12 = arma::dot(g1, AQ.col(v));
      double Buu = QtF(u,u), Bvu = QtF(v,u), Buv = QtF(u,v), Bvv = QtF(v,v);
      
      auto logp_cached = [&](double th, double eps1)->double{
        double c = std::cos(th), s = std::sin(th);
        double c2=c*c, s2=s*s, sc=s*c;
        double dL  = eps1*(Buu*c + Bvu*s) + (Bvv*c - Buv*s);
        double dK  = ( c2*t11 + 2.0*sc*t12 + s2*t22 ) * diag_D_k(u)
          + ( s2*t11 - 2.0*sc*t12 + c2*t22 ) * diag_D_k(v);
        return dL - 0.5*dK;
      };
      auto logp_theta = [&](double th)->double{
        return logsumexp2(logp_cached(th, +1.0), logp_cached(th, -1.0));
      };
      
      const double theta = slice_sample_theta(logp_theta);
      const double c = std::cos(theta), s = std::sin(theta);
      const double sign_log_odds = 2.0 * (Buu*c + Bvu*s);
      const double eps1 = R::runif(0,1) < R::plogis(sign_log_odds, 0, 1, true, false) ? 1.0 : -1.0;
      givens_rotate_cols(mod_Q, u, v, c, s, eps1);
      givens_rotate_cols(AQ,   u, v, c, s, eps1);
    }
    
    
    Gamma = mod_Q.cols(0, k-1) * eigvec_Sz.t();
    Gamma_perp = mod_Q.cols(k, p-1);
    
    t_Gamma += std::chrono::duration<double>(clk::now() - t0).count();
    
    // -------------------------------------------------------
    // 4. Update Sigma_u (eigen-decomposition Gibbs step)
    // -------------------------------------------------------
    
    // [4-0] Setup (E, Spost)
    t0 = clk::now();
    arma::mat E = Y - Gamma * Z;
    arma::mat Spost = S0 + E * E.t(); 

    t_Sigma_Setup += std::chrono::duration<double>(clk::now() - t0).count();
    
    // [4-A] Eigenvectors (Gamma_u) Update
    t0 = clk::now();
    arma::mat M = Gamma_u.t() * Spost * Gamma_u; // V^T S V
    
    auto pairs_s = make_random_pairs(p); 
    for(const auto& pr : pairs_s){
      int u = pr.first;
      int v = pr.second;
      if(u == v) continue;
      
      auto logp_V = [&](double th) -> double {
        double c = std::cos(th), s = std::sin(th);
        double m_uu = M(u,u), m_vv = M(v,v), m_uv = M(u,v);
        double m_uu_new = c*c*m_uu + 2.0*c*s*m_uv + s*s*m_vv;
        double m_vv_new = s*s*m_uu - 2.0*c*s*m_uv + c*c*m_vv;
        return -0.5 * ( m_uu_new * inv_d_u(u) + m_vv_new * inv_d_u(v) );
      };
      
      double theta = slice_sample_theta(logp_V);
      double c = std::cos(theta), s = std::sin(theta);
      givens_rotate_cols(Gamma_u, u, v, c, s, 1);
      rotate_sym_matrix(M, u, v, c, s);
    }
    t_Sigma_Vec += std::chrono::duration<double>(clk::now() - t0).count();
    
    // [4-B] Eigenvalues (d_u) Update with Jacobian
    t0 = clk::now();
    for(int k=0; k<p; ++k){
      auto logp_lam = [&](double lam) -> double {
        if(lam < b0 || lam > b1) return -std::numeric_limits<double>::infinity();
        double val = -posterior_exponent * std::log(lam) - 0.5 * M(k,k) / lam;
        double jac = 0.0;
        for(int j=0; j<p; ++j){
          if(j == k) continue;
          jac += std::log(std::abs(lam - d_u(j)));
        }
        return val + jac;
      };
      d_u(k) = slice_sample_interval(logp_lam, d_u(k), b0, b1);
    }
    inv_d_u = 1.0 / d_u;
    t_Sigma_Val += std::chrono::duration<double>(clk::now() - t0).count();
    
    // Final reconstruction for output
    Sigma = Gamma_u * diagmat(d_u) * Gamma_u.t();
    
    // -------------------------------------------------------
    // Save draws and print progress
    // -------------------------------------------------------
    if(it >= burnin && ((it - burnin) % thin == 0)){
      out_Gamma.push_back(Gamma);
      out_Lambda.push_back(Lambda);
      out_Sigma.push_back(Sigma);
    }
    
    if(verbose && (it % 1000 == 0)){
      Rcpp::Rcout << "Iter: " << it << " completed." << std::endl;
    }
    Rcpp::checkUserInterrupt();
  }
  
  // === Final timing report ===
  double total_core = t_Z + t_Lambda + t_Gamma + t_Sigma_Setup + t_Sigma_Vec + t_Sigma_Val;
  auto wall_sec = std::chrono::duration<double>(clk::now() - wall_start).count();
  
  Rcpp::Rcout << "\n============================================\n";
  Rcpp::Rcout << "           Timing Report (Seconds)          \n";
  Rcpp::Rcout << "============================================\n";
  Rcpp::Rcout << "Total Wall Time  : " << wall_sec << " s\n";
  Rcpp::Rcout << "Total Core Time  : " << total_core << " s (overhead: " << wall_sec - total_core << " s)\n\n";
  
  auto pct = [&](double t){ return (total_core > 0) ? 100.0 * t / total_core : 0.0; };
  
  Rcpp::Rcout << "1. Z step        : " << t_Z << " (" << pct(t_Z) << "%)\n";
  Rcpp::Rcout << "2. Lambda step   : " << t_Lambda << " (" << pct(t_Lambda) << "%)\n";
  Rcpp::Rcout << "3. Gamma step    : " << t_Gamma << " (" << pct(t_Gamma) << "%)\n";
  Rcpp::Rcout << "4. Sigma (Total) : " << (t_Sigma_Setup + t_Sigma_Vec + t_Sigma_Val) 
              << " (" << pct(t_Sigma_Setup + t_Sigma_Vec + t_Sigma_Val) << "%)\n";
  Rcpp::Rcout << "   - Setup (E,S) : " << t_Sigma_Setup << "\n";
  Rcpp::Rcout << "   - Vectors (V) : " << t_Sigma_Vec << "\n";
  Rcpp::Rcout << "   - Values (d)  : " << t_Sigma_Val << "\n";
  Rcpp::Rcout << "============================================\n";
  
  return Rcpp::List::create(
    Named("Gamma") = out_Gamma,
    Named("Lambda") = out_Lambda,
    Named("Sigma") = out_Sigma
  );
}
