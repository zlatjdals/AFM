#include <RcppArmadillo.h>
#include <algorithm>
#include <string>
#include <cmath>
#include <functional>
#include <limits>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]

namespace hafm {
constexpr double pi = 3.14159265358979323846;

inline void rotate(arma::mat& Q, int u, int v, double theta, double sign) {
  arma::vec x = Q.col(u), y = Q.col(v);
  const double c = std::cos(theta), s = std::sin(theta);
  Q.col(u) = sign * (c*x - s*y);
  Q.col(v) = s*x + c*y;
}

inline double logadd(double x, double y) {
  const double m = std::max(x,y);
  return m + std::log(std::exp(x-m) + std::exp(y-m));
}

// A whole-circle slice bracket. Zero denotes the current orientation.
double angle_slice(const std::function<double(double)>& logp) {
  const double level = logp(0) + std::log(R::runif(0,1));
  double left = -2*pi*R::runif(0,1), right = left + 2*pi;
  for (int trial=0; trial<10000; ++trial) {
    const double theta = R::runif(left,right);
    if (logp(theta) >= level) return theta;
    if (theta < 0) left = theta; else right = theta;
  }
  Rcpp::stop("Hierarchical AFM angle slice failed to find the slice");
  return 0;
}

struct IWDraw { arma::mat covariance, precision; };

// Psi=L L'; Bartlett B B'~Wishart(df,I).
// Sigma=L (B B')^{-1} L', precision=L^{-T} B B' L^{-1}.
IWDraw inverse_wishart(const arma::mat& Psi, double df) {
  const int p = Psi.n_rows;
  if (df <= p-1 || !std::isfinite(df)) Rcpp::stop("Invalid IW degrees of freedom");
  arma::mat L;
  if (!arma::chol(L,Psi,"lower")) Rcpp::stop("IW scale is not positive definite");
  arma::mat B(p,p,arma::fill::zeros);
  for (int i=0; i<p; ++i) {
    B(i,i) = std::sqrt(R::rchisq(df-i));
    for (int j=0; j<i; ++j) B(i,j) = R::rnorm(0,1);
  }
  const arma::mat K = arma::solve(arma::trimatl(B), L.t());
  const arma::mat J = arma::solve(arma::trimatu(L.t()), B);
  return {K.t()*K, J*J.t()};
}

struct PairDensity {
  double t11,t22,t12,b11,b21,b12,b22,d1,d2;
  double operator()(double theta, double sign) const {
    const double c=std::cos(theta), s=std::sin(theta);
    const double linear=sign*(c*b11-s*b21)+s*b12+c*b22;
    const double quadratic=d1*(c*c*t11-2*c*s*t12+s*s*t22)
      +d2*(s*s*t11+2*c*s*t12+c*c*t22);
    return linear-0.5*quadratic;
  }
};

PairDensity pair_density(const arma::mat& Q, const arma::mat& AQ,
                         const arma::mat& QtF, const arma::vec& D,
                         int u, int v, int k) {
  return {arma::dot(Q.col(u),AQ.col(u)), arma::dot(Q.col(v),AQ.col(v)),
    arma::dot(Q.col(u),AQ.col(v)), u<k?QtF(u,u):0, u<k?QtF(v,u):0,
    v<k?QtF(u,v):0, v<k?QtF(v,v):0, D(u), D(v)};
}

void update_rows(arma::mat& QtF, int u, int v, double theta, double sign) {
  arma::rowvec x=QtF.row(u), y=QtF.row(v);
  const double c=std::cos(theta), s=std::sin(theta);
  // Exactly T' QtF for Q_new=Q T, including the reflection sign.
  QtF.row(u)=sign*(c*x-s*y);
  QtF.row(v)=s*x+c*y;
}

arma::mat complete_haar(const arma::mat& U) {
  const int p=U.n_rows,k=U.n_cols;
  const arma::mat N=arma::null(U.t());
  arma::mat H,R;
  arma::qr_econ(H,R,arma::randn<arma::mat>(p-k,p-k));
  for (int j=0;j<p-k;++j) if (R(j,j)<0) H.col(j)*=-1;
  return arma::join_rows(U,N*H);
}
}


// A single-file implementation of the manuscript's two static AFM priors.
// X has observations in rows. Both methods use a full, untruncated Sigma_e.
// (H) samples s ~ Gamma(alpha_s, rate=beta_s); (EB) fixes it at the clipped
// residual sample trace. The unit-noise simulation uses kappa=5 and one U sweep.
//
// Rcpp::sourceCpp("src/static_afm_sampler.cpp")
// gibbs_factor_full_sigma_timed(X, 3, 20000, 10000, 10, method="H")
// gibbs_factor_full_sigma_timed(X, 3, 20000, 10000, 10, method="EB",
//                              s_lower=0.5, s_upper=2)

// [[Rcpp::export]]
Rcpp::List gibbs_factor_full_sigma_timed(
    const arma::mat& X, int k, int iter, int burnin, int thin,
    Rcpp::Nullable<Rcpp::NumericVector> a_vec = R_NilValue, double q_hyper = 4,
    double nu0 = NA_REAL, Rcpp::Nullable<Rcpp::NumericMatrix> S0 = R_NilValue,
    double b0 = NA_REAL, double b1 = NA_REAL,
    Rcpp::Nullable<Rcpp::NumericMatrix> Gamma_init = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> Lambda_init = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> Z_init = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericMatrix> Sigma_init = R_NilValue,
    bool verbose = false, std::string method = "H", double kappa = 5.0,
    double alpha_s = 2.0, double beta_s = 2.0, double s_lower = 0.5,
    double s_upper = 2.0, double s_init = NA_REAL) {
  const int n = X.n_rows, p = X.n_cols;
  const bool hierarchical = method == "H";
  if (!hierarchical && method != "EB") Rcpp::stop("method must be H or EB");
  if (n < 1 || k < 1 || k >= p || !X.is_finite() ||
      burnin < 0 || iter <= burnin || thin < 1)
    Rcpp::stop("Require finite X, 1 <= k < p, 0 <= burnin < iter and thin >= 1");
  if (!(kappa > 0 && q_hyper > 0) || !std::isfinite(kappa) || !std::isfinite(q_hyper))
    Rcpp::stop("kappa and q_hyper must be finite and positive");
  const double r_n = kappa * p;
  const double q_p = p + 1 + 2*r_n;
  if (!std::isfinite(q_p) || std::abs(2*r_n - std::round(2*r_n)) > 1e-10)
    Rcpp::stop("Require finite IW degrees of freedom and integer 2*kappa*p");
  if (hierarchical && (!(alpha_s > 0 && beta_s > 0) || !std::isfinite(alpha_s + beta_s)))
    Rcpp::stop("Gamma shape and rate must be finite and positive");
  if (!hierarchical && (k >= n || !(0 < s_lower && s_lower < s_upper) ||
                        !std::isfinite(s_upper) || !R_IsNA(s_init)))
    Rcpp::stop("EB requires k < n, finite 0 < s_lower < s_upper, and no s_init");

  // Accept the old call sites verbatim. Custom truncated-IW settings have
  // no equivalent in this prior; never silently reinterpret those values.
  if (!R_IsNA(nu0) || S0.isNotNull() || !R_IsNA(b0) || !R_IsNA(b1)) {
    if ((!R_IsNA(nu0) && nu0 != 2.0*p + 1) || (!R_IsNA(b0) && b0 != 0.5) ||
        (!R_IsNA(b1) && b1 != 2))
      Rcpp::stop("For H/EB use kappa and (for EB) s_lower/s_upper; omit nu0, S0, b0, b1");
    if (S0.isNotNull()) {
      const arma::mat legacy_scale = Rcpp::as<arma::mat>(S0.get());
      if (legacy_scale.n_rows != X.n_cols || legacy_scale.n_cols != X.n_cols ||
          !arma::approx_equal(legacy_scale, arma::eye(p,p), "absdiff", 0))
        Rcpp::stop("A custom S0 cannot specify the H/EB prior; use kappa and method");
    }
    Rcpp::Rcout << "AFM (" << method << ") uses kappa; legacy nu0/S0/b0/b1 do not enter this prior.\n";
  }
  arma::vec shape(k, arma::fill::value(2.0));
  if (a_vec.isNotNull()) {
    const arma::vec input = Rcpp::as<arma::vec>(a_vec.get());
    if (input.n_elem == 1) shape.fill(input(0));
    else if (input.n_elem == shape.n_elem) shape = input;
    else Rcpp::stop("a_vec must contain one value or k values");
    if (!shape.is_finite() || arma::any(shape <= 1) || arma::any(shape != shape(0)))
      Rcpp::stop("Both manuscript specifications use a common fixed a > 1");
  }
  if (Z_init.isNotNull()) {
    // The first Gibbs step draws Z afresh.
    const Rcpp::NumericMatrix initial_scores(Z_init.get());
    if (initial_scores.nrow() != k || initial_scores.ncol() != n)
      Rcpp::stop("Z_init must be k by n");
  }

  arma::mat Sigma, U, precision;
  arma::vec lambda, sample_values;
  arma::mat sample_vectors;
  double bulk = 1.0;
  if (!hierarchical || Gamma_init.isNull() || Lambda_init.isNull() ||
      (R_IsNA(s_init) && Sigma_init.isNull())) {
    // Sum the trailing sample eigenvalues to avoid subtracting two large traces.
    arma::eig_sym(sample_values, sample_vectors, X.t()*X/n);
    if (k < n)
      bulk = std::max(0.0, arma::accu(sample_values.head(p-k))) / (p*(1.0-double(k)/n));
  }
  if (Sigma_init.isNotNull()) {
    Sigma = Rcpp::as<arma::mat>(Sigma_init.get());
    if (Sigma.n_rows != X.n_cols || Sigma.n_cols != X.n_cols ||
        !Sigma.is_finite() || !Sigma.is_symmetric(1e-10) || !arma::inv_sympd(precision,Sigma))
      Rcpp::stop("Sigma_init must be a positive definite p by p covariance");
  }
  double s;
  if (!hierarchical) s = std::max(s_lower, std::min(s_upper, bulk));
  else if (!R_IsNA(s_init)) s = s_init;
  else if (Sigma_init.isNotNull()) s = arma::trace(Sigma)/p;
  else s = bulk > 0 ? 0.5*bulk : 1.0;
  if (!(s > 0) || !std::isfinite(s)) Rcpp::stop("Invalid initial noise scale");
  if (Sigma_init.isNull()) {
    Sigma = s*arma::eye(p,p);
    precision = arma::eye(p,p)/s;
  }
  if (Gamma_init.isNotNull()) U = Rcpp::as<arma::mat>(Gamma_init.get());
  else U = arma::fliplr(sample_vectors.tail_cols(k));
  if (Lambda_init.isNotNull()) lambda = Rcpp::as<arma::vec>(Lambda_init.get());
  else {
    lambda = arma::reverse(sample_values.tail(k)) - p*s/n;
    lambda.transform([](double x) {return 0.6*std::max(x, 0.5);});
  }
  if (U.n_rows != X.n_cols || U.n_cols != static_cast<unsigned>(k) || !U.is_finite() ||
      arma::abs(U.t()*U-arma::eye(k,k)).max() > 1e-7 || lambda.n_elem != U.n_cols ||
      !lambda.is_finite() || arma::any(lambda <= 0))
    Rcpp::stop("Require orthonormal initial directions and k positive initial eigenvalues");

  const arma::mat Y = X.t();
  arma::mat Q = hafm::complete_haar(U);
  const int retained = 1 + (iter - burnin - 1)/thin;
  Rcpp::List directions(retained), eigenvalues(retained), residuals(retained);
  Rcpp::NumericVector scales(retained);
  Rcpp::IntegerVector iterations(retained);
  for (int it=0; it<iter; ++it) {
    const arma::mat precisionY = precision*Y;
    const arma::mat V = arma::inv_sympd(arma::diagmat(1/lambda) + U.t()*precision*U);
    const arma::mat C = arma::chol(V,"lower");
    const arma::mat Z = V*(U.t()*precisionY) + C*arma::randn<arma::mat>(k,n);
    for (int j=0; j<k; ++j)
      lambda(j) = 1/R::rgamma(shape(j)+0.5*n-1, 2/(q_hyper+arma::dot(Z.row(j),Z.row(j))));

    // One sweep of the archived signed-pair rotation kernel.
    arma::vec dz;
    arma::mat O;
    arma::eig_sym(dz,O,Z*Z.t());
    Q.cols(0,k-1) = U*O;
    arma::vec D(p,arma::fill::zeros);
    D.head(k) = dz;
    const arma::mat F = precisionY*Z.t()*O;
    arma::mat AQ = precision*Q, QtF = Q.t()*F;
    const arma::uvec order = arma::randperm(p);
    for (int pair=0; pair<(p+1)/2; ++pair) {
      int u = order(2*pair);
      // For odd p the production sweep pairs the last column once more.
      int v = 2*pair+1 < p ? order(2*pair+1) : order(static_cast<int>(R::runif(0,p-1)));
      if (u > v) std::swap(u,v);
      double theta, sign;
      if (u >= k) {
        theta = R::runif(-hafm::pi,hafm::pi);
        sign = R::runif(0,1)<0.5 ? -1.0 : 1.0;
      } else {
        const auto density = hafm::pair_density(Q,AQ,QtF,D,u,v,k);
        theta = hafm::angle_slice([&](double t) {return hafm::logadd(density(t,1),density(t,-1));});
        const double lp = density(theta,1), lm = density(theta,-1);
        sign = R::runif(0,1)<std::exp(lp-hafm::logadd(lp,lm)) ? 1.0 : -1.0;
      }
      hafm::rotate(Q,u,v,theta,sign);
      hafm::rotate(AQ,u,v,theta,sign);
      hafm::update_rows(QtF,u,v,theta,sign);
    }
    U = Q.cols(0,k-1)*O.t();
    Q.cols(0,k-1) = U;

    const arma::mat E = Y-U*Z;
    arma::mat Psi = E*E.t();
    Psi.diag() += 2*r_n*s;
    const auto noise = hafm::inverse_wishart(Psi,q_p+n);
    Sigma = noise.covariance;
    precision = noise.precision;
    if (hierarchical) {
      const double posterior_rate = beta_s + r_n*arma::trace(precision);
      s = R::rgamma(alpha_s + 0.5*p*q_p, 1/posterior_rate);
    }
    if (!std::isfinite(s) || s<=0 || !lambda.is_finite() || !Sigma.is_finite())
      Rcpp::stop("Nonfinite Gibbs state");
    if (it>=burnin && (it-burnin)%thin==0) {
      const int i = (it-burnin)/thin;
      directions[i] = U;
      eigenvalues[i] = lambda;
      residuals[i] = Sigma;
      scales[i] = s;
      iterations[i] = it+1;
    }
    if (verbose && (it+1)%1000==0) Rcpp::Rcout << "Iteration " << it+1 << ", s=" << s << '\n';
    Rcpp::checkUserInterrupt();
  }
  return Rcpp::List::create(Rcpp::Named("Gamma")=directions, Rcpp::Named("Lambda")=eigenvalues,
    Rcpp::Named("Sigma")=residuals, Rcpp::Named("s")=scales, Rcpp::Named("method")=method,
    Rcpp::Named("q_p")=q_p, Rcpp::Named("saved_iteration")=iterations);
}

