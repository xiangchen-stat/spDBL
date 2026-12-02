// Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
// SPDX-License-Identifier: MIT

// Multivariate normal draws and matrix-normal and matrix-t log densities.
// These are the standard algorithms on Eigen's Cholesky factorisation; the R
// wrappers are in R/func_distributions.R.

#include <RcppEigen.h>
// [[Rcpp::depends(RcppEigen)]]

using Eigen::LLT;
using Eigen::MatrixXd;
using Eigen::VectorXd;

// One draw from N(mu, Sigma): q standard normals z, in R's order, then
// mu + L z with L the lower Cholesky factor of Sigma.
// [[Rcpp::export]]
Eigen::VectorXd rmvnorm_chol_cpp(const Eigen::VectorXd& mu,
                                 const Eigen::MatrixXd& Sigma) {
  const int q = mu.size();
  MatrixXd z(q, 1);
  for (int j = 0; j < q; j++) z(j, 0) = norm_rand();
  LLT<MatrixXd> llt(Sigma);
  MatrixXd L = llt.matrixL();
  MatrixXd x(q, 1);
  x.noalias() = L.triangularView<Eigen::Lower>() * z;
  x.colwise() += mu;
  return x.col(0);
}

// Half the log-determinant of V from its Cholesky factorisation.
static double half_logdet(const LLT<MatrixXd>& llt) {
  const MatrixXd& f = llt.matrixLLT();
  double s = 0.0;
  for (int i = 0; i < f.rows(); i++) s += std::log(f(i, i));
  return s;
}

// Log of the multivariate gamma function of dimension d.
static double lmgamma(double a, int d) {
  double s = 0.25 * d * (d - 1) * std::log(M_PI);
  for (int j = 0; j < d; j++) s += R::lgammafn(a - 0.5 * j);
  return s;
}

// Log density of the p x q matrix normal MN(Lambda, SigmaR, SigmaC):
// -pq/2 log(2 pi) - q/2 log|SigmaR| - p/2 log|SigmaC|
//   - tr(SigmaC^{-1} Z' SigmaR^{-1} Z) / 2, with Z = X - Lambda.
// [[Rcpp::export]]
double ldmatnorm_cpp(const Eigen::MatrixXd& X, const Eigen::MatrixXd& Lambda,
                     const Eigen::MatrixXd& SigmaR,
                     const Eigen::MatrixXd& SigmaC) {
  const int p = X.rows(), q = X.cols();
  LLT<MatrixXd> lr(SigmaR), lc(SigmaC);
  MatrixXd Z = X - Lambda;
  // The trace is the squared Frobenius norm of L_R^{-1} Z L_C^{-T}.
  MatrixXd A = lr.matrixL().solve(Z);
  MatrixXd B = lc.matrixL().solve(A.transpose());
  return -0.5 * (p * q * std::log(2.0 * M_PI) + B.squaredNorm()) -
    q * half_logdet(lr) - p * half_logdet(lc);
}

// Log density of the p x q matrix t MT(Lambda, SigmaR, SigmaC, nu), the
// marginal of X | Sigma ~ MN(Lambda, SigmaR, Sigma) with
// Sigma ~ IW(SigmaC, nu + q - 1):
// log Gamma_q((nu + q - 1 + p) / 2) - log Gamma_q((nu + q - 1) / 2)
//   - pq/2 log(pi) - q/2 log|SigmaR| + (nu + q - 1)/2 log|SigmaC|
//   - (nu + q - 1 + p)/2 log|SigmaC + Z' SigmaR^{-1} Z|.
// The last determinant is taken in the smaller dimension (Sylvester).
// [[Rcpp::export]]
double ldmatt_cpp(const Eigen::MatrixXd& X, const Eigen::MatrixXd& Lambda,
                  const Eigen::MatrixXd& SigmaR, const Eigen::MatrixXd& SigmaC,
                  double nu) {
  const int p = X.rows(), q = X.cols();
  const double nuq = nu + q - 1.0, nupq = nuq + p;
  LLT<MatrixXd> lr(SigmaR), lc(SigmaC);
  const double ldR = 2.0 * half_logdet(lr), ldC = 2.0 * half_logdet(lc);
  MatrixXd Z = X - Lambda;
  double ldB;
  if (p <= q) {
    // |SigmaC + Z' SigmaR^{-1} Z| = |SigmaC| |SigmaR + Z SigmaC^{-1} Z'| / |SigmaR|
    MatrixXd B = SigmaR + Z * lc.solve(Z.transpose());
    LLT<MatrixXd> lb(B);
    ldB = 2.0 * half_logdet(lb) + ldC - ldR;
  } else {
    MatrixXd B = SigmaC + Z.transpose() * lr.solve(Z);
    LLT<MatrixXd> lb(B);
    ldB = 2.0 * half_logdet(lb);
  }
  return lmgamma(0.5 * nupq, q) - lmgamma(0.5 * nuq, q) -
    0.5 * p * q * std::log(M_PI) - 0.5 * q * ldR + 0.5 * nuq * ldC -
    0.5 * nupq * ldB;
}
