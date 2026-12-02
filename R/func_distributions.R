# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

# Samplers and densities that spDBL used to import from matrixsampling and
# mniw. Each draws the same random numbers in the same order as the function
# it replaces, so results are unchanged (tests/testthat/test-distributions.R
# compares them with those packages when they are installed).

# n draws from the inverse Wishart IW(nu, Omega) (p x p x n array), by the
# Bartlett decomposition: R is the upper Cholesky factor of Omega^{-1}, and
# A is lower triangular with sqrt(chi^2_{nu - k + 1}) in its k-th diagonal
# entry and standard normals below the diagonal, so that R' A A' R is a
# Wishart(nu, Omega^{-1}) draw and its inverse an IW(nu, Omega) draw. The
# chi-squared variates are drawn row by row (all n for k = 1, then k = 2, ...)
# and then the normals, draw by draw.
.rinvwishart <- function(n, nu, Omega, check_symmetry = TRUE) {
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n))
    stop("`n` must be a positive integer", call. = FALSE)
  if (!is.numeric(nu) || length(nu) != 1L)
    stop("`nu` must be a positive number", call. = FALSE)
  if (check_symmetry &&
      !isTRUE(all.equal.numeric(Omega, t(Omega), tolerance = 100 * .Machine$double.eps)))
    stop("`Omega` is not symmetric", call. = FALSE)
  R <- chol(chol2inv(chol(Omega)))
  p <- nrow(R)
  if (nu <= p - 1)
    stop(sprintf("`nu+1` (%s) must be greater than the dimension (%s)", nu + 1, p),
         call. = FALSE)
  chi <- matrix(NA_real_, p, n)
  for (k in seq_len(p)) chi[k, ] <- sqrt(stats::rchisq(n, nu - k + 1))
  m <- p * (p - 1) / 2
  z <- matrix(stats::rnorm(m * n), m, n)
  out <- array(NA_real_, c(p, p, n))
  A <- matrix(0, p, p)
  below <- lower.tri(A)
  for (i in seq_len(n)) {
    diag(A) <- chi[, i]
    A[below] <- z[, i]
    out[, , i] <- chol2inv(crossprod(A, R))
  }
  out
}

# One draw from the multivariate normal N(mu, Sigma), as a plain vector.
.rmvnorm1 <- function(mu, Sigma) {
  mu <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  if (!all(dim(Sigma) == length(mu)))
    stop("mu and Sigma have incompatible dimensions.", call. = FALSE)
  as.numeric(rmvnorm_chol_cpp(mu, Sigma))
}

# Log density of the matrix normal MN(Lambda, SigmaR, SigmaC) at X.
.ldmatnorm <- function(X, Lambda, SigmaR, SigmaC) {
  X <- as.matrix(X)
  .check_matrix_args(X, Lambda, SigmaR, SigmaC)
  ldmatnorm_cpp(X, as.matrix(Lambda), as.matrix(SigmaR), as.matrix(SigmaC))
}

# Log density of the matrix t MT(Lambda, SigmaR, SigmaC, nu) at X: the
# marginal of X | Sigma ~ MN(Lambda, SigmaR, Sigma), Sigma ~ IW(SigmaC, nu + q - 1).
.ldmatt <- function(X, Lambda, SigmaR, SigmaC, nu) {
  X <- as.matrix(X)
  .check_matrix_args(X, Lambda, SigmaR, SigmaC)
  if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu))
    stop("nu must be a finite number.", call. = FALSE)
  ldmatt_cpp(X, as.matrix(Lambda), as.matrix(SigmaR), as.matrix(SigmaC), nu)
}

.check_matrix_args <- function(X, Lambda, SigmaR, SigmaC) {
  p <- nrow(X); q <- ncol(X)
  if (!all(dim(as.matrix(Lambda)) == c(p, q)))
    stop("Lambda and X have incompatible dimensions.", call. = FALSE)
  if (!all(dim(as.matrix(SigmaR)) == p))
    stop("SigmaR and X have incompatible dimensions.", call. = FALSE)
  if (!all(dim(as.matrix(SigmaC)) == q))
    stop("SigmaC and X have incompatible dimensions.", call. = FALSE)
  invisible(NULL)
}
