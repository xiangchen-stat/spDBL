# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

# spDBL's own samplers and densities against the packages they replace
# (matrixsampling and mniw, both in Suggests).

rand_spd_matrix <- function(p, scale = 1) {
  crossprod(matrix(stats::rnorm(p * (p + 3)), p + 3, p)) * scale + diag(p)
}

test_that(".rinvwishart draws exactly what matrixsampling::rinvwishart draws", {
  skip_if_not_installed("matrixsampling")
  k <- 0L
  for (p in c(1, 2, 3, 6, 15)) for (nu in c(p - 0.5, p + 2, 30.7)) for (n in c(1, 5)) {
    set.seed(900 + k)
    Omega <- rand_spd_matrix(p)
    set.seed(k); ref <- matrixsampling::rinvwishart(n, nu, Omega, epsilon = 0,
                                                    checkSymmetry = FALSE)
    state_ref <- .Random.seed
    set.seed(k); got <- .rinvwishart(n, nu, Omega, check_symmetry = FALSE)
    expect_identical(got, ref)
    expect_identical(.Random.seed, state_ref)
    k <- k + 1L
  }
})

test_that(".rinvwishart checks its arguments as before", {
  Omega <- diag(3)
  expect_error(.rinvwishart(0, 5, Omega), "positive integer")
  expect_error(.rinvwishart(1, "5", Omega), "positive number")
  expect_error(.rinvwishart(1, 1, Omega), "greater than the dimension")
  expect_error(.rinvwishart(1, 5, matrix(c(1, 0.5, 0, 1), 2)), "not symmetric")
  expect_silent(.rinvwishart(1, 5, matrix(c(1, 0.5, 0, 1), 2), check_symmetry = FALSE))
})

test_that(".rmvnorm1 draws what mniw::rmNorm draws", {
  skip_if_not_installed("mniw")
  k <- 0L
  for (q in c(1, 2, 4, 9, 36, 100)) {
    set.seed(700 + k)
    Sigma <- rand_spd_matrix(q, stats::runif(1, 0.1, 10))
    mu <- stats::rnorm(q)
    set.seed(k); ref <- mniw::rmNorm(n = 1, mu = mu, Sigma = Sigma)
    state_ref <- .Random.seed
    set.seed(k); got <- .rmvnorm1(mu, Sigma)
    # The same normals, used in the same way: bit-identical when mniw is
    # compiled with the same toolchain and Eigen version as spDBL, and equal
    # to rounding otherwise.
    expect_identical(.Random.seed, state_ref)
    expect_equal(got, ref, tolerance = 1e-10)
    k <- k + 1L
  }
  expect_error(.rmvnorm1(1:2, diag(3)), "incompatible")
})

test_that(".ldmatnorm and .ldmatt equal mniw's matrix normal and matrix t", {
  skip_if_not_installed("mniw")
  set.seed(31)
  for (pq in list(c(1, 1), c(2, 5), c(5, 2), c(4, 4), c(12, 3))) {
    p <- pq[1]; q <- pq[2]
    X <- matrix(stats::rnorm(p * q), p, q)
    Lambda <- matrix(stats::rnorm(p * q), p, q)
    SigmaR <- rand_spd_matrix(p); SigmaC <- rand_spd_matrix(q)
    expect_equal(.ldmatnorm(X, Lambda, SigmaR, SigmaC),
                 mniw::dMNorm(X, Lambda, SigmaR, SigmaC, log = TRUE), tolerance = 1e-12)
    for (nu in c(0.5, 3, 40)) {
      expect_equal(.ldmatt(X, Lambda, SigmaR, SigmaC, nu),
                   mniw::dMT(X, Lambda, SigmaR, SigmaC, nu = nu, log = TRUE),
                   tolerance = 1e-12)
    }
  }
  expect_error(.ldmatnorm(diag(2), diag(3), diag(2), diag(2)), "Lambda")
  expect_error(.ldmatt(diag(2), diag(2), diag(3), diag(2), 3), "SigmaR")
  expect_error(.ldmatnorm(diag(2), diag(2), diag(2), diag(3)), "SigmaC")
  expect_error(.ldmatt(diag(2), diag(2), diag(2), diag(2), NA), "finite")
})
