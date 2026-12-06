# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

ar_emulator <- function(AR_choice) {
  input <- cbind(a = seq(0.05, 0.95, length.out = 8),
                 b = c(0.1, 0.7, 0.3, 0.9, 0.2, 0.6, 0.4, 0.8))
  responses <- lapply(1:3, function(t)
    outer(input[, 1] + t * input[, 2], 1:4, function(x, y) sin(x) + y / 10))
  em <- emulator_learn(input, responses, Nx = 2L, Ny = 2L, AR_choice = AR_choice,
    covariance = "sigma2R", nsam = 3L, seed = 91L)
  list(cal = calibration_prepare(em, c(0, 0), c(1, 1)), input = input,
       responses = responses)
}

test_that("emulator_simulate returns fields with the documented shape and attributes", {
  cal <- ar_emulator(2L)$cal
  eta <- rbind(c(0.3, 0.4), c(0.6, 0.2))
  for (method in c("independent", "rollout")) {
    y <- emulator_simulate(cal, eta, n = 3, method = method, seed = 1)
    expect_identical(dim(y), c(2L, 3L, cal$T, cal$S))
    expect_true(all(is.finite(y)))
    expect_identical(dim(attr(y, "draws")), c(2L, 3L))
    expect_true(all(attr(y, "draws") %in% seq_len(cal$M)))
    expect_identical(attr(y, "method"), method)
    expect_identical(emulator_simulate(cal, eta, n = 3, method = method, seed = 1), y)
    sub <- emulator_simulate(cal, eta[1, ], n = 2, method = method, locations = c(4, 2),
                             draws = 2, seed = 2)
    expect_identical(dim(sub), c(1L, 2L, cal$T, 2L))
    expect_true(all(attr(sub, "draws") == 2L))
  }
})

test_that("a seed is local and the global stream advances without one", {
  cal <- ar_emulator(1L)$cal
  set.seed(5); before <- stats::runif(1)
  set.seed(5); invisible(emulator_simulate(cal, c(0.5, 0.5), seed = 9)); after <- stats::runif(1)
  expect_identical(before, after)
  set.seed(5); a <- emulator_simulate(cal, c(0.5, 0.5))
  b <- emulator_simulate(cal, c(0.5, 0.5))
  expect_false(identical(a, b))
})

test_that("independent fields have the calibration likelihood's mean and covariance", {
  cal <- ar_emulator(2L)$cal
  eta <- c(0.35, 0.55)
  y <- emulator_simulate(cal, eta, n = 4000, method = "independent", draws = 2, seed = 3)
  pred <- spDBL:::predict_calibration(eta, 2, cal, covariance = "full")
  for (t in seq_len(cal$T)) {
    x <- y[1, , t, ]
    C <- spDBL:::.cal_time_covariance(pred, t)
    expect_lt(max(abs(colMeans(x) - pred$mu[t, ]) / sqrt(diag(C))), 0.1)
    expect_lt(max(abs(stats::cov(x) - C)) / max(diag(C)), 0.1)
  }
})

test_that("the rollout mean equals the exact prediction given known AR rows", {
  for (ar in 1:2) {
    fx <- ar_emulator(ar)
    cal <- fx$cal
    i <- 3L                                   # a training run's own trajectory
    eta <- fx$input[i, ] + c(0.02, -0.03)     # at a nearby untried input
    run <- lapply(fx$responses, function(r) r[i, , drop = FALSE])
    index <- data.frame(block_no = seq_len(cal$B), U = 1L, D = 1L,
                        L = cal$block_cols[, 1], R = cal$block_cols[, cal$C])
    F_new <- if (ar == 2) spDBL:::gen_F_ls_AR2_EP(run, cal$T, cal$B, index) else
      spDBL:::gen_F_ls_AR1_EP(run, cal$T, cal$B, index)
    m <- 2L
    exact <- spDBL:::FFBS_predict_exact(Y = cal$Y, F_ls = cal$F_ls, F_new_ls = F_new,
      input = cal$input, input_new = eta, nT = cal$E, phi_para = cal$phi_para,
      gp_sigma2 = cal$gp_sigma2, gp_tau2 = cal$gp_tau2,
      theta = spDBL:::.cal_theta_draw(cal, m), V_chol = cal$V_chol,
      residual_weights = spDBL:::.cal_residual_weights(cal, m), return_covariance = TRUE)
    fields <- do.call(rbind, spDBL:::recover_from_EP_exact(exact$mean, cal$T, cal$E,
                                                         cal$block_cols))
    draw <- list(theta = spDBL:::.cal_theta_draw(cal, m),
                 weights = spDBL:::.cal_residual_weights(cal, m))
    terms <- spDBL:::.emulator_input_terms(cal, eta)
    y <- do.call(rbind, run)
    mu <- t(vapply(seq_len(cal$T), function(t) spDBL:::.rollout_mean(cal, draw, terms$J, y, t),
                   numeric(cal$S)))
    expect_equal(mu, unname(fields), tolerance = 1e-12)
    expect_equal(terms$factor, exact$input_covariance[1, 1], tolerance = 1e-12)
  }
})

test_that("rollout innovations have the emulator covariance", {
  cal <- ar_emulator(2L)$cal
  eta <- c(0.45, 0.65)
  m <- 1L
  y <- emulator_simulate(cal, eta, n = 4000, method = "rollout", draws = m, seed = 4)
  draw <- list(theta = spDBL:::.cal_theta_draw(cal, m),
               weights = spDBL:::.cal_residual_weights(cal, m))
  terms <- spDBL:::.emulator_input_terms(cal, eta)
  C <- cal$posterior$sigma2[m] * terms$factor * spDBL:::.cal_R_field(cal)
  for (t in seq_len(cal$T)) {
    resid <- t(vapply(seq_len(4000), function(k)
      y[1, k, t, ] - spDBL:::.rollout_mean(cal, draw, terms$J, y[1, k, , ], t),
      numeric(cal$S)))
    expect_lt(max(abs(colMeans(resid)) / sqrt(diag(C))), 0.1)
    expect_lt(max(abs(stats::cov(resid) - C)) / max(diag(C)), 0.1)
  }
})

test_that("emulator_simulate rejects invalid arguments", {
  cal <- ar_emulator(2L)$cal
  expect_error(emulator_simulate(list(), c(0.5, 0.5)), "calibration_prepare")
  expect_error(emulator_simulate(cal, c(0.5, 0.5, 0.5)), "one finite column")
  expect_error(emulator_simulate(cal, c(0.5, NA)), "one finite column")
  expect_error(emulator_simulate(cal, c(1.5, 0.5)), "bounds")
  expect_error(emulator_simulate(cal, c(0.5, 0.5), n = 0), "positive integer")
  expect_error(emulator_simulate(cal, c(0.5, 0.5), n = 1.5), "positive integer")
  expect_error(emulator_simulate(cal, c(0.5, 0.5), draws = 99), "draw indices")
  expect_error(emulator_simulate(cal, c(0.5, 0.5), locations = c(1, 1)), "locations")
  expect_error(emulator_simulate(cal, c(0.5, 0.5), locations = 9), "locations")
  fixture <- calibration_fixture()$emulator     # a custom, non-AR design
  expect_error(emulator_simulate(fixture, c(0.4, 0.6), method = "rollout"), "AR_choice")
  expect_identical(dim(emulator_simulate(fixture, c(0.4, 0.6), seed = 1)),
                   c(1L, 1L, fixture$T, fixture$S))
})
