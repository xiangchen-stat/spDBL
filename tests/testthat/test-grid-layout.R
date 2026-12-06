# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

# Smooth fields (Gaussian bumps) stored column by column with `rows`
# locations per column: a time-indexed list of n x (rows * cols) matrices.
bump_fields <- function(n, rows, cols, seed, times = 4) {
  set.seed(seed)
  r <- rep(seq_len(rows), times = cols)
  c <- rep(seq_len(cols), each = rows)
  centre <- cbind(stats::runif(n, 1, rows), stats::runif(n, 1, cols), stats::runif(n, 1.5, 3))
  lapply(seq_len(times), function(t) t(vapply(seq_len(n), function(i)
    t * exp(-((r - centre[i, 1])^2 + (c - centre[i, 2])^2) / (2 * centre[i, 3]^2)),
    numeric(rows * cols))))
}

test_that("fields stored with Nx locations per column are recognised", {
  for (g in list(c(6, 10), c(10, 6), c(4, 12))) {
    Nx <- g[1]; Ny <- g[2]
    # emulator_learn()'s layout: Ny locations per column.
    expect_false(.site_order_suspect(bump_fields(8, Ny, Nx, 1), Nx, Ny))
    # gen_pde()'s layout passed unswapped: Nx locations per column.
    expect_true(.site_order_suspect(bump_fields(8, Nx, Ny, 1), Nx, Ny))
  }
})

test_that("square and narrow grids are not checked", {
  expect_false(.site_order_suspect(bump_fields(8, 7, 7, 2), 7, 7))
  expect_false(.site_order_suspect(bump_fields(8, 2, 9, 2), 9, 2))
  expect_false(.site_order_suspect(bump_fields(8, 1, 6, 2), 6, 1))
})

test_that("emulator_learn() warns about fields stored the other way round", {
  input <- cbind(seq(0.1, 0.9, length.out = 8), rev(seq(0.2, 0.8, length.out = 8)))
  Nx <- 6; Ny <- 10
  expect_warning(emulator_learn(input, bump_fields(8, Nx, Ny, 3), Nx = Nx, Ny = Ny,
                                AR_choice = 1, nsam = 2, seed = 1), "locations per grid column")
  expect_no_warning(emulator_learn(input, bump_fields(8, Ny, Nx, 3), Nx = Nx, Ny = Ny,
                                   AR_choice = 1, nsam = 2, seed = 1))
})

test_that("gen_pde() output needs its Nx and Ny swapped for emulator_learn()", {
  skip_if_not_installed("deSolve")
  skip_if_not_installed("ReacTran")
  skip_on_cran()
  set.seed(4)
  Nx <- 6; Ny <- 10
  X <- cbind(stats::runif(8, 2, 4), stats::runif(8, 0.2, 0.4), 0, stats::runif(8, 0, 0.2), 0)
  sims <- lapply(seq_len(8), function(i) gen_pde(X[i, ], Nx, Ny, 1e4, 8))
  Y <- lapply(2:8, function(t) t(vapply(sims, function(s) s[t, ], numeric(Nx * Ny))))
  # Column x + (y - 1) * Nx is cell (x, y): the infections start at
  # (round(Nx / 10), round(Ny / 10)) = (1, 1) and (Nx / 2, Ny / 2) = (3, 5).
  expect_identical(unname(which(sims[[1]][1, ] > 0)), as.integer(c(1, 3 + (5 - 1) * Nx)))
  expect_true(.site_order_suspect(Y, Nx, Ny))
  expect_false(.site_order_suspect(Y, Ny, Nx))
  expect_no_warning(emulator_learn(X[, c(1, 2, 4)], Y, Nx = Ny, Ny = Nx,
                                   AR_choice = 1, nsam = 2, seed = 1))
})
