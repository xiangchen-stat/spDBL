# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

# Site order on the grid. emulator_learn() takes each field as a grid of Ny
# rows and Nx columns stored column by column: location k is in row
# (k - 1) %% Ny + 1 and column (k - 1) %/% Ny + 1. gen_pde() and
# deSolve::ode.2D() store a field with their first index fastest, so
# gen_pde(Nx = a, Ny = b) has a locations per column and must be passed as
# emulator_learn(Nx = b, Ny = a). On square grids the two orders coincide.

# Mean squared difference between neighbouring locations if each field (a
# row of Y) is stored column by column with `n_rows` locations per column.
.grid_roughness <- function(Y, n_rows) {
  S <- ncol(Y)
  across <- Y[, -seq_len(n_rows), drop = FALSE] - Y[, seq_len(S - n_rows), drop = FALSE]
  k <- seq_len(S - 1L)
  k <- k[k %% n_rows != 0L]
  down <- Y[, k + 1L, drop = FALSE] - Y[, k, drop = FALSE]
  (sum(across^2) + sum(down^2)) / (length(across) + length(down))
}

# Mean squared step between locations k and k + 1 where k is a multiple of n
# but not of m: where one column ends and the next begins if columns hold n
# locations.
.grid_column_ends <- function(Y, n, m) {
  k <- seq_len(ncol(Y) - 1L)
  k <- k[k %% n == 0L & k %% m != 0L]
  if (!length(k)) return(NA_real_)
  mean((Y[, k + 1L, drop = FALSE] - Y[, k, drop = FALSE])^2)
}

# TRUE when the fields in Y (a list of matrices with locations in columns)
# look stored with Nx locations per column (gen_pde()'s order) rather than Ny
# (emulator_learn()'s). Two signals must agree: neighbours differ much less
# under the other order, and the large steps where columns end fall at
# multiples of Nx, not of Ny. The thresholds were set on simulated fields:
# no false alarm on correctly stored smooth, anisotropic or noise fields, at
# the price of missing some near-square or narrow grids. Square grids and
# grids under 3 locations wide are not checked.
.site_order_suspect <- function(Y, Nx, Ny) {
  if (Nx == Ny || min(Nx, Ny) < 3L) return(FALSE)
  rough <- mean(vapply(Y, .grid_roughness, numeric(1), n_rows = Nx)) /
    mean(vapply(Y, .grid_roughness, numeric(1), n_rows = Ny))
  ends <- mean(vapply(Y, .grid_column_ends, numeric(1), n = Nx, m = Ny)) /
    mean(vapply(Y, .grid_column_ends, numeric(1), n = Ny, m = Nx))
  if (!is.finite(rough)) return(FALSE)
  if (is.finite(ends)) ends > 3 && rough < 0.5 else rough < 0.3
}

.warn_site_order <- function(Y, Nx, Ny) {
  if (isTRUE(.site_order_suspect(Y, Nx, Ny)))
    warning(sprintf(paste0(
      "The training fields look stored with %d locations per grid column, ",
      "as gen_pde() and deSolve::ode.2D() store an Nx x Ny grid, but ",
      "emulator_learn() takes Ny = %d locations per column (an Ny x Nx grid ",
      "stored column by column). On a rectangular grid its blocks and ",
      "spatial coordinates would then be wrong. For output of ",
      "gen_pde(Nx = a, Ny = b), call emulator_learn(..., Nx = b, Ny = a)."),
      Nx, Ny), call. = FALSE)
  invisible(NULL)
}
