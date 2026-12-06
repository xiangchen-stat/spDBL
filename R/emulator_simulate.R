# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

#' Simulate fields from a prepared emulator at new inputs
#'
#' Draws simulator-like output fields at untried inputs from the emulator's
#' posterior predictive, without running the simulator. Each field uses one
#' emulator posterior draw (coefficients and variance), and given that draw
#' it is Gaussian. Fields drawn with random draws therefore integrate over
#' the emulator's uncertainty. Typical uses are training data for amortized
#' inference (Banerjee et al. 2025, Section 8) and checks of the emulator's
#' joint predictive against held-out simulator runs.
#'
#' Two ways of forming the autoregressive design rows at a new input:
#' * `"independent"`: the rows predicted by the offline design GP, as in
#'   [calibration_fit()]. At each time the field is Gaussian with the mean
#'   and covariance of the calibration likelihood, which includes the design
#'   GP's predictive variance unless
#'   `calibration_prepare(design_uncertainty = FALSE)`. Times are drawn
#'   independently, so the fields have exactly the per-time distributions
#'   that calibration uses, but no dependence across times beyond the mean.
#' * `"rollout"`: the rows are built from the field's own earlier times, as
#'   when the simulator runs: the AR(2) row of a block at time t holds the
#'   field at the block's sites at times t - 2 and t - 1, and the row of ones
#'   before the first time, as in [emulator_learn()]. Each time is Gaussian
#'   given the earlier ones, with the emulator covariance (no design-GP term,
#'   since the rows are known). The fields are temporally dependent, and
#'   errors propagate through the lags.
#'
#' @param object Prepared emulator from [calibration_prepare()].
#' @param eta Input vector (one input) or matrix (one input per row) in
#'   training-column order, within the calibration bounds (fixed parameters
#'   at their fixed values).
#' @param n Number of fields per input.
#' @param method `"independent"` or `"rollout"`; see Details.
#' @param draws Emulator draws: a vector recycled to, or a matrix of, one draw
#'   per field (`nrow(eta)` by `n`, column-major), or `NULL` to sample draws
#'   uniformly with replacement.
#' @param locations Original-grid indices of the returned sites.
#' @param seed Optional seed, local to the call; `NULL` uses and advances the
#'   global random-number stream.
#' @return An array of dimension `c(nrow(eta), n, T, length(locations))`
#'   (inputs, fields, times, sites), with attributes `"draws"` (the
#'   `nrow(eta)` by `n` matrix of emulator draws used) and `"method"`.
#' @seealso [calibration_prepare()], [calibration_fit()], [calibration_validate()]
#' @examples
#' \donttest{
#' data("dt_calibration")
#' d <- dt_calibration
#' em <- emulator_learn(d$training$input, d$training$responses, d$Nx, d$Ny,
#'   covariance = "sigma2R", episode_window = 2, nsam = 2, seed = 1)
#' cal <- calibration_prepare(em, d$lower, d$upper)
#' y <- emulator_simulate(cal, d$truth$eta, n = 2, method = "rollout", seed = 1)
#' dim(y)  # inputs x fields x times x sites
#' }
#' @export
emulator_simulate <- function(object, eta, n = 1L, method = c("independent", "rollout"),
                              draws = NULL, locations = seq_len(object$S), seed = NULL) {
  method <- match.arg(method)
  if (!inherits(object, "spDBL_calibration_input"))
    stop("object must come from calibration_prepare()")
  if (is.null(dim(eta))) eta <- matrix(eta, nrow = 1)
  eta <- as.matrix(eta)
  if (!nrow(eta) || ncol(eta) != ncol(object$input) || any(!is.finite(eta)))
    stop("eta must have one finite column per training parameter")
  lower <- object$predictor$lower
  upper <- object$predictor$upper
  if (any(sweep(eta, 2, lower, "<")) || any(sweep(eta, 2, upper, ">")))
    stop("eta exceeds the calibration bounds")
  if (length(n) != 1L || !is.finite(n) || n < 1 || n != as.integer(n))
    stop("n must be a positive integer")
  n <- as.integer(n)
  if (!length(locations) || anyDuplicated(locations) ||
      any(!locations %in% seq_len(object$S))) stop("Invalid locations")
  if (method == "rollout" && !isTRUE(object$AR_choice %in% c(1, 2)))
    stop("method = 'rollout' needs the autoregressive design of emulator_learn() ",
         "(AR_choice 1 or 2)")
  restore_seed <- .cal_seed(seed)
  on.exit(restore_seed(), add = TRUE)
  K <- nrow(eta) * n
  draws <- if (is.null(draws)) sample.int(object$M, K, replace = TRUE) else
    rep_len(as.integer(draws), K)
  if (anyNA(draws) || any(draws < 1L | draws > object$M))
    stop("draws must be emulator draw indices")
  draws <- matrix(draws, nrow(eta), n)
  out <- array(NA_real_, c(nrow(eta), n, object$T, length(locations)))
  L_R <- if (method == "rollout") .cal_psd_factor(.cal_R_field(object), "R_field")
  # Fields are generated input by input, and within an input in field order.
  # Per-draw quantities are computed once: the predictive and its factors per
  # (input, draw) for "independent", the coefficients and residual weights
  # per draw for "rollout".
  per_draw <- list()
  for (i in seq_len(nrow(eta))) {
    per_input <- list()
    terms <- if (method == "rollout") .emulator_input_terms(object, eta[i, ])
    for (j in seq_len(n)) {
      m <- draws[i, j]
      key <- as.character(m)
      if (method == "independent") {
        if (is.null(per_input[[key]]))
          per_input[[key]] <- .independent_factors(object, eta[i, ], m, locations)
        p <- per_input[[key]]
        out[i, j, , ] <- p$mu + t(vapply(p$L, function(L)
          drop(L %*% stats::rnorm(ncol(p$mu))), numeric(ncol(p$mu))))
      } else {
        if (is.null(per_draw[[key]]))
          per_draw[[key]] <- list(theta = .cal_theta_draw(object, m),
                                  weights = .cal_residual_weights(object, m))
        out[i, j, , ] <- .simulate_rollout(object, m, per_draw[[key]], terms,
                                           L_R)[, locations, drop = FALSE]
      }
    }
  }
  attr(out, "draws") <- draws
  attr(out, "method") <- method
  out
}

# The calibration likelihood's model at eta for draw m: the mean field and a
# factor of the covariance at each time (times are independent).
.independent_factors <- function(object, eta, m, locations) {
  pred <- predict_calibration(eta, m, object, locations, covariance = "full")
  list(mu = pred$mu, L = lapply(seq_len(nrow(pred$mu)), function(t)
    .cal_psd_factor(.cal_time_covariance(pred, t), "emulator covariance")))
}

# Input-GP terms of a new input: the cross-covariance J with the training
# inputs (no nugget) and the conditional variance factor, as in
# FFBS_predict_exact().
.emulator_input_terms <- function(object, eta) {
  J <- object$gp_sigma2 * exp(-object$phi_para *
    sqrt(colSums((t(object$input) - as.numeric(eta))^2)))
  factor <- object$gp_sigma2 + object$gp_tau2 -
    sum(forwardsolve(t(object$V_chol), J)^2)
  if (factor <= 0) stop("Nonpositive emulator conditional variance")
  list(J = J, factor = factor)
}

# Emulator mean of the whole field at time t of trajectory y (T x S, the
# times before t filled in) for one draw: block b's AR row from its own sites
# at the earlier times (ones before the first time), times the draw's
# coefficients, plus the kriged training residuals.
.rollout_mean <- function(object, draw, J, y, t) {
  mu <- numeric(object$S)
  ones <- rep(1, object$C)
  for (b in seq_len(object$B)) {
    e <- (t - 1L) * object$B + b
    cols <- object$block_cols[b, ]
    lag <- function(k) if (t - k >= 1L) y[t - k, cols] else ones
    row <- if (object$AR_choice == 2) c(lag(2L), lag(1L)) else lag(1L)
    mu[cols] <- drop(row %*% draw$theta[[e]] + crossprod(J, draw$weights[[e]]))
  }
  mu
}

# One autoregressive field for draw m at all sites, given the input-GP terms
# of its input.
.simulate_rollout <- function(object, m, draw, terms, L_R) {
  sd <- sqrt(object$posterior$sigma2[m] * terms$factor)
  y <- matrix(NA_real_, object$T, object$S)
  for (t in seq_len(object$T)) {
    y[t, ] <- .rollout_mean(object, draw, terms$J, y, t) +
      sd * drop(L_R %*% stats::rnorm(object$S))
  }
  y
}
