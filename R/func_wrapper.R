# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

#' Prepare PDE emulator training and testing data from CSV files
#'
#' Reads a matrix of PDE input parameters and a set of PDE output CSV files,
#' splits the inputs into training and testing sets, and reshapes the simulator
#' outputs into time-indexed lists for emulator fitting and evaluation.
#'
#' The function assumes that each file in \code{file_data} contains a matrix
#' whose rows correspond to time steps and whose columns correspond to spatial
#' locations. The number of time steps is inferred from the first PDE output
#' file.
#'
#' @param file_para Character scalar. Path to a CSV file containing the PDE
#'   input parameter matrix. Rows correspond to simulator runs.
#' @param file_data Character vector. Paths to CSV files containing PDE outputs,
#'   one file per simulator run. The length should match the number of rows in
#'   \code{file_para}.
#' @param prop_train Numeric scalar in \eqn{(0, 1)}. Proportion of simulator
#'   runs used for training. Defaults to \code{0.8}.
#'
#' @return A named list with:
#'   \describe{
#'     \item{pde_para_train}{Numeric matrix of training input parameters.}
#'     \item{pde_para_test}{Numeric matrix of testing input parameters.}
#'     \item{dt_pde_train}{Named list of training PDE outputs by time step.}
#'     \item{dt_pde_test}{Named list of testing PDE outputs by time step.}
#'     \item{n_train}{Integer. Number of training simulator runs.}
#'     \item{n_test}{Integer. Number of testing simulator runs.}
#'   }
#'
#' @seealso \code{\link{emulator_learn}}, \code{\link{emulator_predict}}
#' @importFrom utils read.csv
#' @examples
#' data("dt_emulation")
#' d <- dt_emulation
#' dir <- tempfile("spdbl_")
#' dir.create(dir)
#' file_para <- file.path(dir, "para.csv")
#' utils::write.csv(d$pde_para_train[1:5, ], file_para, row.names = FALSE)
#' file_data <- file.path(dir, paste0("run_", 1:5, ".csv"))
#' for (i in 1:5) utils::write.csv(t(sapply(d$dt_pde_train, function(y) y[i, ])),
#'                                 file_data[i], row.names = FALSE)
#' dat <- prepare_data(file_para, file_data, prop_train = 0.6)
#' c(n_train = dat$n_train, n_test = dat$n_test)
#' dim(dat$dt_pde_train$T1)
#' unlink(dir, recursive = TRUE)
#' @export
prepare_data <- function(file_para, file_data, prop_train = 0.8){
  pde_para <- as.matrix(read.csv(file = file_para))
  n_input <- dim(pde_para)[1]
  n_train <- round(n_input * prop_train)
  n_test <- n_input - n_train
  if (n_train < 1 || n_test < 1)
    stop("prop_train must leave at least one training run and one test run")
  pde_para_train <- pde_para[1:n_train, , drop = FALSE]
  pde_para_test <- pde_para[(n_train + 1):n_input, , drop = FALSE]
  
  # manipulate new data
  dat_pde <- list()
  for (i in 1:n_input) {
    dat_pde[[i]] <- as.matrix(read.csv(file = file_data[i]))
  }
  nT <- nrow(dat_pde[[1]])
  
  # transform the pde train data
  # read in transformed train data
  dt_pde_train <- list()
  for (i in 1:nT) {
    temp <- c()
    for (j in 1:n_train) {
      temp <- rbind(temp, dat_pde[[j]][i,])
    }
    dt_pde_train[[i]] <- temp
  }
  names(dt_pde_train) <- paste0("T", seq(1:nT))
  
  # transform the pde test data
  # read in transformed test data
  dt_pde_test <- list()
  for (i in 1:nT) {
    temp <- c()
    for (j in (n_train + 1):n_input) {
      temp <- rbind(temp, dat_pde[[j]][i,])
    }
    dt_pde_test[[i]] <- temp
  }
  names(dt_pde_test) <- paste0("T", seq(1:nT))
  
  return(list(
    pde_para_train = pde_para_train,
    pde_para_test = pde_para_test,
    dt_pde_train = dt_pde_train,
    dt_pde_test = dt_pde_test,
    n_train = n_train,
    n_test = n_test
  ))
}


#' Fit an FFBS-based dynamic emulator
#'
#' Fits an episode-based emulator to saved simulator runs. The default
#' inverse-Wishart model is retained for compatibility. Use
#' covariance = "sigma2R" for scalar-variance coefficient samples that can
#' be passed to [calibration_prepare()].
#'
#' @param pde_para_train Finite numeric matrix of training parameter inputs.
#' @param dt_pde_train Time-indexed list of training response matrices, with
#'   simulator runs in rows and grid locations in columns. Each row is a field
#'   on a grid of `Ny` rows and `Nx` columns stored column by column, so that
#'   `matrix(field, Ny, Nx)` is the grid (see Grid layout).
#' @param Nx,Ny Number of grid columns (`Nx`) and rows (`Ny`).
#' @param F_ls_train "default" or a list of episode design matrices.
#' @param F_ls_test Unused compatibility argument.
#' @param N_people Population scale recorded in the emulator metadata.
#' @param nsam Positive integer number of posterior coefficient draws.
#' @param AR_choice Autoregressive order, 1 or 2.
#' @param episode_window Number of grid columns per spatial block, each of
#'   `Ny` locations; must divide `Nx`.
#' @param gp_tune Positive range tuning factor.
#' @param gp_sigma2,gp_tau2 Positive input/spatial kernel amplitude and nugget.
#' @param covariance "iw" (default) or "sigma2R".
#' @param R_episode,R_field Optional spatial covariance matrices for one block
#'   and for the full grid. `R_episode` defaults to the exponential kernel over
#'   the sites of a block. `R_field` is used only by calibration. Unless it is
#'   supplied it is not formed here, since an S x S matrix costs
#'   \eqn{O(S^2)} memory and its check \eqn{O(S^3)} time; calibration builds
#'   the same exponential kernel at the observed sites when it needs it.
#' @param seed Optional local RNG seed. NULL follows the session RNG.
#' @param verbose Whether to report progress.
#' @param keep_draws If TRUE (default), store every coefficient draw. If FALSE
#'   (marginal sampling only), store only where each episode's draws start in
#'   the random-number stream and regenerate identical draws when prediction or
#'   calibration needs them. This removes the largest part of a large
#'   emulator's memory at the cost of re-drawing (about the original sampling
#'   time per full pass over the draws). Each episode then costs about 2.5 KB
#'   instead of its draws, so it pays off once an episode's draws exceed that.
#' @param sampling "marginal" (default) uses smoothed episode marginals
#'   conditional on a shared covariance draw, following Eq. (9) and Algorithm 4.
#'   "joint" uses backward conditionals to preserve dependence across episodes.
#' @return An object of class spDBL_emulator, retaining para_ffbs,
#'   res_ffbs, and a complete setup list for prediction and calibration.
#' @section Grid layout:
#' Location `k` of a field is in grid row `(k - 1) %% Ny + 1` and grid column
#' `(k - 1) %/% Ny + 1`: the row index varies fastest. Spatial blocks are
#' `episode_window` whole columns, and the block correlation, the field
#' coordinates used by calibration and the grid coordinates of
#' [calibration_predict()] all follow this layout.
#'
#' [gen_pde()] and `deSolve::ode.2D()` store a field the other way round,
#' with their first grid index varying fastest: `gen_pde(Nx = a, Ny = b)`
#' returns fields with `a` locations per column. Pass its output as
#' `emulator_learn(..., Nx = b, Ny = a)`. On square grids the two layouts
#' coincide. On rectangular grids at least three locations wide,
#' `emulator_learn()` warns when the fields look stored the other way round.
#' The check compares how smooth the fields are under each layout; it can
#' miss near-square or narrow grids, so it does not replace getting the
#' layout right.
#' @seealso [emulator_predict()], [calibration_prepare()]
#' @examples
#' data("dt_emulation")
#' d <- dt_emulation
#' em <- emulator_learn(d$pde_para_train, d$dt_pde_train, Nx = 10, Ny = 10,
#'                      nsam = 5, seed = 1)
#' class(em)
#' c(n_train = em$setup$n_train, episodes = em$setup$nT, locations = em$setup$N_sp)
#' @export
emulator_learn <- function(pde_para_train, dt_pde_train, Nx, Ny,
    F_ls_train = "default", F_ls_test = "default", N_people = 10000,
    nsam = 10, AR_choice = 2, episode_window = 1, gp_tune = 0.5,
    gp_sigma2 = 1.1, gp_tau2 = 1e-4, covariance = c("iw", "sigma2R"),
    R_episode = NULL, R_field = NULL, seed = NULL, verbose = FALSE,
    sampling = c("marginal", "joint"), keep_draws = TRUE) {
  covariance <- match.arg(covariance)
  sampling <- match.arg(sampling)
  if (!isTRUE(keep_draws) && !isFALSE(keep_draws))
    stop("keep_draws must be TRUE or FALSE")
  if (!keep_draws && sampling != "marginal")
    stop("keep_draws = FALSE needs sampling = \"marginal\"")
  restore_seed <- .cal_seed(seed)
  on.exit(restore_seed(), add = TRUE)
  pde_para_train <- as.matrix(pde_para_train)
  ints <- c(Nx, Ny, nsam, episode_window)
  if (any(!is.finite(ints)) || any(ints < 1) || any(ints != as.integer(ints)) ||
      Nx %% episode_window != 0 || !AR_choice %in% c(1, 2) ||
      any(!is.finite(c(gp_tune, gp_sigma2, gp_tau2))) ||
      min(gp_tune, gp_sigma2, gp_tau2) <= 0)
    stop("Invalid grid, blocking, sampling, or kernel settings")
  n_train <- nrow(pde_para_train)
  nT_ori <- length(dt_pde_train)
  S <- as.integer(Nx * Ny)
  if (n_train < 2L || !ncol(pde_para_train) || any(!is.finite(pde_para_train)) ||
      nT_ori < 1L || !all(vapply(dt_pde_train, function(y)
        is.matrix(y) && identical(dim(y), c(n_train, S)) &&
          all(is.finite(y)), logical(1))))
    stop("Training inputs and time-indexed response matrices have incompatible dimensions")
  .warn_site_order(dt_pde_train, Nx, Ny)
  C <- as.integer(Ny * episode_window)
  B <- as.integer(S / C)
  ind_sp <- data.frame(row = rep(seq_len(Ny), times = Nx),
                       col = rep(seq_len(Nx), each = Ny))
  ind <- generate.grid.rowsnake(n_train, S, n_train, C)
  block_cols <- t(vapply(seq_len(B), function(b)
    seq.int(ind[b, 4], ind[b, 5]), integer(C)))
  input_distance <- max(stats::dist(pde_para_train))
  if (input_distance <= 0) stop("At least two distinct training inputs are required")
  phi_para <- 3 / (gp_tune * input_distance)
  block_distance <- if (C > 1L) max(stats::dist(ind_sp[block_cols[1, ], ])) else 0
  phi_sp <- if (block_distance > 0) 3 / (gp_tune * block_distance) else 1
  kernel <- function(x, phi) gp_sigma2 * exp(-phi * as.matrix(stats::dist(x))) +
    diag(gp_tau2, nrow(x))
  V <- kernel(pde_para_train, phi_para)
  if (is.null(R_episode)) R_episode <- kernel(ind_sp[block_cols[1, ], , drop = FALSE], phi_sp)
  if (!identical(dim(R_episode), c(C, C)) ||
      (!is.null(R_field) && !identical(dim(R_field), c(S, S))))
    stop("Spatial covariance dimensions do not match the block and grid")
  .cal_spd(R_episode, "R_episode")
  if (!is.null(R_field)) .cal_spd(R_field, "R_field")
  if (identical(F_ls_train, "default")) {
    F_ls_train <- if (AR_choice == 2)
      gen_F_ls_AR2_EP(dt_pde_train, nT_ori, B, ind) else
      gen_F_ls_AR1_EP(dt_pde_train, nT_ori, B, ind)
  }
  Y <- unlist(lapply(dt_pde_train, function(y) lapply(seq_len(B),
    function(b) y[, block_cols[b, ], drop = FALSE])), recursive = FALSE)
  E <- length(Y)
  if (!is.list(F_ls_train) || length(F_ls_train) != E ||
      !all(vapply(F_ls_train, function(f)
        is.matrix(f) && nrow(f) == n_train && all(is.finite(f)), logical(1))) ||
      length(unique(vapply(F_ls_train, ncol, integer(1)))) != 1L)
    stop("Supply one compatible design matrix per episode")
  P <- ncol(F_ls_train[[1]])
  G <- W <- diag(P)
  prior <- list(m0 = matrix(1, P, C), M0 = diag(P), n0 = P + 3,
                D0 = if (covariance == "iw") diag(C) else P + C)
  args <- c(list(Y = Y, F_ls = F_ls_train, G_ls = G, W_ls = W,
    V_ls = V, nT = E, verbose = verbose), prior)
  para_ffbs <- if (covariance == "iw") do.call(FFBS, args) else
    do.call(FFBS_sigma2R, c(args, list(R = R_episode)))
  res_ffbs <- if (covariance == "iw")
    FFBS_sampling(nsam, para_ffbs, F_ls_train, G, E, verbose = verbose,
                  sampling = sampling, keep_draws = keep_draws) else
    FFBS_sampling_sigma2R(nsam, para_ffbs, F_ls_train, G, E, R_episode,
                          verbose = verbose, sampling = sampling, keep_draws = keep_draws)
  structure(list(para_ffbs = para_ffbs, res_ffbs = res_ffbs,
    setup = list(version = 1L, covariance = covariance, sampling_method = sampling,
      Nx = Nx, Ny = Ny,
      pde_para_train = pde_para_train, N_people = N_people,
      AR_choice = AR_choice, episode_window = episode_window,
      n_train = n_train, nT = E, nT_ori = nT_ori, n_b = B, N_sp = S,
      bnrow = n_train, bncol = C, fncol = S, ind_sp = ind_sp, ind = ind,
      block_cols = block_cols, nsam = nsam, Y = Y, F_ls = F_ls_train,
      G_ls = G, W_ls = W, V = V, R_episode = R_episode, R_field = R_field,
      prior = prior, phi_para = phi_para, phi_sp = phi_sp,
      gp_tune = gp_tune, gp_sigma2 = gp_sigma2, gp_tau2 = gp_tau2,
      seed = seed, spDBL_version = .spdbl_version())),
    class = "spDBL_emulator")
}

#' Predict simulator output from a fitted emulator
#'
#' With an ordinary [emulator_learn()] result, supply either new design
#' matrices or saved simulator outputs used to construct them. With a
#' [calibration_prepare()] result, the offline GP supplies those rows and
#' dt_pde_test is unnecessary.
#'
#' @param emulator An emulator or prepared calibration-input object.
#' @param input_new Matrix or vector of new mechanistic parameter inputs.
#' @param dt_pde_test Optional saved responses at new inputs, used only to
#'   construct default AR designs for an ordinary emulator.
#' @param F_new_ls "default" or explicit episode design matrices.
#' @param MC If TRUE, return coefficient-conditioned mean samples, not full
#'   draws of the emulator field. If FALSE, return smoothed means for an
#'   ordinary emulator, or draw-averaged means for a prepared emulator.
#' @return A time-indexed list of matrices, or arrays with a final posterior
#'   draw dimension when MC = TRUE.
#' @seealso [FFBS_predict_exact()], [calibration_predict()]
#' @examples
#' data("dt_emulation")
#' d <- dt_emulation
#' em <- emulator_learn(d$pde_para_train, d$dt_pde_train, Nx = 10, Ny = 10,
#'                      nsam = 5, seed = 1)
#' pred <- emulator_predict(em, d$pde_para_test, dt_pde_test = d$dt_pde_test)
#' dim(pred[[2]])
#' sqrt(mean((unlist(pred) - unlist(d$dt_pde_test))^2))
#' @export
emulator_predict <- function(emulator, input_new, dt_pde_test = NULL,
                             F_new_ls = "default", MC = FALSE) {
  if (is.null(dim(input_new))) input_new <- matrix(input_new, nrow = 1)
  input_new <- as.matrix(input_new)
  if (inherits(emulator, "spDBL_calibration_input")) {
    n <- nrow(input_new)
    out <- lapply(seq_len(emulator$T), function(t)
      array(NA_real_, c(n, emulator$S, emulator$M)))
    # Draw-outer order reuses the cached residual weights of each draw.
    for (m in seq_len(emulator$M)) for (i in seq_len(n)) {
      mu <- predict_calibration(input_new[i, ], m, emulator, covariance = "none")$mu
      for (t in seq_len(emulator$T)) out[[t]][i, , m] <- mu[t, ]
    }
    return(lapply(out, function(a)
      if (MC) a else matrix(apply(a, c(1, 2), mean), n, emulator$S)))
  }
  s <- emulator$setup
  nT_ori <- s$nT_ori
  if (identical(F_new_ls, "default"))
    F_new_ls <- .emulator_default_designs(emulator, input_new, dt_pde_test)
  args <- list(Y = s$Y, F_ls = s$F_ls, F_new_ls = F_new_ls,
    input = s$pde_para_train, input_new = input_new, nT = s$nT,
    phi_para = s$phi_para, gp_sigma2 = s$gp_sigma2, gp_tau2 = s$gp_tau2)
  if (MC) {
    episodic <- if (inherits(emulator$res_ffbs, "spDBL_lazy_draws"))
      do.call(.predict_mc_regenerated, c(list(emulator = emulator), args)) else
      do.call(FFBS_predict_MC, c(args, list(nsam = s$nsam, res_ffbs = emulator$res_ffbs)))
    recover_from_EP_MC(episodic, nT_ori, s$nT, s$nsam)
  } else {
    episodic <- do.call(FFBS_predict_exact, c(args, list(para_ffbs = emulator$para_ffbs)))
    recover_from_EP_exact(episodic, nT_ori, s$nT, block_cols = s$block_cols)
  }
}
