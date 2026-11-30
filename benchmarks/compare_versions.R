# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

# Do two versions of spDBL give the same results? Run every help-page example
# and a reduced Listing 1 workflow (both emulator covariances, a Stan
# calibration from mode starts with checkpoints, and predictions at observed,
# held-out and off-grid locations) on the
# spDBL installed in a library, saving everything they create; then compare
# two such runs object by object with identical().
#   Rscript benchmarks/compare_versions.R run <library> <out.rds> [work dir]
#   Rscript benchmarks/compare_versions.R compare <old.rds> <new.rds>
# Functions, environments and pointers are replaced by placeholders, ggplot
# objects by their built data, temporary paths by "<tmp>", and the CSV files
# an example leaves behind (out-of-core results) are compared by content.
# hoffman2/compare_versions.sh runs both versions and the comparison.
args <- commandArgs(TRUE)

sanitize <- function(x, depth = 0L) {
  if (depth > 60L) return("<too deep>")
  if (is.function(x)) return("<function>")
  if (is.environment(x)) return("<environment>")
  if (typeof(x) %in% c("externalptr", "weakref", "bytecode", "promise"))
    return(paste0("<", typeof(x), ">"))
  if (inherits(x, "ggplot")) {
    b <- tryCatch(ggplot2::ggplot_build(x)$data,
                  error = function(e) paste("ggplot_build error:", conditionMessage(e)))
    return(sanitize(b, depth + 1L))
  }
  if (isS4(x)) {
    s <- methods::slotNames(x)
    out <- lapply(s, function(n) sanitize(methods::slot(x, n), depth + 1L))
    names(out) <- s
    return(structure(out, s4class = class(x)))
  }
  a <- attributes(x)
  if (is.list(x)) {
    y <- lapply(unclass(x), sanitize, depth = depth + 1L)
  } else if (is.language(x) || is.symbol(x)) {
    return(paste(deparse(x), collapse = "\n"))
  } else {
    y <- x
    attributes(y) <- NULL
  }
  if (!is.null(a)) {
    a <- lapply(a, sanitize, depth = depth + 1L)
    if (is.list(x)) a$names <- names(x)
    attributes(y) <- a
  }
  y
}

# Temporary paths and random file-name suffixes differ between sessions.
normalize_paths <- function(x) rapply(x, function(v)
  gsub("spdbl_(fig_)?[0-9a-f]+", "spdbl_\\1<id>", gsub(tempdir(), "<tmp>", v, fixed = TRUE)),
  classes = "character", how = "replace")

# Differences between two sanitized objects, one line per differing element.
compare <- function(a, b, path = "") {
  if (identical(a, b)) return(character(0))
  if (is.numeric(a) && is.numeric(b) && length(a) == length(b) &&
      identical(attributes(a), attributes(b))) {
    d <- abs(as.numeric(a) - as.numeric(b))
    rel <- d / pmax(abs(as.numeric(a)), 1e-300)
    ok <- is.finite(d)
    return(sprintf("%s: %d of %d numbers differ, max abs %.3g, max rel %.3g", path,
      sum(a != b, na.rm = TRUE), length(a), if (any(ok)) max(d[ok]) else NA,
      if (any(ok)) max(rel[ok]) else NA))
  }
  if (is.list(a) && is.list(b) && length(a) == length(b) && identical(names(a), names(b))) {
    out <- character(0)
    for (i in seq_along(a)) {
      nm <- if (!is.null(names(a)) && nzchar(names(a)[i])) names(a)[i] else paste0("[[", i, "]]")
      out <- c(out, compare(a[[i]], b[[i]], paste0(path, "$", nm)))
    }
    aa <- attributes(a); bb <- attributes(b); aa$names <- bb$names <- NULL
    if (!identical(aa, bb)) out <- c(out, paste0(path, ": attributes differ"))
    return(out)
  }
  show <- function(v) if (is.character(v) && length(v) == 1L) v else
    paste0("<", class(v)[1], " of length ", length(v), ">")
  sprintf("%s: %s vs %s", path, show(a), show(b))
}

run_examples <- function(lib) {
  db <- tools::Rd_db("spDBL", lib.loc = lib)
  res <- list()
  for (rd in sort(names(db))) {
    ex <- tempfile(fileext = ".R")
    tools::Rd2ex(db[[rd]], ex, commentDontrun = TRUE, commentDonttest = FALSE)
    if (!file.exists(ex)) next
    env <- new.env(parent = globalenv())
    # Keep the files an example would delete, to compare their contents.
    env$unlink <- function(...) invisible(0L)
    set.seed(1)
    res[[rd]] <- tryCatch({
      utils::capture.output(suppressMessages(suppressWarnings(
        sys.source(ex, envir = env, keep.source = FALSE))))
      rm("unlink", envir = env)
      objs <- mget(sort(ls(env, all.names = TRUE)), envir = env)
      paths <- as.character(unique(unlist(rapply(objs, function(v)
        v[!is.na(v) & file.exists(v) & grepl("[.]csv$", v)], classes = "character", how = "unlist"))))
      files <- lapply(stats::setNames(paths, basename(paths)), function(f)
        unname(as.matrix(utils::read.csv(f, header = FALSE, colClasses = "character"))))
      list(objects = normalize_paths(sanitize(objs)), files = files[order(names(files))],
           rng = .Random.seed)
    }, error = function(e) list(error = conditionMessage(e)))
    cat(sprintf("%-42s %s\n", rd, if (is.null(res[[rd]]$error)) "ok" else
      paste("error:", res[[rd]]$error)))
  }
  res
}

run_workflow <- function(work) {
  utils::data("dt_calibration", package = "spDBL", envir = environment())
  d <- dt_calibration
  out <- list()
  em_iw <- emulator_learn(d$training$input, d$training$responses, d$Nx, d$Ny,
                          covariance = "iw", episode_window = 2, nsam = 5, seed = 1)
  out$em_iw <- em_iw
  out$pred_iw <- predict(em_iw, d$validation$input, dt_pde_test = d$validation$responses,
                         interval = "prediction")
  em <- emulator_learn(d$training$input, d$training$responses, d$Nx, d$Ny,
                       covariance = "sigma2R", episode_window = 2, nsam = 4, seed = 1)
  out$em <- em
  cal <- calibration_prepare(em, d$lower, d$upper)
  out$cal <- cal
  out$validate <- calibration_validate(cal, d$validation$input, d$validation$responses)
  ckpt <- file.path(work, "checkpoints")
  dir.create(ckpt, recursive = TRUE, showWarnings = FALSE)
  fit <- suppressWarnings(calibration_fit(cal, d$field$z, d$field$U, draws = 1:2,
    chains = 2, iter = 300, mode_starts = 4, seed = 1, refresh = 0, checkpoint_dir = ckpt))
  out$fit <- fit
  out$fit_summary <- summary(fit)
  out$predict <- calibration_predict(fit)
  # As in the calibration_predict() example (which runs only interactively):
  # leave two grid sites out of the calibration and predict them, then
  # predict two points between cell centres with the kernel behind U.
  held_out <- c(8, 15)
  fit_held <- suppressWarnings(calibration_fit(cal, d$field$z[, -held_out], d$field$U,
    locations = d$field$locations[-held_out], draws = 1:2, chains = 1, iter = 200,
    seed = 1, refresh = 0))
  out$fit_held <- fit_held
  out$predict_sites <- calibration_predict(fit_held, sites = held_out)
  phi <- 3 / (0.5 * max(stats::dist(d$grid)))
  kernel <- function(a, b) {
    h <- sqrt(outer(a[, 1], b[, 1], "-")^2 + outer(a[, 2], b[, 2], "-")^2)
    (1.1 * exp(-phi * h) + 1e-4 * (h == 0)) / 1.1001
  }
  out$predict_points <- calibration_predict(fit_held, coords = rbind(c(2.5, 3.25), c(4.6, 1.2)),
    discrepancy_kernel = kernel, field = "bilinear")
  normalize_paths(sanitize(out))
}

if (length(args) >= 3 && args[1] == "run") {
  lib <- normalizePath(args[2])
  work <- if (length(args) >= 4) args[4] else tempfile("spdbl-compare-")
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
  suppressPackageStartupMessages(library(spDBL, lib.loc = lib))
  cat("spDBL", as.character(utils::packageVersion("spDBL", lib.loc = lib)), "from", lib, "\n")
  grDevices::pdf(NULL)
  saveRDS(list(version = as.character(utils::packageVersion("spDBL", lib.loc = lib)),
               examples = run_examples(lib), workflow = run_workflow(work)), args[3])
  cat("wrote", args[3], "\n")
} else if (length(args) == 3 && args[1] == "compare") {
  a <- readRDS(args[2]); b <- readRDS(args[3])
  cat("Comparing spDBL", a$version, "with", b$version, "\n")
  version_line <- function(d) grepl(sprintf("spDBL_version: %s vs %s$", a$version, b$version), d, fixed = FALSE)
  n_same <- 0L
  for (k in union(names(a$examples), names(b$examples))) {
    d <- compare(a$examples[[k]], b$examples[[k]], k)
    d <- d[!version_line(d)]
    if (length(d)) cat(d, sep = "\n") else n_same <- n_same + 1L
  }
  cat(sprintf("Examples identical apart from the version stamp: %d of %d\n", n_same,
              length(union(names(a$examples), names(b$examples)))))
  d <- compare(a$workflow, b$workflow, "workflow")
  d <- d[!version_line(d)]
  if (length(d)) cat(d, sep = "\n")
  cat("Workflow identical apart from the version stamp:", length(d) == 0L, "\n")
} else {
  stop("Usage: compare_versions.R run <library> <out.rds> [work dir] | compare <old.rds> <new.rds>")
}
