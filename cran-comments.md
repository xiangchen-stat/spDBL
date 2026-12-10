## Submission

Update of spDBL from 1.2.0 to 1.3.0, at least two months after 1.2.0
(published 2026-11-16), as announced with that submission. Main changes
(details in NEWS.md):

* New features: `emulator_simulate()` draws simulator-like output fields at
  untried inputs from the emulator's posterior predictive, and
  `calibration_predict()` predicts at grid sites without observations
  (`sites`) and at points off the grid (`coords`).
* Fewer dependencies: spDBL now imports only Rcpp and packages that ship with
  R. readr, matrixsampling, mniw and rlang are no longer imported, which
  reduces the installed dependencies from 30 packages to 2; matrixsampling and
  mniw are now suggested, for the tests and one vignette. Results are
  unchanged apart from rounding-level differences in the functions that read
  CSV files (NEWS.md gives the details).
* `emulator_learn()` documents the order of the locations in a field and
  warns when fields on a rectangular grid look stored the other way round.
* Calibration compiles its Stan programs without stanc's O1 optimisations when
  compiling with them fails, as it currently does with RcppEigen 0.5.0.1 and
  StanHeaders 2.39.1.1 on x86-64 with AVX (stan-dev/rstan#1204).

## Test environments

* GitHub Actions: Ubuntu (R release, oldrel-1, devel), macOS (release) and
  Windows (release), `R CMD check --as-cran`: Status OK.
* win-builder (R-devel): <!-- TODO before submitting: date, Status and check
  time of a fresh check_win_devel() run (1.2.0 needed under 10 minutes). -->

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.

## Notes for the CRAN team

* Calibration uses rstan, which is in Suggests; examples that compile Stan
  run only interactively, and the tests that compile Stan run only when
  `SPDBL_RUN_STAN_TESTS=true`.
