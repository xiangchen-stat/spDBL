# Simulate fields from a prepared emulator at new inputs

Draws simulator-like output fields at untried inputs from the emulator's
posterior predictive, without running the simulator. Each field uses one
emulator posterior draw (coefficients and variance), and given that draw
it is Gaussian. Fields drawn with random draws therefore integrate over
the emulator's uncertainty. Typical uses are training data for amortized
inference (Banerjee et al. 2025, Section 8) and checks of the emulator's
joint predictive against held-out simulator runs.

## Usage

``` r
emulator_simulate(
  object,
  eta,
  n = 1L,
  method = c("independent", "rollout"),
  draws = NULL,
  locations = seq_len(object$S),
  seed = NULL
)
```

## Arguments

- object:

  Prepared emulator from
  [`calibration_prepare()`](https://xiangchen-stat.github.io/spDBL/reference/calibration_prepare.md).

- eta:

  Input vector (one input) or matrix (one input per row) in
  training-column order, within the calibration bounds (fixed parameters
  at their fixed values).

- n:

  Number of fields per input.

- method:

  `"independent"` or `"rollout"`; see Details.

- draws:

  Emulator draws: a vector recycled to, or a matrix of, one draw per
  field (`nrow(eta)` by `n`, column-major), or `NULL` to sample draws
  uniformly with replacement.

- locations:

  Original-grid indices of the returned sites.

- seed:

  Optional seed, local to the call; `NULL` uses and advances the global
  random-number stream.

## Value

An array of dimension `c(nrow(eta), n, T, length(locations))` (inputs,
fields, times, sites), with attributes `"draws"` (the `nrow(eta)` by `n`
matrix of emulator draws used) and `"method"`.

## Details

Two ways of forming the autoregressive design rows at a new input:

- `"independent"`: the rows predicted by the offline design GP, as in
  [`calibration_fit()`](https://xiangchen-stat.github.io/spDBL/reference/calibration_fit.md).
  At each time the field is Gaussian with the mean and covariance of the
  calibration likelihood, which includes the design GP's predictive
  variance unless `calibration_prepare(design_uncertainty = FALSE)`.
  Times are drawn independently, so the fields have exactly the per-time
  distributions that calibration uses, but no dependence across times
  beyond the mean.

- `"rollout"`: the rows are built from the field's own earlier times, as
  when the simulator runs: the AR(2) row of a block at time t holds the
  field at the block's sites at times t - 2 and t - 1, and the row of
  ones before the first time, as in
  [`emulator_learn()`](https://xiangchen-stat.github.io/spDBL/reference/emulator_learn.md).
  Each time is Gaussian given the earlier ones, with the emulator
  covariance (no design-GP term, since the rows are known). The fields
  are temporally dependent, and errors propagate through the lags.

## See also

[`calibration_prepare()`](https://xiangchen-stat.github.io/spDBL/reference/calibration_prepare.md),
[`calibration_fit()`](https://xiangchen-stat.github.io/spDBL/reference/calibration_fit.md),
[`calibration_validate()`](https://xiangchen-stat.github.io/spDBL/reference/calibration_validate.md)

## Examples

``` r
# \donttest{
data("dt_calibration")
d <- dt_calibration
em <- emulator_learn(d$training$input, d$training$responses, d$Nx, d$Ny,
  covariance = "sigma2R", episode_window = 2, nsam = 2, seed = 1)
cal <- calibration_prepare(em, d$lower, d$upper)
y <- emulator_simulate(cal, d$truth$eta, n = 2, method = "rollout", seed = 1)
dim(y)  # inputs x fields x times x sites
#> [1]  1  2 26 36
# }
```
