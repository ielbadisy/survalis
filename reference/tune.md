# Tune a survival learner over a hyperparameter grid

Grid search over resampling folds. Learners listed by
`listlearners(has_tune = TRUE)` have a built-in default grid; any other
learner, including a custom one (see
[`fit()`](https://elbadisyimad.com/survalis/reference/fit.md)), is tuned
over the `grid` you supply, with every configuration scored on the same
splits. The best configuration is refit on the full data and returned as
a ready-to-use `survalis_fit`.

## Usage

``` r
tune(
  formula,
  data,
  model,
  grid = NULL,
  times = NULL,
  resampling = cv(),
  metric = "ibs",
  ncores = 1,
  ...
)
```

## Arguments

- formula:

  A survival formula.

- data:

  A data frame. Rows with a missing value in a model variable are
  dropped with a warning.

- model:

  A learner id (`listlearners()$learner`) or a custom learner.

- grid:

  A data frame of hyperparameter combinations (one row per
  configuration, for example from
  [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html)). `NULL`
  uses the learner's built-in default grid, if it has one. A `grid` need
  not name every tuned parameter: parameters it leaves out take the
  learner's default values (those of
  [`fit()`](https://elbadisyimad.com/survalis/reference/fit.md) with no
  `spec`).

- times:

  Evaluation grid; `NULL` picks one from the data quantiles.

- resampling:

  A resampling spec. The built-in tuner uses
  [`cv()`](https://elbadisyimad.com/survalis/reference/resampling.md)
  only (its `v` and `seed` drive the inner cross-validation). It runs
  when `grid` is `NULL` or has exactly the columns of the built-in grid;
  any other `grid` is scored on shared splits and accepts any spec.

- metric:

  A single metric to optimise (default `"ibs"`).

- ncores:

  Number of parallel workers for the split loop (default `1`). Workers
  are fresh R sessions (PSOCK), each with one OpenMP thread, so parallel
  runs are safe after an OpenMP engine (xgboost) ran in the session. A
  custom learner must therefore not rely on objects of the global
  environment other than its own arguments.

- ...:

  Fixed learner arguments: forwarded to the built-in tuner, or added to
  every configuration of a supplied `grid`.

## Value

A `survalis_tune` object: `fit` (the refit `survalis_fit` at the best
configuration), `results` (the scored grid), `best` (one-row best
config), `times`, `resampling`, `metric`, `model`.

## Examples

``` r
tuned <- tune(Surv(time, status) ~ age + karno, veteran, "fastgbm",
              grid = expand.grid(ntrees = c(100, 300), learning_rate = c(0.03, 0.1)),
              times = c(90, 180), resampling = cv(3), metric = "ibs")
tuned
#> <survalis_tune> model = fastgbm  |  optimise ibs over 4 configs
#> <survalis_resampling> 3-fold CV, strata = status
#>   best: ntrees = 100, learning_rate = 0.03
#>   ibs at best: 0.2018
predict(tuned, veteran[1:3, ], times = c(90, 180))
#> <survmat> survival  |  3 obs x 2 times  [90, 180]
#>           t=90      t=180
#> [1,] 0.2862160 0.06322264
#> [2,] 0.7105443 0.36899958
#> [3,] 0.5550102 0.25858176
```
