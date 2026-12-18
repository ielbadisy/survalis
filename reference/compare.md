# Compare several survival learners on shared resampling folds

Evaluates each learner in `models` on the *same* set of resampling
splits, so the per-fold values are paired across models. Returns a
leaderboard plus the full per-split table.

## Usage

``` r
compare(
  formula,
  data,
  models,
  specs = list(),
  times = NULL,
  resampling = cv(),
  metrics = c("cindex", "ibs"),
  tune = FALSE,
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

- models:

  Character vector of learner ids, or a list mixing ids and custom
  learners (see
  [`fit()`](https://elbadisyimad.com/survalis/reference/fit.md)). List
  names, when given, label the learners.

- specs:

  Named list of engine-argument lists, keyed by learner label
  (`specs[["fastgbm"]] <- list(ntrees = 500)`).

- times:

  Evaluation grid; `NULL` picks up to 50 event-time quantiles (5th to
  95th percentile).

- resampling:

  A
  [resampling](https://elbadisyimad.com/survalis/reference/resampling.md)
  spec (default
  [`cv()`](https://elbadisyimad.com/survalis/reference/resampling.md));
  the split set is drawn once and reused for every model.

- metrics:

  Character vector from `listmetrics()$metric`.

- tune:

  Logical. When `TRUE`, each tunable model is tuned once on the full
  data (its default grid) and the winning configuration is then
  evaluated on the shared folds. This is not nested CV, so the tuned
  results are optimistic; a message is emitted. Default `FALSE`.

- ncores:

  Number of parallel workers for the split loop (default `1`). Workers
  are fresh R sessions (PSOCK), each with one OpenMP thread, so parallel
  runs are safe after an OpenMP engine (xgboost) ran in the session. A
  custom learner must therefore not rely on objects of the global
  environment other than its own arguments.

- ...:

  Unused.

## Value

A `survalis_compare` object: `leaderboard` (model x metric, mean and
se), `per_split` (long), `times`, `resampling`, `metrics`, `models`,
`tuned`.

## Examples

``` r
cmp <- compare(Surv(time, status) ~ age + karno + celltype, veteran,
               models = c("coxph", "fastgbm", "densemlp"), times = c(90, 180, 365),
               resampling = cv(3))
cmp
#> <survalis_compare> 3 models
#> <survalis_resampling> 3-fold CV, strata = status
#> 
#>   cindex (higher is better):
#>    * coxph            0.7196  (se 0.0109)
#>      densemlp         0.6814  (se 0.0205)
#>      fastgbm          0.6048  (se 0.0590)
#> 
#>   ibs (lower is better):
#>    * coxph            0.1527  (se 0.0232)
#>      densemlp         0.1686  (se 0.0301)
#>      fastgbm          0.1962  (se 0.0059)
plot(cmp)
```
