# List the survival learners

The ids accepted by the `model` argument of
[`fit()`](https://elbadisyimad.com/survalis/reference/fit.md),
[`evaluate()`](https://elbadisyimad.com/survalis/reference/evaluate.md),
[`compare()`](https://elbadisyimad.com/survalis/reference/compare.md),
[`tune()`](https://elbadisyimad.com/survalis/reference/tune.md) and
[`estimate()`](https://elbadisyimad.com/survalis/reference/estimate.md).

## Usage

``` r
listlearners(has_tune = FALSE)
```

## Arguments

- has_tune:

  Logical (default `FALSE`). If `TRUE`, return only learners with a
  built-in tuning grid, so that
  [`tune()`](https://elbadisyimad.com/survalis/reference/tune.md) works
  without a `grid`.

## Value

A data frame with columns `learner` (the id) and `tunable` (whether a
built-in tuning grid exists). A learner with `tunable = FALSE` (for
example `"densemlp"`) can still be tuned by passing a `grid` to
[`tune()`](https://elbadisyimad.com/survalis/reference/tune.md).

## Examples

``` r
listlearners()
#>            learner tunable
#> 1            coxph   FALSE
#> 2            aalen   FALSE
#> 3           glmnet    TRUE
#> 4        selectcox    TRUE
#> 5           aftgee   FALSE
#> 6      flexsurvreg    TRUE
#> 7          bnnsurv    TRUE
#> 8            rpart    TRUE
#> 9             bart    TRUE
#> 10         xgboost    TRUE
#> 11        coxboost    TRUE
#> 12         fastgbm    TRUE
#> 13          ranger    TRUE
#> 14         cforest    TRUE
#> 15         survsvm    TRUE
#> 16        densemlp   FALSE
#> 17            orsf    TRUE
#> 18          rpsurv   FALSE
#> 19          nbsurv   FALSE
#> 20 survmetalearner   FALSE
listlearners(has_tune = TRUE)
#>        learner tunable
#> 1       glmnet    TRUE
#> 2    selectcox    TRUE
#> 3  flexsurvreg    TRUE
#> 4      bnnsurv    TRUE
#> 5        rpart    TRUE
#> 6         bart    TRUE
#> 7      xgboost    TRUE
#> 8     coxboost    TRUE
#> 9      fastgbm    TRUE
#> 10      ranger    TRUE
#> 11     cforest    TRUE
#> 12     survsvm    TRUE
#> 13        orsf    TRUE
```
