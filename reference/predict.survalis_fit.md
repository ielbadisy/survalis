# Predict from a fitted survival learner

Produces predictions from a
[`fit()`](https://elbadisyimad.com/survalis/reference/fit.md) object.
Every matrix-valued `type` returns a `survmat` (an `n x length(times)`
numeric matrix carrying its grid in the `"times"` attribute); the
scalar-valued types (`"rmst"`, `"quantile"`, `"median"`) return a
numeric vector (or an `n x length(probs)` matrix for a vector `probs`).

## Usage

``` r
# S3 method for class 'survalis_fit'
predict(
  object,
  newdata = NULL,
  times = NULL,
  type = c("survival", "risk", "chf", "hazard", "rmst", "quantile", "median"),
  ...
)
```

## Arguments

- object:

  A `survalis_fit` from
  [`fit()`](https://elbadisyimad.com/survalis/reference/fit.md).

- newdata:

  A data frame of predictors. Defaults to the training data. Rows with
  missing values in model variables are rejected.

- times:

  Numeric evaluation grid. When `NULL`, up to 50 event-time quantiles
  between the 5th and 95th percentiles are used and recorded on the
  result.

- type:

  One of:

  `"survival"`

  :   predicted survival probability \\S(t)\\ (default).

  `"risk"`

  :   cumulative risk \\1 - S(t)\\.

  `"chf"`

  :   cumulative hazard \\-\log S(t)\\.

  `"hazard"`

  :   piecewise-constant hazard on the grid.

  `"rmst"`

  :   restricted mean survival time; upper limit `tau` (`...`), default
      `max(times)`.

  `"quantile"`

  :   survival-time quantile(s); requires `probs` (`...`).

  `"median"`

  :   median survival time (`probs = 0.5`).

- ...:

  Type-specific arguments: `tau` for `"rmst"`, `probs` for `"quantile"`.
  Arguments of the learner's own prediction function are passed on, e.g.
  `dist` and `shape` for `"survsvm"`.

## Value

A `survmat` for `"survival"`, `"risk"`, `"chf"`, `"hazard"`; a numeric
vector for `"rmst"`, `"median"` and scalar-`probs` `"quantile"`; an
`n x length(probs)` matrix for vector `probs`.

## Examples

``` r
m <- fit(Surv(time, status) ~ age + karno, veteran, "fastgbm",
         spec = list(ntrees = 100))
predict(m, veteran[1:5, ], times = c(90, 180, 365))
#> <survmat> survival  |  5 obs x 3 times  [90, 365]
#>           t=90       t=180        t=365
#> [1,] 0.1411318 0.004426324 2.384879e-06
#> [2,] 0.8511015 0.522507283 1.532966e-01
#> [3,] 0.7756369 0.325188205 6.640017e-03
#> [4,] 0.5917576 0.162299914 5.900745e-03
#> [5,] 0.7441476 0.339967000 6.716795e-02
predict(m, veteran[1:5, ], times = c(90, 180, 365), type = "risk")
#> <survmat> risk  |  5 obs x 3 times  [90, 365]
#>           t=90     t=180     t=365
#> [1,] 0.8588682 0.9955737 0.9999976
#> [2,] 0.1488985 0.4774927 0.8467034
#> [3,] 0.2243631 0.6748118 0.9933600
#> [4,] 0.4082424 0.8377001 0.9940993
#> [5,] 0.2558524 0.6600330 0.9328321
predict(m, veteran[1:5, ], type = "rmst", tau = 365)
#>         1         2         3         4         5 
#>  59.76338 208.44869 146.93601 116.83776 163.21923 
```
