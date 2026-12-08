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
m <- fit(Surv(time, status) ~ age + karno, veteran, "ranger",
         spec = list(num.trees = 100))
predict(m, veteran[1:5, ], times = c(90, 180, 365))
#> <survmat> survival  |  5 obs x 3 times  [90, 365]
#>           t=90     t=180     t=365
#> [1,] 0.3013379 0.2153430 0.1853474
#> [2,] 0.9308190 0.4723684 0.3337056
#> [3,] 0.7036765 0.4102469 0.2445515
#> [4,] 0.7587828 0.3032498 0.1607028
#> [5,] 0.8451325 0.3509766 0.2742535
predict(m, veteran[1:5, ], times = c(90, 180, 365), type = "risk")
#> <survmat> risk  |  5 obs x 3 times  [90, 365]
#>            t=90     t=180     t=365
#> [1,] 0.69866214 0.7846570 0.8146526
#> [2,] 0.06918104 0.5276316 0.6662944
#> [3,] 0.29632347 0.5897531 0.7554485
#> [4,] 0.24121718 0.6967502 0.8392972
#> [5,] 0.15486754 0.6490234 0.7257465
predict(m, veteran[1:5, ], type = "rmst", tau = 365)
#>        1        2        3        4        5 
#> 125.2548 231.7149 164.8179 166.9141 192.2529 
```
