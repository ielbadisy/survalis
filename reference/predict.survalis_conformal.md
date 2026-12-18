# Predict from a conformal survival model

Predict from a conformal survival model

## Usage

``` r
# S3 method for class 'survalis_conformal'
predict(object, newdata, times = NULL, ...)
```

## Arguments

- object:

  A `survalis_conformal` from
  [`conformal()`](https://elbadisyimad.com/survalis/reference/conformal.md).

- newdata:

  A data frame of new subjects.

- times:

  For `"csd"`: times at which the calibrated curves are returned. The
  default is the grid of
  [`predict.survalis_fit()`](https://elbadisyimad.com/survalis/reference/predict.survalis_fit.md).

- ...:

  Unused.

## Value

For `"csd"`, a `survmat` of calibrated survival probabilities. For
`"cdr"`, a data frame with column `lower`. For `"bootstrap"`, a data
frame with columns `lower` and `upper`. For `"venn"`, a data frame with
the Venn-Abers pair `p0`, `p1` and the merged probability `p` of \\T \>
\tau\\, one row per subject.
