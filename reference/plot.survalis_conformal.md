# Plot a conformal survival model

- `"csd"`, `type = "curves"`: the learner's survival curves (dashed) and
  their conformal recalibration (solid) for a few subjects of `newdata`.

- `"csd"`, `type = "calibration"`: a probability-probability plot of
  D-calibration on `newdata`, which must hold the outcome. The fraction
  of subjects with \\S(T \mid x) \le \rho\\ is plotted against \\\rho\\,
  for the learner and for its recalibration; a censored subject with
  \\S(c \mid x) = s\\ is spread uniformly over \\\[0, s\]\\ (Haider et
  al., 2020).

- `"bootstrap"` and `"cdr"`: one interval (or lower bound) per subject,
  ordered by the learner's predicted restricted mean survival time. An
  infinite upper bound is drawn as an arrow. When `newdata` holds the
  outcome, observed times are added (events and censored times marked
  apart) and the subtitle gives the empirical coverage, weighted by the
  inverse probability of censoring so that censored subjects are
  accounted for.

## Usage

``` r
# S3 method for class 'survalis_conformal'
plot(
  x,
  newdata,
  type = c("curves", "calibration"),
  ids = NULL,
  times = NULL,
  title,
  ...
)
```

## Arguments

- x:

  A `survalis_conformal` from
  [`conformal()`](https://elbadisyimad.com/survalis/reference/conformal.md).

- newdata:

  A data frame of subjects to plot, with the outcome columns for the
  coverage and calibration displays.

- type:

  For `"csd"`: `"curves"` (default) or `"calibration"`.

- ids:

  Rows of `newdata` to show: for `"csd"` curves the first 4 by default,
  for intervals up to 100 evenly spaced over the ordering.

- times:

  For `"csd"` curves: the time grid (default the learner's grid).

- title:

  Plot title; `NULL` omits it.

- ...:

  Unused.

## Value

A ggplot2 object.

## References

Haider, H., Hoehn, B., Davis, S. and Greiner, R. (2020). Effective ways
to build and evaluate individual survival distributions. *Journal of
Machine Learning Research*, 21(85), 1-63.

## Examples

``` r
tr <- veteran[1:100, ]; te <- veteran[101:137, ]
cs <- conformal(Surv(time, status) ~ age + karno, tr, "fastgbm", method = "csd", seed = 1)
plot(cs, te)

plot(cs, te, type = "calibration")

bt <- conformal(Surv(time, status) ~ age + karno, tr, "densemlp", method = "bootstrap",
                alpha = 0.2, seed = 1)
plot(bt, te)
```
