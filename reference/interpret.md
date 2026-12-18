# Interpret a fitted survival learner

A single entry point to the package's model-agnostic explanation and
diagnostic methods.
[`listmethods()`](https://elbadisyimad.com/survalis/reference/listmethods.md)
lists the `method` ids with a one-line description of each.

## Usage

``` r
interpret(
  fit,
  method,
  newdata = NULL,
  data = NULL,
  times = NULL,
  ...,
  seed = NULL
)
```

## Arguments

- fit:

  A `survalis_fit` (from
  [`fit()`](https://elbadisyimad.com/survalis/reference/fit.md)), a
  `survalis_tune`, or a legacy `mlsurv_model`.

- method:

  One of `"pdp"`, `"ice"`, `"ale"`, `"shap"`, `"shap_matrix"`,
  `"varimp"` / `"permute"`, `"interaction"`, `"counterfactual"`,
  `"surrogate"`, `"tree_surrogate"`, `"calibration"`, `"roc"`, `"dca"`,
  `"survcluster"`.

- newdata:

  Instances to explain (SHAP, ALE, counterfactual, surrogate,
  survcluster) or to assess (`roc`, `dca`, `varimp` / `permute`; these
  need the outcome columns). Defaults to `data`, so `roc` and `dca` are
  apparent unless you pass held-out data.

- data:

  Background data for the method. Defaults to the training data.

- times:

  Evaluation grid; `NULL` picks one from the data quantiles. Methods
  that need a single time (`calibration`, `roc`, `dca`) take `eval_time`
  in `...` or the sole `times` value.

- ...:

  Method-specific arguments, e.g. `feature` (pdp / ice / ale),
  `target_time` (counterfactual, surrogate), `eval_time` (calibration,
  roc, dca), `thresholds` (dca), `K` (survcluster), `holdout`
  (tree_surrogate). For `"shap"`, the aggregation over time (`"meanabs"`
  or `"integral"`) is passed as `shap_method`.

- seed:

  Optional integer seed set before the method runs, for the methods that
  sample (`"shap"`, `"shap_matrix"`, `"interaction"`, `"varimp"`, ...),
  so results are reproducible. Default `NULL` leaves the RNG alone.

## Value

A `survalis_interpret` object holding the method's `result`, with
`method`, `times`, and a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
the result frame. For `"survcluster"` it is in long format, one row per
observation and time: `id` (row of `newdata`), `cluster`, `medoid`
(`TRUE` for the cluster's medoid curve), `time` and predicted survival
`surv`. For `"roc"` and `"dca"` it is the curve with an `eval_time`
column (and `auc` for `"roc"`); for `"tree_surrogate"` one row per time
and feature with the number of `splits` on it and the tree's fidelity
`r_squared` (in sample) and `r_squared_test` (on `newdata` when given,
or on a random `holdout` fraction of `data` kept out of the tree, else
`NA`). For `"pdp"` / `"ice"` it is one row per curve point (`feature`,
`feature_value`, `id` (`NA` on PDP rows), `time`, `surv`, `type`), for
`"ale"` one row per feature value and time (`feature`, `feature_value`,
`time`, `ale`), and for `"calibration"` the binned table with its
`eval_time`. For `"pdp"` and `"ale"`,
`as.data.frame(x, what = "integrated")` returns the curve integrated
over time instead (`feature`, `feature_value`, `integrated`). For
`"shap_matrix"` it is one row per observation and feature:
`observation`, `feature`, `phi`, `raw_value` (numeric; the level code
for a factor, used to colour the beeswarm) and `value` (the value as
text, e.g. the factor label).

## Details

`"shap"`, `"counterfactual"` and `"surrogate"` explain one observation:
pass a one-row `newdata` (use `"shap_matrix"` for SHAP values of many
rows). `"surrogate"` is a locally weighted lasso fitted to predicted
survival at one `target_time`; it is not SurvLIME, which explains the
whole cumulative hazard. `"counterfactual"` changes one feature at a
time, prices a numeric change in the feature's raw units, and by default
may change any predictor, immutable ones included: restrict it with
`features_to_change`. The integrated PDP and the SHAP `"integral"` run
from the first to the last of `times`, not from 0, and the integrated
ALE and SHAP `"meanabs"` are unweighted means over the grid points.

## See also

For scalar summaries use
[`evaluate()`](https://elbadisyimad.com/survalis/reference/evaluate.md):
`metrics = "ece"` summarises calibration and `metrics = "auc"`
summarises the ROC curve.

## Examples

``` r
m <- fit(Surv(time, status) ~ age + karno + celltype, veteran, "fastgbm",
         spec = list(ntrees = 100))
interpret(m, "pdp", feature = "karno", times = c(90, 180))
#> <survalis_interpret> method = pdp  |  model = fastgbm
#>   feature: karno 
#>   grid: 2 times in [90, 180]
#>   $result:
#>   feature feature_value id time         surv type
#> 1   karno      10.00000  1   90 0.0017029922  ice
#> 2   karno      14.68421  1   90 0.0017029922  ice
#> 3   karno      19.36842  1   90 0.0004835636  ice
#> 4   karno      24.05263  1   90 0.0004835636  ice
#> 5   karno      28.73684  1   90 0.0595483905  ice
interpret(m, "varimp", times = c(90, 180))
#> <survalis_interpret> method = varimp  |  model = fastgbm
#>   grid: 2 times in [90, 180]
#>   $result:
#>    feature importance importance_05 importance_95 scaled_importance
#> 1    karno 0.18347660    0.16268160    0.21185820         100.00000
#> 2 celltype 0.08380696    0.06056945    0.10020010          45.67720
#> 3      age 0.07282102    0.06019386    0.08336011          39.68954
plot(interpret(m, "roc", eval_time = 180))
```
