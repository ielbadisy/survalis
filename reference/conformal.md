# Conformal prediction for survival times

Wraps any survalis learner in a conformal calibration step, giving
predictions with a distribution-free coverage guarantee: the guarantee
holds whether or not the learner is correctly specified. Four methods
are available: three give predictive bounds or curves, and `"venn"`
gives a calibrated probability \\S(\tau \mid x)\\.

## Usage

``` r
conformal(
  formula,
  data,
  model,
  method = c("csd", "cdr", "bootstrap", "venn"),
  alpha = 0.1,
  spec = list(),
  times = NULL,
  prop = 0.5,
  ctime = NULL,
  c0 = NULL,
  cens = c("marginal", "covariates"),
  levels = seq(0.05, 0.95, 0.05),
  seed = NULL,
  tau = NULL
)
```

## Arguments

- formula:

  A survival formula, `Surv(time, status) ~ predictors`.

- data:

  A data frame. Rows with a missing value in a model variable (or in
  `ctime`) are dropped with a warning.

- model:

  A learner id (`listlearners()$learner`) or a custom learner (see
  [`fit()`](https://elbadisyimad.com/survalis/reference/fit.md)).

- method:

  One of `"csd"` (default), `"cdr"`, `"bootstrap"`, `"venn"`.

- alpha:

  Miscoverage level for `"cdr"` and `"bootstrap"` (default `0.1`).

- spec:

  Engine arguments for the learner (named list).

- times:

  Grid on which the learner's survival curves are computed and inverted.
  The default is up to 200 quantiles of the observed times, from the
  smallest to the largest.

- prop:

  Fraction of rows used to fit the learner in the split methods `"csd"`,
  `"cdr"` and `"venn"`; the rest is the calibration set (default `0.5`).

- ctime:

  For `"cdr"` (required) and `"venn"` (optional): name of the column of
  censoring times, known for every row.

- c0:

  For `"cdr"`: the threshold \\c_0\\. `NULL` (default) chooses it on the
  training set.

- cens:

  How the censoring distribution depends on covariates, for `"cdr"`,
  `"bootstrap"` and `"venn"`: `"marginal"` (default) or `"covariates"`.

- levels:

  For `"csd"`: survival levels \\\rho\\ at which the curves are
  calibrated (default `seq(0.05, 0.95, 0.05)`).

- seed:

  Optional RNG seed for the split and the bootstrap resample.

- tau:

  For `"venn"` (required): the horizon \\\tau\\ of the calibrated
  probability \\S(\tau \mid x)\\.

## Value

A `survalis_conformal` object; use
[`predict.survalis_conformal()`](https://elbadisyimad.com/survalis/reference/predict.survalis_conformal.md)
on new data.

## Details

- `"csd"`:

  Conformalized survival distributions (Qi, Yu and Greiner, 2024). The
  data are split into a training and a conformal set. The learner is
  fitted on the training set and its predicted survival curves are cut
  at the survival levels `levels` (the percentile times \\\hat q(\rho
  \mid x) = \hat S^{-1}(\rho \mid x)\\). On the conformal set the scores
  are \\s_j(\rho) = \hat q(\rho \mid x_j) - t_j\\. A censored subject's
  time is drawn from the Kaplan-Meier "best guess" \\S\_{KM}(t \mid t \>
  c_j)\\. The percentile times are then shifted to \\\hat q(\rho
  \mid x) - \mathrm{Quantile}\[\rho; s(\rho)\]\\ and the curve is
  rebuilt from the shifted points, starting at \\S(0) = 1\\. A shifted
  time at or below 0 is dropped rather than set to 0, so the curve puts
  no mass at time 0; this departs from the paper only at the top levels
  of short predicted survival. The result is a calibrated survival curve
  for each new subject. The scores' quantile is computed under the exact
  distribution of the Kaplan-Meier sampling (the limit of the paper's
  Algorithm 1 as its repeat parameter grows), so there is no Monte Carlo
  error. `alpha` is not used.

- `"cdr"`:

  Conformalized survival analysis (Candes, Lei and Ren, 2023): a lower
  predictive bound \\\hat L(x)\\ with \\P(T \ge \hat L(X)) \ge 1 -
  \alpha\\. It needs Type I censoring, i.e. a censoring time known for
  every subject, including those who had the event (for example the
  end-of-study date); give its column in `ctime`. Units with \\C \ge
  c_0\\ form the calibration set for the outcome \\T \wedge c_0\\. Each
  unit is weighted by \\1 / P(C \ge c_0 \mid X)\\, and the conformalized
  distribution regression score \\\alpha - \hat F(T \wedge c_0 \mid X)\\
  is used. With `cens = "marginal"` (censoring independent of the
  covariates) the weights are 1 and coverage holds in finite samples.
  With `cens = "covariates"`, \\P(C \ge c_0 \mid X)\\ is a logistic
  regression on the model covariates. When `c0` is `NULL` it is chosen
  on the training set: the value from a grid of deciles of the censoring
  times that gives the largest mean bound on a 25% holdout.

- `"bootstrap"`:

  Bootstrap conformal predictive interval (Qin, Piao, Ning and Shen,
  2025): a two-sided interval with \\P(L(X) \le T \le U(X)) \approx 1 -
  \alpha\\ (asymptotically) under general right censoring. The learner
  is refitted on one bootstrap resample, and \\U_i = \hat S^\*(Y_i \mid
  X_i)\\ is computed at each observed event time. The weights \\1 / \hat
  G(Y_i-)\\ turn the observed events into an estimate of the joint
  distribution of \\(T, X)\\. With the \\\alpha/2\\ and \\1 - \alpha/2\\
  weighted quantiles \\l\\ and \\r\\ of the \\U_i\\, the interval is
  \\\[\hat S^{-1}(r \mid x), \hat S^{-1}(l \mid x)\]\\ under the learner
  fitted on all the data. \\\hat G\\ is a Kaplan-Meier estimate
  (`cens = "marginal"`) or a Cox model on the model covariates
  (`cens = "covariates"`). The upper bound is `Inf` when the predicted
  curve does not fall to \\l\\ within the observed follow-up. The method
  was built for Cox-type working models (`"coxph"`, parametric
  learners), where its coverage is close to nominal. With a flexible
  learner (forest, boosting, neural network) the scores are computed on
  rows the bootstrap fit has seen, and the intervals can undercover; for
  such learners use `"csd"`, or `"cdr"` when censoring times are known
  for every subject.

- `"venn"`:

  Censoring-aware inductive Venn-Abers calibration (Vovk and
  Petej, 2014) of the survival probability at the horizon `tau`. The
  learner is fitted on the training set and its score is \\s(x) = \hat
  S(\tau \mid x)\\; the label is \\Z = 1\\T \> \tau\\\\. For a new
  subject, \\(s(x), y)\\ is added to the calibration scores for \\y =
  0\\ and \\y = 1\\ (after any equal score), a weighted increasing
  isotonic regression of \\Z\\ on \\s\\ is fitted, and its value at the
  added point gives \\p_0\\ and \\p_1\\. The merged probability is \\p =
  p_1 / (1 - p_0 + p_1)\\, which lies in \\\[p_0, p_1\]\\. With `ctime`
  (Type I censoring, as in `"cdr"`) the calibration set is the units
  with \\C \ge \tau\\, where \\Z\\ is always observed, as in the
  covariate-shift view of Candes, Lei and Ren (2023). With
  `cens = "marginal"` the weights are 1, and when censoring is
  independent of \\(T, X)\\ the pair \\(p_0, p_1)\\ is exactly
  calibrated in finite samples (Vovk and Petej, 2014, Theorem 1, applied
  to the \\C \ge \tau\\ subsample). With `cens = "covariates"` each
  unit, and the new subject, is weighted by \\1 / P(C \ge \tau \mid
  X)\\, a logistic regression on the model covariates fitted on the
  calibration set. Without `ctime` (general right censoring) the
  calibration set is the units whose \\Z\\ is observed (an event at or
  before \\\tau\\, or a follow-up past \\\tau\\), weighted by \\1 / \hat
  G(\min(Y, \tau)- \mid X)\\, and the new subject by \\1 / \hat G(\tau
  \mid x)\\; \\\hat G\\ is a Kaplan-Meier estimate (`cens = "marginal"`)
  or a Cox model on the model covariates (`cens = "covariates"`), fitted
  on the training set. This variant is calibrated only asymptotically.
  Scores are clipped to \\\[10^{-4}, 1 - 10^{-4}\]\\. `alpha` is not
  used.

## References

Candes, E., Lei, L. and Ren, Z. (2023). Conformalized survival analysis.
*Journal of the Royal Statistical Society: Series B*.
[doi:10.48550/arXiv.2103.09763](https://doi.org/10.48550/arXiv.2103.09763)

Qi, S., Yu, Y. and Greiner, R. (2024). Conformalized survival
distributions: a generic post-process to increase calibration.
*Proceedings of the 41st International Conference on Machine Learning*,
PMLR 235.
[doi:10.48550/arXiv.2405.07374](https://doi.org/10.48550/arXiv.2405.07374)

Qin, J., Piao, J., Ning, J. and Shen, Y. (2025). Conformal predictive
intervals in survival analysis: a resampling approach. *Biometrics*,
81(2), ujaf063.
[doi:10.1093/biomtc/ujaf063](https://doi.org/10.1093/biomtc/ujaf063)

Vovk, V. and Petej, I. (2014). Venn-Abers predictors. *Proceedings of
the 30th Conference on Uncertainty in Artificial Intelligence (UAI
2014)*, 829-838.
[doi:10.48550/arXiv.1211.0025](https://doi.org/10.48550/arXiv.1211.0025)

## See also

[`predict.survalis_conformal()`](https://elbadisyimad.com/survalis/reference/predict.survalis_conformal.md),
[`fit()`](https://elbadisyimad.com/survalis/reference/fit.md)

## Examples

``` r
tr <- veteran[1:100, ]; te <- veteran[101:137, ]
cs <- conformal(Surv(time, status) ~ age + karno, tr, "fastgbm", method = "csd", seed = 1)
predict(cs, te[1:3, ], times = c(30, 90, 180))
#> <survmat> survival  |  3 obs x 3 times  [30, 180]
#>           t=30      t=90     t=180
#> [1,] 0.9847521 0.9542563 0.9098841
#> [2,] 0.8095531 0.4948715 0.1931962
#> [3,] 0.8492823 0.6176596 0.2983102
bt <- conformal(Surv(time, status) ~ age + karno, tr, "densemlp", method = "bootstrap",
                alpha = 0.2, seed = 1)
head(predict(bt, te))
#>       lower    upper
#> 1 26.606434 641.3812
#> 2 17.365787 453.1514
#> 3 16.122359 448.2983
#> 4 34.118959 819.2971
#> 5 12.898756 323.4828
#> 6  4.695113 207.8487
va <- conformal(Surv(time, status) ~ age + karno, tr, "fastgbm", method = "venn", tau = 90,
                seed = 1)
head(predict(va, te))
#>          p0        p1         p
#> 1 0.7300617 1.0000000 0.7874399
#> 2 0.5639017 0.6760563 0.6078798
#> 3 0.5851676 0.7735004 0.6509123
#> 4 0.6728972 0.7735004 0.7027968
#> 5 0.5093339 0.6151655 0.5562922
#> 6 0.1054816 0.3460152 0.2789245
```
