#' Fit a Conditional Inference Survival Forest
#'
#' Fits a survival forest model using the `partykit::cforest()` implementation
#' of conditional inference trees for right-censored survival data.
#'
#' @param formula A `Surv()` survival formula specifying the outcome and predictors.
#' @param data A data frame containing the variables in the model.
#' @param teststat Character string specifying the test statistic to use 
#'   (default = `"quad"`). See `cforest_control()`.
#' @param testtype Character string specifying the type of test 
#'   (default = `"Univariate"`).
#' @param mincriterion Numeric, the value of the test statistic that must be
#'   exceeded for a split to be performed (default = `0`).
#' @param ntree Integer, number of trees to grow (default = `500`).
#' @param mtry Integer, number of variables randomly selected at each node
#'   (default = `5`, capped at the number of predictors).
#' @param replace Logical, whether sampling of cases is with replacement
#'   (default = `TRUE`).
#' @param fraction Proportion of samples to draw if `replace = FALSE`
#'   (default = `0.632`).
#' @param ... Additional arguments passed to `partykit::ctree_control()`.
#'
#' @return An object of class `"mlsurv_model"`, containing:
#'   \item{model}{The fitted `cforest` model.}
#'   \item{learner}{Character string `"cforest"`.}
#'   \item{formula}{The model formula.}
#'   \item{data}{The training data.}
#'
#' @details This function wraps `partykit::cforest()` to fit a conditional inference
#'   forest for survival analysis, returning an `mlsurv_model` object compatible
#'   with `predict_cforest()` and the `survalis` framework.
#'
#' @examplesIf requireNamespace("partykit", quietly = TRUE)
#' mod <- fit_cforest(Surv(time, status) ~ age + celltype + karno, data = veteran)
#' head(predict_cforest(mod, newdata = veteran[1:5, ], times = c(100, 200)))
#'
#' @keywords internal
#' @noRd

fit_cforest <- function(formula, data,
                        teststat = "quad",
                        testtype = "Univariate",
                        mincriterion = 0,
                        ntree = 500,
                        mtry = 5,
                        replace = TRUE,
                        fraction = 0.632,
                        ...) {
  # partykit caps mtry at the number of inputs with a warning on every tree
  # set; cap it here once so tuning grids shared across data sets stay quiet.
  n_inputs <- length(attr(stats::terms(formula, data = data), "term.labels"))
  mtry <- min(mtry, max(1L, n_inputs))

  # majority = TRUE: rows a split cannot route (e.g. a factor level unseen in a node) go to
  # the larger child, as in party, instead of a random one that makes predict() stochastic.
  model <- partykit::cforest(
    formula = formula,
    data = data,
    control = partykit::ctree_control(teststat = teststat, testtype = testtype,
                                      mincriterion = mincriterion, saveinfo = FALSE,
                                      majority = TRUE, ...),
    ntree = ntree,
    mtry = mtry,
    perturb = list(replace = replace, fraction = fraction)
  )

  structure(
    list(
      model = model,
      learner = "cforest",
      formula = formula,
      data = data
    ),
    class = "mlsurv_model",
    engine = "partykit"
  )
}


#' Predict Survival Probabilities from a Conditional Inference Survival Forest
#'
#' Generates predicted survival probabilities at specified time points from a
#' fitted `cforest` survival model.
#'
#' @param object An `mlsurv_model` object returned by `fit_cforest()`.
#' @param newdata A data frame containing the predictor variables for prediction.
#' @param times A numeric vector of time points at which to estimate survival
#'   probabilities.
#' @param ... Not used, included for compatibility.
#'
#' @return A data frame of survival probabilities with one row per observation
#'   in `newdata` and one column per requested time point (named `"t=<time>"`).
#'
#' @details Survival curves are extracted from the fitted `cforest` model and
#'   read as step functions at the requested time points, with survival equal
#'   to 1 before the first time in each curve.
#'
#' @examplesIf requireNamespace("partykit", quietly = TRUE)
#' mod <- fit_cforest(Surv(time, status) ~ age + celltype + karno, data = veteran)
#' predict_cforest(mod, newdata = veteran[1:5, ], times = c(100, 200, 300))
#'
#' @keywords internal
#' @noRd

predict_cforest <- function(object, newdata, times, ...) {



  if (!is.null(object$learner) && object$learner != "cforest") {
    warning("Object passed to predict_cforest() may not come from fit_cforest().")
  }



  newdata <- as.data.frame(newdata)

  # get survival predictions from cforest
  survlist <- suppressMessages(
    predict(object$model, newdata = newdata, type = "prob")
  )

  # read each curve at the requested times
  survmat <- .rows_by_times(sapply(survlist, function(sfit) {
    s_time <- sfit$time
    s_surv <- sfit$surv

    if (is.null(s_time) || is.null(s_surv) || length(s_surv) == 0) {
      return(rep(NA, length(times)))
    }

    # Kaplan-Meier step lookup, with S(t) = 1 before the first time
    as.numeric(.step_surv(matrix(s_surv, nrow = 1), s_time, times))
  }))

  .finalize_survmat(survmat, times = times)
}

#' Tune a Conditional Inference Survival Forest
#'
#' Performs cross-validated hyperparameter tuning for a conditional inference
#' survival forest using the `fit_cforest()` and `predict_cforest()` functions.
#'
#' @param formula A `Surv()` survival formula specifying the outcome and predictors.
#' @param data A data frame containing the variables in the model.
#' @param times A numeric vector of time points at which to evaluate performance.
#' @param param_grid A data frame or list specifying the grid of hyperparameter
#'   values to evaluate. Columns should include `ntree`, `mtry`, `mincriterion`,
#'   and `fraction`.
#' @param metrics A character vector of performance metrics to compute 
#'   (default = `c("cindex", "ibs")`).
#' @param folds Integer, number of cross-validation folds (default = `5`).
#' @param seed Integer, random seed for reproducibility.
#' @param ncores Integer number of CPU cores passed to \code{cv_survlearner}
#'   for fold evaluation (default \code{1}).
#' @param refit_best Logical, if `TRUE` refits a model with the best-performing
#'   hyperparameters and returns it; otherwise returns a summary table of results.
#' @param ... Additional arguments passed to `fit_cforest()`.
#'
#' @return If `refit_best = FALSE`, a data frame of mean cross-validation scores
#'   for each hyperparameter combination (class `"tuned_surv"`).  
#'   If `refit_best = TRUE`, an `mlsurv_model` object fitted with the optimal
#'   hyperparameters.
#'
#' @details Cross-validation is performed using `cv_survlearner()` and results
#'   are sorted in descending order of the first metric specified in `metrics`.
#'
#' @examplesIf requireNamespace("partykit", quietly = TRUE)
#' grid <- expand.grid(
#'   ntree = c(50, 100),
#'   mtry = c(2, 4),
#'   mincriterion = c(0, 0.95),
#'   fraction = c(0.632)
#' )
#' res <- tune_cforest(Surv(time, status) ~ age + celltype + karno,
#'   data = veteran,
#'   times = c(100, 200),
#'   param_grid = grid,
#'   folds = 3
#' )
#' print(res)
#'
#' @keywords internal
#' @noRd

tune_cforest <- function(formula, data, times,
                         param_grid = expand.grid(
                           ntree = c(100, 300),
                           mtry = c(2, 3),
                           mincriterion = c(0, 0.95),
                           fraction = c(0.5, 0.632)
                         ),
                         metrics = c("cindex", "ibs"),
                         folds = 5, seed = 123,
                         ncores = 1,
                         refit_best = FALSE, ...) {

  results <- .pmap_rbind_dt(param_grid, function(ntree, mtry, mincriterion, fraction) {
    cv_results <- cv_survlearner(
      formula = formula,
      data = data,
      fit_fun = fit_cforest,
      pred_fun = predict_cforest,
      times = times,
      metrics = metrics,
      folds = folds,
      seed = seed,
      ncores = ncores,
      ntree = ntree,
      mtry = mtry,
      mincriterion = mincriterion,
      fraction = fraction,
      ...
    )

    summary <- cv_summary(cv_results)
    .wide_metric_row(
      list(ntree = ntree, mtry = mtry, mincriterion = mincriterion, fraction = fraction),
      summary
    )
  }, learner = "cforest")

  maximize <- .metric_maximize(metrics[1])
  results <- .arrange_by_metric_dt(results, metrics[1], maximize)

  if (!refit_best) {
    class(results) <- c("tuned_surv", class(results))
    attr(results, "metrics") <- metrics
    attr(results, "formula") <- formula
    return(results)
  } else {
    best_row <- results[1, ]
    best_model <- fit_cforest(
      formula = formula,
      data = data,
      ntree = best_row$ntree,
      mtry = best_row$mtry,
      mincriterion = best_row$mincriterion,
      fraction = best_row$fraction,
      ...
    )
    return(best_model)
  }
}
