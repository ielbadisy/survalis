#' Fit a Cox Model with Fast Backward Selection (mlsurv_model-compatible)
#'
#' Fits a Cox proportional hazards model, selects terms by fast backward
#' elimination and refits the selected model, returning an `mlsurv_model`
#' object compatible with the `survalis` evaluation and cross-validation pipeline.
#'
#' @section Engine:
#' Lawless and Singhal (1978) fast backward elimination on Wald statistics of
#' whole terms, as \code{rms::fastbw()} with residual tests and as used by
#' `fit_selectcox()`, which it reproduces (same terms, same predictions).
#' Terms are dropped while the residual chi-square of all dropped terms is below
#' its AIC penalty (\code{rule = "aic"}) or is not significant at 0.05
#' (\code{rule = "p"}). The selected model is refitted with
#' \code{survival::coxph(ties = "efron")}; a kept interaction is refitted with
#' its main effects. When no term is kept the model is the Kaplan-Meier estimate.
#'
#' @param formula A survival formula of the form `Surv(time, status) ~ predictors`.
#' @param data A `data.frame` containing all variables referenced in `formula`.
#' @param rule Selection rule, \code{"aic"} (default) or \code{"p"}.
#'
#' @return An object of class `mlsurv_model`, a named list with elements:
#' \describe{
#'   \item{model}{A list with `fit` (the refitted `coxph`, or a `survfit`
#'     Kaplan-Meier curve when no term is kept) and `In` (kept term labels).}
#'   \item{learner}{`"selectcox"`.}
#'   \item{formula}{The survival formula, with `.` expanded.}
#'   \item{data}{The training data.}
#'   \item{rule}{The selection rule used.}
#' }
#'
#' @seealso `predict_selectcox()`, `tune_selectcox()`
#'
#' @references
#' Lawless JF, Singhal K (1978). Efficient screening of nonnormal regression
#' models. Biometrics 34:318-327.
#'
#' @examples
#' mod <- fit_selectcox(Surv(time, status) ~ age + celltype + karno, data = veteran)
#'
#' @keywords internal
#' @noRd

fit_selectcox <- function(formula, data, rule = "aic") {
  rule <- match.arg(rule, c("aic", "p"))
  # expand `.` against `data` (the outcome columns are excluded)
  formula <- stats::formula(stats::terms(formula, data = data))
  full <- survival::coxph(formula, data = data, ties = "efron", x = TRUE)
  kept <- if (length(stats::coef(full))) .fastbw(full, rule) else character()
  # no term kept: the Kaplan-Meier estimate, as pec::selectCox(); a kept interaction is refitted
  # with its main effects (a:b -> a * b), as rms labels it
  fit <- if (length(kept)) {
    survival::coxph(stats::update(formula, stats::reformulate(gsub(":", " * ", kept, fixed = TRUE))),
                    data = data, ties = "efron",
                    model = TRUE)
  } else survival::survfit(stats::update(formula, . ~ 1), data = data)

  structure(list(
    model = list(fit = fit, In = kept),
    learner = "selectcox",
    formula = formula,
    data = data,
    rule = rule
  ), class = "mlsurv_model", engine = "survival")
}

# Fast backward elimination of whole terms (Lawless and Singhal 1978), as rms::fastbw()
# with type = "residual": drop the term with the smallest Wald criterion (approximate reduced
# model, no refit) while the residual chi-square of all dropped terms stays below its AIC
# (rule = "aic") or is not significant at 0.05 (rule = "p"). Returns the kept term labels.
.fastbw <- function(fit, rule) {
  b0 <- stats::coef(fit); V0 <- stats::vcov(fit)
  asg <- fit$assign; labs <- names(asg); keep <- seq_along(asg)
  wald <- function(q, b, V) drop(b[q] %*% solve(V[q, q, drop = FALSE], b[q]))
  b <- b0; V <- V0
  while (length(keep)) {
    cols <- unlist(asg[keep])
    crit <- vapply(keep, function(j) {
      q <- match(asg[[j]], cols); x <- wald(q, b, V)
      if (rule == "aic") x - 2 * length(q) else stats::pchisq(x, length(q))
    }, 0)
    j <- keep[which.min(crit)]
    inn <- setdiff(cols, asg[[j]]); out <- setdiff(seq_along(b0), inn)
    r <- wald(out, b0, V0)
    if (if (rule == "aic") r - 2 * length(out) > 0 else stats::pchisq(r, length(out), lower.tail = FALSE) <= 0.05)
      break
    keep <- setdiff(keep, j)
    if (length(inn)) {
      W <- V0[inn, out, drop = FALSE] %*% solve(V0[out, out, drop = FALSE])
      b <- drop(b0[inn] - W %*% b0[out]); V <- V0[inn, inn, drop = FALSE] - W %*% V0[out, inn, drop = FALSE]
    }
  }
  labs[keep]
}

#' Predict Survival Probabilities with a Selected Cox Model
#'
#' Survival probabilities at `times` from a `fit_selectcox()` model: the Cox
#' curve from \code{survival::survfit()} (Efron baseline hazard), or the
#' Kaplan-Meier curve when no term was kept. Survival is held after the last
#' training time.
#'
#' @param object A fitted `mlsurv_model` returned by `fit_selectcox()`.
#' @param newdata A `data.frame` with the predictors used at training time.
#' @param times Numeric vector of evaluation times.
#'
#' @return A `data.frame` with one row per observation in `newdata` and columns
#' `t={time}` of survival probabilities.
#'
#' @seealso `fit_selectcox()`, `tune_selectcox()`
#'
#' @examples
#' mod <- fit_selectcox(Surv(time, status) ~ age + celltype + karno, data = veteran)
#' predict_selectcox(mod, newdata = veteran[1:5, ], times = c(100, 200, 300))
#'
#' @keywords internal
#' @noRd

predict_selectcox <- function(object, newdata, times) {
  if (!is.null(object$learner) && object$learner != "selectcox") {
    warning("Object passed to predict_selectcox() may not come from fit_selectcox().")
  }
  # Efron baseline hazard (ties = "efron"); survival is held after the last event time
  fit <- object$model$fit
  if (!inherits(fit, "coxph")) {
    S <- matrix(fit$surv, nrow(newdata), length(fit$surv), byrow = TRUE)
    return(.finalize_survmat(.step_surv(S, fit$time, times), times = times))
  }
  sf <- survival::survfit(fit, newdata = as.data.frame(newdata), se.fit = FALSE)
  .finalize_survmat(.step_surv(t(sf$surv), sf$time, times), times = times)
}



tune_selectcox <- function(formula, data, times,
                           rules = c("aic", "p"),
                           metrics = c("cindex", "ibs"),
                           folds = 5,
                           seed = 123,
                           ncores = 1,
                           refit_best = TRUE,
                           ...) {

  results <- .map_rbind_dt(rules, function(rule) {
    cv_results <- cv_survlearner(
      formula = formula,
      data = data,
      fit_fun = fit_selectcox,
      pred_fun = predict_selectcox,
      times = times,
      metrics = metrics,
      folds = folds,
      seed = seed,
      ncores = ncores,
      rule = rule,
      ...
    )

    summary <- cv_summary(cv_results)
    .wide_metric_row(list(rule = rule), summary)
  })

  maximize <- .metric_maximize(metrics[1])
  results <- .arrange_by_metric_dt(results, metrics[1], maximize)

  if (refit_best) {
    best_rule <- results$rule[1]
    model <- fit_selectcox(
      formula = formula,
      data = .complete_cases_df(data, all.vars(formula)),
      rule = best_rule,
      ...
    )
    attr(model, "tuning_results") <- results
    return(model)
    }

  class(results) <- c("tuned_surv", class(results))
  return(results)
  }
