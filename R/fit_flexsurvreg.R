#' Fit a Parametric Survival Regression Model
#'
#' Fits a fully parametric survival regression model by maximum likelihood, with
#' covariates on the location (accelerated failure time) for the Weibull,
#' exponential, log-normal, log-logistic and generalized gamma distributions and
#' on the rate (proportional hazards) for the Gompertz, as \pkg{flexsurv}'s
#' \code{flexsurvreg()} parameterizes them. Returns an `mlsurv_model`.
#'
#' @param formula A \code{Surv(time, status) ~ predictors} formula.
#' @param data A data frame containing the variables in the model.
#' @param dist One of `"weibull"` (default), `"exponential"`, `"lognormal"`,
#'   `"loglogistic"`, `"gompertz"` or `"gengamma"` (also `"exp"`, `"lnorm"`,
#'   `"llogis"`).
#' @param ... Passed to \code{survival::survreg()} for the first four
#'   distributions; ignored otherwise.
#'
#' @details The first four are fitted with \code{survival::survreg()}. The
#'   generalized gamma (Prentice 1974; location \eqn{\mu = x^\top\beta}, scale
#'   \eqn{\sigma}, shape \eqn{Q}) and the Gompertz (hazard
#'   \eqn{b e^{a t}}, \eqn{\log b = x^\top\beta}) are fitted with
#'   \code{stats::optim()} (BFGS) from Weibull and exponential starting values.
#'   Estimates match \code{flexsurv::flexsurvreg()}.
#'
#' @return An object of class \code{mlsurv_model} with \code{model} (the
#'   distribution, coefficients \code{beta}, ancillary parameters \code{anc},
#'   log-likelihood and design information), \code{learner}, \code{formula},
#'   \code{data}, \code{time}, \code{status}.
#'
#' @references Prentice RL (1974). A log gamma model and its maximum likelihood
#'   estimation. Biometrika 61:539-544.
#'
#' @examples
#' mod_flex <- fit_flexsurvreg(Surv(time, status) ~ age + celltype + karno,
#'                             data = veteran, dist = "weibull")
#' @keywords internal
#' @noRd

fit_flexsurvreg <- function(formula, data, dist = "weibull", ...) {
  dist <- unname(FLEX_DIST[match.arg(dist, names(FLEX_DIST))])
  formula <- stats::formula(stats::terms(formula, data = data))
  mf <- stats::model.frame(formula, data)
  tt <- stats::terms(mf); y <- stats::model.response(mf)
  X <- stats::model.matrix(tt, mf)
  m <- if (dist %in% c("weibull", "exponential", "lognormal", "loglogistic")) {
    f <- survival::survreg(formula, data = data, dist = dist, ...)
    list(beta = stats::coef(f), anc = c(sigma = f$scale), loglik = f$loglik[2])
  } else .flex_mle(dist, X, y[, 1], y[, 2], formula, data)
  structure(list(
    model = c(list(dist = dist), m, list(terms = tt, xlevels = stats::.getXlevels(tt, mf))),
    learner = "flexsurvreg",
    formula = formula,
    data = data,
    time = all.vars(formula[[2]])[[1]],
    status = all.vars(formula[[2]])[[2]]
  ), class = "mlsurv_model", engine = "survalis")
}

FLEX_DIST <- c(weibull = "weibull", exponential = "exponential", exp = "exponential",
               lognormal = "lognormal", lnorm = "lognormal", loglogistic = "loglogistic",
               llogis = "loglogistic", gompertz = "gompertz", gengamma = "gengamma")

# log S(t) and log h(t) given the linear predictor lp and ancillary parameters
.flex_logS <- function(dist, t, lp, anc) switch(dist,
  gompertz = { a <- anc[["shape"]]; -exp(lp) * if (abs(a) < 1e-10) t else expm1(a * t) / a },
  gengamma = {
    s <- anc[["sigma"]]; Q <- anc[["Q"]]; w <- (log(t) - lp) / s
    if (abs(Q) < 1e-8) stats::pnorm(w, lower.tail = FALSE, log.p = TRUE)
    else stats::pgamma(exp(Q * w) / Q^2, 1 / Q^2, lower.tail = Q < 0, log.p = TRUE)
  },
  log1p(-survival::psurvreg(t, lp, anc[["sigma"]], dist)))

.flex_logf <- function(dist, t, lp, anc) switch(dist,
  gompertz = lp + anc[["shape"]] * t + .flex_logS(dist, t, lp, anc),
  gengamma = {
    s <- anc[["sigma"]]; Q <- anc[["Q"]]; w <- (log(t) - lp) / s
    if (abs(Q) < 1e-8) stats::dnorm(w, log = TRUE) - log(s * t)
    else { k <- 1 / Q^2; log(abs(Q)) - log(s * t) + k * log(k) + k * (Q * w - exp(Q * w)) - lgamma(k) }
  })

# Maximum likelihood for the Gompertz and generalized gamma, parameters (beta, anc) with sigma
# on the log scale. Time is divided by its median during optimisation, which puts the Gompertz
# shape (1 / time units) on a scale BFGS handles, then mapped back; BFGS is restarted from its
# own solution until the log-likelihood stops improving.
.flex_mle <- function(dist, X, time, status, formula, data) {
  ts <- stats::median(time); p <- ncol(X); gz <- dist == "gompertz"
  st <- if (gz) {
    c(-stats::coef(survival::survreg(formula, data = data, dist = "exponential")) + c(log(ts), rep(0, p - 1)), 0)
  } else {
    w <- survival::survreg(formula, data = data, dist = "weibull")
    c(stats::coef(w) - c(log(ts), rep(0, p - 1)), log(w$scale), 1)
  }
  anc <- function(th) if (gz) c(shape = th[[p + 1]]) else c(sigma = exp(th[[p + 1]]), Q = th[[p + 2]])
  u <- time / ts
  nll <- function(th) {
    lp <- drop(X %*% th[seq_len(p)]); a <- anc(th)
    -sum(ifelse(status == 1, .flex_logf(dist, u, lp, a), .flex_logS(dist, u, lp, a)))
  }
  # analytic Gompertz score: H = e^lp (e^{a u} - 1) / a is the cumulative hazard
  gr <- if (gz) function(th) {
    lp <- drop(X %*% th[seq_len(p)]); a <- th[[p + 1]]; e <- exp(lp)
    H <- e * if (abs(a) < 1e-10) u else expm1(a * u) / a
    dHa <- e * if (abs(a) < 1e-10) u^2 / 2 else (u * exp(a * u) / a - expm1(a * u) / a^2)
    -c(crossprod(X, status - H), sum(status * u - dHa))
  }
  o <- list(par = unname(st), value = nll(st))
  repeat {
    o2 <- stats::optim(o$par, nll, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-14))
    done <- o$value - o2$value < 1e-9; o <- o2
    if (done) break
  }
  th <- o$par; th[1] <- th[1] + if (gz) -log(ts) else log(ts)
  if (gz) th[p + 1] <- th[p + 1] / ts
  list(beta = stats::setNames(th[seq_len(p)], colnames(X)), anc = anc(th),
       loglik = -o$value - sum(status == 1) * log(ts), convergence = o$convergence)
}

#' Predict Survival Probabilities from a Parametric Survival Model
#'
#' Survival probabilities at `times` from a model fitted with
#' \code{fit_flexsurvreg()}.
#'
#' @param object A fitted \code{mlsurv_model} returned by \code{fit_flexsurvreg()}.
#' @param newdata A data frame of new observations.
#' @param times Numeric vector of time points.
#' @param ... Not used.
#'
#' @return A data frame with one row per observation in \code{newdata} and
#'   columns `"t=<time>"`.
#'
#' @examples
#' mod_flex <- fit_flexsurvreg(Surv(time, status) ~ age + celltype + karno,
#'                             data = veteran, dist = "weibull")
#' predict_flexsurvreg(mod_flex, newdata = veteran[1:5, ], times = c(100, 200, 300))
#' @keywords internal
#' @noRd

predict_flexsurvreg <- function(object, newdata, times, ...) {
  if (!is.null(object$learner) && object$learner != "flexsurvreg") {
    warning("Object passed to predict_flexsurvreg() may not come from fit_flexsurvreg().")
  }
  m <- object$model; tt <- stats::delete.response(m$terms)
  lp <- drop(stats::model.matrix(tt, stats::model.frame(tt, as.data.frame(newdata), xlev = m$xlevels)) %*% m$beta)
  S <- vapply(as.numeric(times), function(t) if (t <= 0) rep(1, length(lp)) else
    exp(.flex_logS(m$dist, rep(t, length(lp)), lp, m$anc)), numeric(length(lp)))
  .finalize_survmat(matrix(S, length(lp)), times = times)
}



#' Tune Parametric Survival Models with flexsurvreg
#'
#' Performs hyperparameter tuning for \code{fit_flexsurvreg} over a grid
#' of parametric distributions using cross-validation. Returns either a summary
#' table of performance metrics or a refitted best model.
#'
#' @param formula A \code{Surv}-based survival formula.
#' @param data A data frame containing the variables in the model.
#' @param times Numeric vector of time points at which to evaluate performance.
#' @param param_grid Character vector of distributions to test
#'   (default = \code{c("weibull", "exponential", "lognormal")}).
#' @param metrics Character vector of performance metrics to compute
#'   (default = \code{c("cindex", "ibs")}).
#' @param folds Integer, number of cross-validation folds (default = 5).
#' @param seed Random seed for reproducibility.
#' @param ncores Integer number of CPU cores passed to \code{cv_survlearner}
#'   for fold evaluation (default \code{1}).
#' @param refit_best Logical; if \code{TRUE}, refits the best-performing model
#'   on the full dataset and returns it. If \code{FALSE}, returns the tuning results.
#' @param ... Additional arguments passed to \code{fit_flexsurvreg}.
#'
#' @return If \code{refit_best = FALSE}, returns a data frame of tuning results
#'   with one row per distribution and columns for each metric.  
#'   If \code{refit_best = TRUE}, returns the best \code{mlsurv_model} object.
#'
#' @examples
#'
#' res <- tune_flexsurvreg(Surv(time, status) ~ age + karno + celltype,
#'                         data = veteran,
#'                         param_grid = c("weibull", "exponential", "lognormal"),
#'                         times = c(100, 200, 300))
#' print(res)
#'
#' best_mod <- tune_flexsurvreg(Surv(time, status) ~ age + karno + celltype,
#'                              data = veteran,
#'                              param_grid = c("weibull", "exponential", "lognormal"),
#'                              times = c(100, 200, 300),
#'                              refit_best = TRUE)
#' summary(best_mod)
#' @keywords internal
#' @noRd

tune_flexsurvreg <- function(formula, data, times,
                          param_grid = c("weibull", "exponential", "lognormal"),
                          metrics = c("cindex", "ibs"),
                          folds = 5, seed = 123,
                          ncores = 1,
                          refit_best = FALSE, ...) {

  results <- .map_rbind_dt(param_grid, function(d) {
    cv_results <- cv_survlearner(
      formula = formula,
      data = data,
      fit_fun = fit_flexsurvreg,
      pred_fun = predict_flexsurvreg,
      times = times,
      metrics = metrics,
      folds = folds,
      seed = seed,
      ncores = ncores,
      dist = d,
      ...
    )

    summary <- cv_summary(cv_results)
    .wide_metric_row(list(dist = d), summary)
  })

  maximize <- .metric_maximize(metrics[1])
  results <- .arrange_by_metric_dt(results, metrics[1], maximize)

  if (!refit_best) {
    class(results) <- c("tuned_surv", class(results))
    attr(results, "metrics") <- metrics
    attr(results, "formula") <- formula
    return(results)
  } else {
    best_row <- results[1, ]
    best_model <- fit_flexsurvreg(
      formula = formula,
      data = data,
      dist = best_row$dist,
      ...
    )
    return(best_model)  # will be of class mlsurv_model
  }
}
