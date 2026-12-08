#' Fit an Additive Hazards (Aalen) Model
#'
#' Fits Aalen's additive hazards regression model by least squares and returns an
#' \code{mlsurv_model} compatible with the \pkg{survalis} workflow.
#'
#' @param formula A survival formula \code{Surv(time, status) ~ predictors}.
#' @param data A data frame containing the variables in \code{formula}.
#' @param max.time Optional time after which the coefficients are not estimated
#'   (held constant). Default: the last event time.
#'
#' @details
#' The Aalen model assumes an additive hazard:
#' \deqn{\lambda(t \mid X) = \beta_0(t) + X^\top \beta(t),}
#' with nonparametric cumulative coefficient functions
#' \eqn{B(t) = \int_0^t \beta(s) ds}. At each event time \eqn{t} the increment is the
#' least-squares estimate \eqn{dB(t) = (X_t^\top X_t)^{-1} X_t^\top dN(t)} over the risk
#' set (Aalen 1989), with tied events handled together; it is zero when
#' \eqn{X_t^\top X_t} is ill-conditioned (reciprocal condition number below
#' \eqn{10^{-7}}, on standardized non-binary covariates), as in timereg. Survival is \eqn{S(t \mid x) = \exp(-x^\top B(t))},
#' made non-increasing in \eqn{t}. This matches \code{timereg::aalen()} on data without
#' tied event times (timereg breaks ties at random).
#'
#' Aalen OO (1989). A linear regression model for the analysis of life times.
#' Statistics in Medicine 8:907-925.
#'
#' @return A list of class \code{"mlsurv_model"} with elements:
#' \code{model} (event times \code{time}, cumulative coefficients \code{cum}, and the
#' design information), \code{learner="aalen"}, \code{engine="survalis"}, \code{formula},
#' \code{data}.
#'
#' @examples
#' \donttest{
#'   mod_aalen <- fit_aalen(
#'     Surv(time, status) ~ trt + karno + age,
#'     data = veteran
#'   )
#'   head(predict_aalen(mod_aalen, newdata = veteran[1:5, ], times = c(50, 100, 150)))
#' }
#' @keywords internal
#' @noRd
fit_aalen <- function(formula, data, max.time = NULL) {
  # expand `.` against `data` (the outcome columns are excluded)
  formula <- stats::formula(stats::terms(formula, data = data))
  mf <- stats::model.frame(formula, data)
  tt <- stats::terms(mf); y <- stats::model.response(mf)
  X <- stats::model.matrix(tt, mf)
  # non-binary covariates are standardized (x'B(t) is unchanged), so the conditioning rule
  # below does not depend on their units
  bin <- apply(X, 2, function(v) all(v %in% 0:1))
  ctr <- ifelse(bin, 0, colMeans(X)); scl <- ifelse(bin, 1, apply(X, 2, stats::sd))
  X <- sweep(sweep(X, 2, ctr), 2, scl, "/")
  time <- y[, 1]; ev <- y[, 2] == 1; p <- ncol(X)
  # risk-set X'X at each time by reverse cumulative sums of x x' over the ordered times
  rs <- rowsum(X[, rep(seq_len(p), p), drop = FALSE] * X[, rep(seq_len(p), each = p), drop = FALSE], time)
  rc <- apply(rs, 2, function(v) rev(cumsum(rev(v))))
  dX <- rowsum(X[ev, , drop = FALSE], time[ev])
  ut <- as.numeric(rownames(dX))
  if (!is.null(max.time)) { dX <- dX[ut <= max.time, , drop = FALSE]; ut <- ut[ut <= max.time] }
  rc <- matrix(rc, ncol = p * p)[match(ut, as.numeric(rownames(rs))), , drop = FALSE]
  # least-squares increment dB(t) = (X'X)^-1 X'dN(t), all tied events at once; zero when X'X
  # is ill-conditioned (reciprocal condition number < 1e-7), the rule of timereg::aalen()
  dB <- t(vapply(seq_along(ut), function(k) {
    A <- matrix(rc[k, ], p)
    if (rcond(A) < 1e-7) numeric(p) else solve(A, dX[k, ])
  }, numeric(p)))
  B <- apply(matrix(dB, ncol = p), 2, cumsum)

  structure(list(
    model   = list(time = ut, cum = matrix(B, ncol = p, dimnames = list(NULL, colnames(X))),
                   terms = tt, xlevels = stats::.getXlevels(tt, mf), center = ctr, scale = scl),
    learner = "aalen",
    engine  = "survalis",
    formula = formula,
    data    = data
  ), class = "mlsurv_model")
}

#' Predict Survival from an Aalen Additive Hazards Model
#'
#' Computes survival probabilities at specified time points from a model fitted
#' with \code{fit_aalen}.
#'
#' @param object An \code{"mlsurv_model"} returned by \code{fit_aalen}.
#' @param newdata A data frame of new observations.
#' @param times Numeric vector of time points at which to evaluate survival probabilities.
#'
#' @return A data frame (rows = observations, columns = \code{"t=<time>"}).
#'
#' @examples
#' \donttest{
#'   mod <- fit_aalen(Surv(time, status) ~ trt + karno + age, data = veteran, max.time = 600)
#'   head(predict_aalen(mod, newdata = veteran[1:5, ], times = 0:10))
#' }
#' @keywords internal
#' @noRd
predict_aalen <- function(object, newdata, times) {
  stopifnot(inherits(object, "mlsurv_model"))
  stopifnot(identical(object$learner, "aalen"))
  m <- object$model
  tt <- stats::delete.response(m$terms)
  X <- stats::model.matrix(tt, stats::model.frame(tt, as.data.frame(newdata), xlev = m$xlevels))
  S <- exp(-sweep(sweep(X, 2, m$center), 2, m$scale, "/") %*% t(m$cum))
  # exp(-x'B(t)) need not decrease. It is made monotone on the model's own jump times
  # up to max(times), then read at `times`, so S(t) does not depend on the requested grid.
  grid <- sort(unique(c(m$time[m$time <= max(times)], times)))
  S <- .finalize_survmat(.step_surv(S, m$time, grid), times = grid)
  S[, match(times, grid), drop = FALSE] |> stats::setNames(paste0("t=", times))
}
