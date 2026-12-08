#' Fit a Semiparametric Accelerated Failure Time Model (Least-Squares GEE)
#'
#' Fits the semiparametric AFT model \eqn{\log T = x^\top\beta + \epsilon} by the
#' least-squares estimating equations of \pkg{aftgee} (Chiou, Kang and Yan 2014) with one
#' subject per cluster, and returns an \code{mlsurv_model}.
#'
#' @param formula A survival formula of the form \code{Surv(time, status) ~ predictors}.
#' @param data A data.frame containing the variables in the model.
#' @param tol,maxit Relative tolerance and maximum number of least-squares iterations
#'   (defaults \code{1e-3} and \code{50}, as \code{aftgee::aftgee.control()}).
#'
#' @details
#' The starting value is the induced-smoothing Gehan rank estimator (Johnson and
#' Strawderman 2009), solved by Newton's method, with intercept
#' \eqn{\mathrm{mean}(\log T - x^\top b)}. Then each iteration imputes a censored log
#' time by \eqn{x^\top b + E(\epsilon \mid \epsilon > e_i)} from the Kaplan-Meier
#' estimate of the residuals and refits least squares (Buckley-James), until the largest
#' relative change in \eqn{b} is below \code{tol}. Without censoring it is ordinary least
#' squares on \eqn{\log T}. This reproduces \code{aftgee::aftgee()} (coefficients to
#' about 1e-8). No error distribution is assumed: \code{predict_aftgee()} uses the
#' Kaplan-Meier estimate of the residuals as the baseline.
#'
#' @return An object of class \code{mlsurv_model} with components \code{model}
#'   (\code{coef.res}, the final coefficients; \code{coef.init}, the Gehan start;
#'   \code{iter}), \code{learner} (\code{"aftgee"}), \code{formula}, \code{data},
#'   \code{design} and \code{baseline}.
#'
#' @references
#' Chiou SH, Kang S, Yan J (2014). Fitting accelerated failure time models in routine
#' survival analysis with R package aftgee. \emph{Journal of Statistical Software} 61(11).
#'
#' Johnson LM, Strawderman RL (2009). Induced smoothing for the semiparametric accelerated
#' failure time model: asymptotics and extensions to clustered data. \emph{Biometrika}
#' 96(3), 577-590.
#'
#' @examples
#' \donttest{
#' mod <- fit_aftgee(
#'   Surv(time, status) ~ trt + karno + age,
#'   data = veteran
#' )
#' head(predict_aftgee(mod, newdata = veteran[1:5, ], times = c(20, 60, 120)))
#' }

#'
#' @importFrom stats model.frame model.matrix model.response terms
#' @keywords internal
#' @noRd

fit_aftgee <- function(formula, data, tol = 1e-3, maxit = 50) {
  # expand `.` and record the training encoding (terms, factor levels,
  # contrasts, columns) so predict_aftgee() rebuilds the same design matrix
  design <- .survalis_design_fit(formula, data, intercept = TRUE)
  formula <- design$formula
  X <- design$x; y <- design$y; d <- y[, 2]
  t <- y[, 1]; t[t == 0] <- min(min(t[t > 0]) / 2, 1e-5)
  Y <- log(t); Z <- X[, -1, drop = FALSE]
  # no censoring: ordinary least squares on log time, as aftgee
  if (all(d == 1)) {
    b0 <- stats::lm.fit(X, Y)$coefficients; fit <- list(beta = b0, iter = 0L)
  } else {
    b0 <- .gehan_is(Y, Z, d, stats::lm.fit(X, Y)$coefficients[-1])
    b0 <- c(mean(Y - Z %*% b0), b0)
    fit <- .bj_ls(Y, X, d, b0, tol, maxit)
  }

  out <- structure(list(
    model = list(coef.res = stats::setNames(drop(fit$beta), colnames(X)),
                 coef.init = stats::setNames(drop(b0), colnames(X)), iter = fit$iter),
    learner = "aftgee",
    formula = formula,
    data = data,
    design = design[c("terms", "xlevels", "x_contrasts", "x_cols")]
  ), class = "mlsurv_model", engine = "survalis")
  out$baseline <- .aftgee_baseline(out)
  out
}

# Induced-smoothing Gehan estimator (Johnson and Strawderman 2009) of the AFT slopes: root of
#   U(b) = sum_{i<j} (x_i - x_j) [(d_i + d_j) Phi(sqrt(n) (e_j - e_i) / |x_i - x_j|) - d_j],
# e = Y - Zb, as aftgee's starting value. U has a positive semi-definite Jacobian (it is the
# gradient of a convex objective), so Newton's method with step halving finds the root.
.gehan_is <- function(Y, Z, d, b) {
  n <- length(Y); p <- ncol(Z)
  uj <- function(b, jac = TRUE) {
    e <- drop(Y - Z %*% b); U <- numeric(p); J <- matrix(0, p, p)
    for (i in seq_len(n - 1L)) {
      j <- (i + 1L):n; xd <- -sweep(Z[j, , drop = FALSE], 2, Z[i, ])
      r <- sqrt(rowSums(xd^2)); z <- sqrt(n) * (e[j] - e[i]) / r
      H <- stats::pnorm(z); H[is.nan(H)] <- 0
      U <- U + colSums(xd * ((d[i] + d[j]) * H - d[j]))
      if (jac) { g <- (d[i] + d[j]) * stats::dnorm(z) * sqrt(n) / r; g[!is.finite(g)] <- 0
                 J <- J + crossprod(xd * g, xd) }
    }
    list(U = U, J = J)
  }
  for (k in 1:100) {
    f <- uj(b); step <- solve(f$J, f$U); nu <- sum(f$U^2); h <- 1
    while (sum(uj(b - h * step, FALSE)$U^2) > nu && h > 1e-8) h <- h / 2
    b <- b - h * step
    if (max(abs(h * step)) < 1e-10 * (1 + max(abs(b)))) break
  }
  b
}

# Least-squares (Buckley-James) iteration of aftgee with one subject per cluster: impute a
# censored log time by x'b + E(e | e > e_i) from the Kaplan-Meier estimate of the residuals,
# refit ordinary least squares, until the largest relative change is below `tol`.
.bj_ls <- function(Y, X, d, b0, tol, maxit) {
  for (k in seq_len(maxit)) {
    lp <- drop(X %*% b0)
    Ey <- d * Y + (1 - d) * (.km_resid_mean(Y - lp, d) + lp)
    b1 <- drop(stats::lm.fit(X, Ey)$coefficients)
    if (max(abs(b1 - b0) / abs(b1)) < tol) break
    b0 <- b1
  }
  list(beta = b1, iter = k)
}

# E(e | e > e_i) from the Kaplan-Meier curve of the residuals (aftgee's eResC): the area under
# the curve beyond e_i divided by S(e_i), plus e_i; max(e) when S(e_i) = 0.
.km_resid_mean <- function(e, d) {
  u <- sort(unique(e)); k <- match(e, u); m <- length(u)
  S <- cumprod(1 - tabulate(k[d == 1], m) / rev(cumsum(rev(tabulate(k, m)))))
  r <- rev(cumsum(rev(c(diff(u), 0) * S))) / S + u
  r[is.nan(r)] <- max(u)
  r[k]
}

# Kaplan-Meier estimate of the error distribution from the censored
# residuals e = log(T) - x'beta on the training data. This is the
# semiparametric baseline of the AFT model (no distribution assumed).
.aftgee_baseline <- function(object) {
  # complete cases only, so the outcome and the linear predictor align
  d <- object$data[stats::complete.cases(object$data[, all.vars(object$formula), drop = FALSE]), , drop = FALSE]
  y <- stats::model.response(stats::model.frame(object$formula, d))
  lp <- .aftgee_lp(object, d)
  ok <- is.finite(lp) & y[, 1] > 0
  km <- survival::survfit(survival::Surv(log(y[ok, 1]) - lp[ok], y[ok, 2]) ~ 1)
  list(resid = km$time, surv = km$surv)
}

.aftgee_lp <- function(object, newdata) {
  beta <- object$model$coef.res
  if (!is.null(object$design)) {
    X <- .survalis_design_new(object$design, newdata)
    if (!is.null(names(beta)) && all(names(beta) %in% colnames(X))) {
      X <- X[, names(beta), drop = FALSE]
    }
  } else {
    X <- model.matrix(delete.response(terms(object$formula)), newdata)
  }
  as.numeric(X %*% beta)
}


#' Predict Survival Probabilities from a Semiparametric AFT Model
#'
#' Computes survival probabilities \eqn{S(t \mid x)} at specified time points from a fitted
#' semiparametric AFT model.
#'
#' @param object An \code{mlsurv_model} produced by \code{fit_aftgee}.
#' @param newdata A data.frame of predictor values for prediction.
#' @param times Numeric vector of time points at which to estimate survival probabilities.
#'   If \code{NULL}, a sequence of 20 values from \code{1} to the maximum observed time in
#'   \code{object$data} is used.
#'
#' @details
#' With \eqn{\log T = x^\top \beta + \epsilon} and \eqn{\hat S_0} the Kaplan-Meier
#' estimate of the survival function of the censored training residuals
#' \eqn{\log T_i - x_i^\top \hat\beta},
#' \deqn{S(t \mid x) = \hat S_0(\log t - x^\top \hat{\beta}),}
#' read as a step function (1 below the smallest residual, constant beyond the largest).
#'
#' @return A data.frame of survival probabilities with one row per \code{newdata} observation
#'   and one column per requested time (\code{"t=<time>"}).
#'
#' @examples
#'   mod <- fit_aftgee(Surv(time, status) ~ trt + karno + age, data = veteran)
#'   predict_aftgee(mod, newdata = veteran[1:5, ], times = c(20, 60, 120))
#'
#' @importFrom stats delete.response model.matrix terms
#' @keywords internal
#' @noRd

predict_aftgee <- function(object, newdata, times = NULL) {
  if (!is.null(object$learner) && object$learner != "aftgee") {
    warning("Object passed to predict_aftgee() may not come from fit_aftgee().")
  }

  log_time_pred <- .aftgee_lp(object, newdata)

  if (is.null(times)) {
    t_max <- max(object$data[[all.vars(object$formula[[2]])[1]]], na.rm = TRUE)
    times <- seq(1, t_max, length.out = 20)
  }

  # models fitted before the KM baseline was stored: rebuild it
  base <- object$baseline
  if (is.null(base)) base <- .aftgee_baseline(object)

  survmat <- vapply(times, function(t) {
    k <- findInterval(log(t) - log_time_pred, base$resid)
    c(1, base$surv)[k + 1L]
  }, numeric(length(log_time_pred)))
  if (!is.matrix(survmat)) survmat <- matrix(survmat, ncol = length(times))

  .finalize_survmat(survmat, times = times)
}
