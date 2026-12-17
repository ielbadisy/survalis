#' Conformal prediction for survival times
#'
#' Wraps any survalis learner in a conformal calibration step, giving predictions with a
#' distribution-free coverage guarantee: the guarantee holds whether or not the learner is
#' correctly specified. Three methods are available.
#'
#' \describe{
#'   \item{`"csd"`}{Conformalized survival distributions (Qi, Yu and Greiner, 2024). The data are
#'     split into a training and a conformal set. The learner is fitted on the training set and its
#'     predicted survival curves are cut at the survival levels `levels` (the percentile times
#'     \eqn{\hat q(\rho \mid x) = \hat S^{-1}(\rho \mid x)}). On the conformal set the scores are
#'     \eqn{s_j(\rho) = \hat q(\rho \mid x_j) - t_j}. A censored subject's time is drawn from the
#'     Kaplan-Meier "best guess" \eqn{S_{KM}(t \mid t > c_j)}. The percentile times are then shifted
#'     to \eqn{\hat q(\rho \mid x) - \mathrm{Quantile}[\rho; s(\rho)]} and the curve is rebuilt from
#'     the shifted points. The result is a calibrated survival curve for each new subject. The
#'     scores' quantile is computed under the exact distribution of the Kaplan-Meier sampling (the
#'     limit of the paper's Algorithm 1 as its repeat parameter grows), so there is no Monte Carlo
#'     error. `alpha` is not used.}
#'   \item{`"cdr"`}{Conformalized survival analysis (Candes, Lei and Ren, 2023): a lower predictive
#'     bound \eqn{\hat L(x)} with \eqn{P(T \ge \hat L(X)) \ge 1 - \alpha}. It needs Type I
#'     censoring, i.e. a censoring time known for every subject, including those who had the event
#'     (for example the end-of-study date); give its column in `ctime`. Units with
#'     \eqn{C \ge c_0} form the calibration set for the outcome \eqn{T \wedge c_0}. Each unit is
#'     weighted by \eqn{1 / P(C \ge c_0 \mid X)}, and the conformalized distribution regression score
#'     \eqn{\alpha - \hat F(T \wedge c_0 \mid X)} is used. With `cens = "marginal"` (censoring
#'     independent of the covariates) the weights are 1 and coverage holds in finite samples. With
#'     `cens = "covariates"`, \eqn{P(C \ge c_0 \mid X)} is a logistic regression on the model
#'     covariates. When `c0` is `NULL` it is chosen on the training set: the value from a grid of
#'     deciles of the censoring times that gives the largest mean bound on a 25% holdout.}
#'   \item{`"bootstrap"`}{Bootstrap conformal predictive interval (Qin, Piao, Ning and Shen, 2025):
#'     a two-sided interval with \eqn{P(L(X) \le T \le U(X)) \approx 1 - \alpha} (asymptotically)
#'     under general right censoring. The learner is refitted on one bootstrap resample, and
#'     \eqn{U_i = \hat S^*(Y_i \mid X_i)} is computed at each observed event time. The weights
#'     \eqn{1 / \hat G(Y_i-)} turn the observed events into an estimate of the joint distribution of
#'     \eqn{(T, X)}. With the \eqn{\alpha/2} and \eqn{1 - \alpha/2} weighted quantiles \eqn{l} and
#'     \eqn{r} of the \eqn{U_i}, the interval is
#'     \eqn{[\hat S^{-1}(r \mid x), \hat S^{-1}(l \mid x)]} under the learner fitted on all the data.
#'     \eqn{\hat G} is a Kaplan-Meier estimate (`cens = "marginal"`) or a Cox model on the model
#'     covariates (`cens = "covariates"`). The upper bound is `Inf` when the predicted curve does not
#'     fall to \eqn{l} within the observed follow-up.}
#' }
#'
#' @param formula A survival formula, `Surv(time, status) ~ predictors`.
#' @param data A data frame. Rows with a missing value in a model variable (or in `ctime`) are
#'   dropped with a warning.
#' @param model A learner id (`listlearners()$learner`) or a custom learner (see [fit()]).
#' @param method One of `"csd"` (default), `"cdr"`, `"bootstrap"`.
#' @param alpha Miscoverage level for `"cdr"` and `"bootstrap"` (default `0.1`).
#' @param spec Engine arguments for the learner (named list).
#' @param times Grid on which the learner's survival curves are computed and inverted. The default
#'   is up to 200 quantiles of the observed times, from the smallest to the largest.
#' @param prop Fraction of rows used to fit the learner in the split methods `"csd"` and `"cdr"`;
#'   the rest is the calibration set (default `0.5`).
#' @param ctime For `"cdr"`: name of the column of censoring times, known for every row.
#' @param c0 For `"cdr"`: the threshold \eqn{c_0}. `NULL` (default) chooses it on the training set.
#' @param cens How the censoring distribution depends on covariates, for `"cdr"` and `"bootstrap"`:
#'   `"marginal"` (default) or `"covariates"`.
#' @param levels For `"csd"`: survival levels \eqn{\rho} at which the curves are calibrated
#'   (default `seq(0.05, 0.95, 0.05)`).
#' @param seed Optional RNG seed for the split and the bootstrap resample.
#'
#' @return A `survalis_conformal` object; use [predict.survalis_conformal()] on new data.
#'
#' @references
#' Candes, E., Lei, L. and Ren, Z. (2023). Conformalized survival analysis. *Journal of the Royal
#' Statistical Society: Series B*. \doi{10.48550/arXiv.2103.09763}
#'
#' Qi, S., Yu, Y. and Greiner, R. (2024). Conformalized survival distributions: a generic
#' post-process to increase calibration. *Proceedings of the 41st International Conference on
#' Machine Learning*, PMLR 235. \doi{10.48550/arXiv.2405.07374}
#'
#' Qin, J., Piao, J., Ning, J. and Shen, Y. (2025). Conformal predictive intervals in survival
#' analysis: a resampling approach. *Biometrics*, 81(2), ujaf063. \doi{10.1093/biomtc/ujaf063}
#'
#' @seealso [predict.survalis_conformal()], [fit()]
#'
#' @examples
#' tr <- veteran[1:100, ]; te <- veteran[101:137, ]
#' cs <- conformal(Surv(time, status) ~ age + karno, tr, "fastgbm", method = "csd", seed = 1)
#' predict(cs, te[1:3, ], times = c(30, 90, 180))
#' bt <- conformal(Surv(time, status) ~ age + karno, tr, "densemlp", method = "bootstrap",
#'                 alpha = 0.2, seed = 1)
#' head(predict(bt, te))
#' @export
conformal <- function(formula, data, model, method = c("csd", "cdr", "bootstrap"), alpha = 0.1,
                      spec = list(), times = NULL, prop = 0.5, ctime = NULL, c0 = NULL,
                      cens = c("marginal", "covariates"), levels = seq(0.05, 0.95, 0.05),
                      seed = NULL) {
  method <- match.arg(method); cens <- match.arg(cens)
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("`alpha` must be in (0, 1).", call. = FALSE)
  if (method == "cdr" && (is.null(ctime) || !ctime %in% names(data))) {
    stop("method = \"cdr\" needs `ctime`: the column of censoring times known for every row ",
         "(Type I censoring).", call. = FALSE)
  }
  data <- .complete_cases_df(data, c(all.vars(formula), ctime), warn = TRUE)
  if (!is.null(seed)) set.seed(as.integer(seed))
  parsed <- .parse_surv_formula(formula, data)
  y <- data[[parsed$time_col]]; d <- .recode_status_vec(parsed, data)
  grid <- if (is.null(times)) default_times(y, NULL, n = 200L, range = c(0, 1)) else .resolve_times(times, y)
  out <- switch(method,
    csd = .conformal_csd(formula, data, model, spec, y, d, grid, prop, levels),
    cdr = .conformal_cdr(formula, data, model, spec, y, data[[ctime]], grid, prop, alpha, c0, cens),
    bootstrap = .conformal_boot(formula, data, model, spec, y, d, grid, alpha, cens))
  structure(c(out, list(method = method, alpha = alpha, grid = grid, n = nrow(data))),
            class = "survalis_conformal")
}

#' Predict from a conformal survival model
#'
#' @param object A `survalis_conformal` from [conformal()].
#' @param newdata A data frame of new subjects.
#' @param times For `"csd"`: times at which the calibrated curves are returned. The default is the
#'   grid of [predict.survalis_fit()].
#' @param ... Unused.
#' @return For `"csd"`, a `survmat` of calibrated survival probabilities. For `"cdr"`, a data frame
#'   with column `lower`. For `"bootstrap"`, a data frame with columns `lower` and `upper`.
#' @method predict survalis_conformal
#' @export
predict.survalis_conformal <- function(object, newdata, times = NULL, ...) {
  S <- as.matrix(predict(object$fit, newdata, times = object$grid))
  switch(object$method,
    cdr = data.frame(lower = .cdr_lpb(object, S, newdata)),
    bootstrap = data.frame(lower = .surv_inv(S, object$grid, object$R),
                           upper = .surv_inv(S, object$grid, object$L)),
    csd = {
      f <- object$fit
      times <- .resolve_times(times, f$data[[f$time]], .fit_status_vector(f))
      q <- vapply(object$rho, function(r) .surv_inv(S, object$grid, r, extrap = TRUE), numeric(nrow(S)))
      q <- sweep(matrix(q, nrow(S)), 2L, object$eta)
      as_survmat(t(apply(q, 1L, .csd_curve, rho = object$rho, times = times)), times = times)
    })
}

#' @export
print.survalis_conformal <- function(x, ...) {
  lab <- c(csd = "conformalized survival distribution (Qi et al. 2024)",
           cdr = "lower predictive bound under Type I censoring (Candes et al. 2023)",
           bootstrap = "bootstrap two-sided predictive interval (Qin et al. 2025)")
  cat("<survalis_conformal>", lab[[x$method]], "\n")
  cat(sprintf("  model = %s, n = %d", x$fit$model_id, x$n))
  if (x$method != "csd") cat(sprintf(", coverage target = %g%%", 100 * (1 - x$alpha)))
  if (x$method == "cdr") cat(sprintf(", c0 = %g", x$c0))
  cat("\n")
  invisible(x)
}

# ---- shared helpers --------------------------------------------------------------------------

.split_idx <- function(n, prop) {
  tr <- sort(sample.int(n, max(2L, round(prop * n))))
  list(tr = tr, ca = setdiff(seq_len(n), tr))
}

# S(t_i) for row i, linear between grid points from S(0) = 1, held beyond the grid
.surv_at <- function(S, grid, tt) {
  g <- c(0, grid); S <- cbind(1, S); tt <- rep_len(tt, nrow(S))
  vapply(seq_len(nrow(S)), function(i) stats::approx(g, S[i, ], tt[i], rule = 2, ties = min)$y, 0)
}

# inf{t : S(t) <= lev} on the same piecewise-linear curve. Past the grid: Inf, or with `extrap`
# the line from (0, 1) through the last grid point
.surv_inv <- function(S, grid, lev, extrap = FALSE) {
  g <- c(0, grid); S <- cbind(1, S); lev <- rep_len(lev, nrow(S)); m <- length(g)
  vapply(seq_len(nrow(S)), function(i) {
    s <- S[i, ]; l <- lev[i]
    if (l >= 1) return(0)
    k <- which(s <= l)[1L]
    if (is.na(k)) return(if (extrap && s[m] < 1) g[m] * (1 - l) / (1 - s[m]) else Inf)
    g[k - 1L] + (g[k] - g[k - 1L]) * (s[k - 1L] - l) / (s[k - 1L] - s[k])
  }, 0)
}

# ---- csd: Qi, Yu and Greiner (2024) ------------------------------------------------------------

.conformal_csd <- function(formula, data, model, spec, y, d, grid, prop, levels) {
  s <- .split_idx(nrow(data), prop)
  f <- fit(formula, data[s$tr, , drop = FALSE], model, spec)
  rho <- sort(levels, decreasing = TRUE)
  S <- as.matrix(predict(f, data[s$ca, , drop = FALSE], times = grid))
  q <- matrix(vapply(rho, function(r) .surv_inv(S, grid, r, extrap = TRUE), numeric(nrow(S))), nrow(S))
  yc <- y[s$ca]; dc <- d[s$ca]; n <- length(yc)
  km <- survival::survfit(survival::Surv(yc, dc) ~ 1)
  Sleft <- stats::stepfun(km$time, c(1, km$surv), right = TRUE)
  Sc <- stats::stepfun(km$time, c(1, km$surv))(yc)
  # P(T_j >= u): the event time itself, or a draw from S_KM(t | t > c_j) for a censored subject
  pge <- function(u) {
    r <- ifelse(Sc > 0, pmin(1, Sleft(u) / Sc), 0)
    ifelse(dc == 1, yc >= u, ifelse(u <= yc, 1, r))
  }
  eta <- vapply(seq_along(rho), function(k) {
    tgt <- min(1, ceiling(rho[k] * (n + 1)) / n)
    Fe <- function(e) mean(pge(q[, k] - e))
    lo <- min(q[, k]) - max(yc) - 1; hi <- max(q[is.finite(q[, k]), k], 0)
    if (Fe(lo) >= tgt) return(-Inf)
    if (Fe(hi) < tgt) return(Inf)
    for (i in 1:60) { mid <- (lo + hi) / 2; if (Fe(mid) >= tgt) hi <- mid else lo <- mid }
    hi
  }, 0)
  list(fit = f, rho = rho, eta = eta)
}

# Curve through the shifted percentile times, rearranged to be monotone, from S(0) = 1; past the
# last point the line from (0, 1) continues, or the curve is held if some level is never reached
.csd_curve <- function(q, rho, times) {
  q <- sort(pmax(q, 0)); fin <- is.finite(q); qf <- q[fin]; rf <- rho[fin]; K <- length(qf)
  if (!K) return(rep(1, length(times)))
  s <- stats::approx(c(0, qf), c(1, rf), pmin(times, qf[K]), ties = min)$y
  if (all(fin) && qf[K] > 0) {
    out <- times > qf[K]
    s[out] <- pmax(0, 1 - (1 - rf[K]) * times[out] / qf[K])
  }
  s
}

# ---- cdr: Candes, Lei and Ren (2023) ----------------------------------------------------------

.conformal_cdr <- function(formula, data, model, spec, y, C, grid, prop, alpha, c0, cens) {
  s <- .split_idx(nrow(data), prop)
  tr <- data[s$tr, , drop = FALSE]; ca <- data[s$ca, , drop = FALSE]
  if (is.null(c0)) c0 <- .cdr_tune(formula, tr, model, spec, y[s$tr], C[s$tr], grid, alpha, cens)
  f <- fit(formula, tr, model, spec)
  Sca <- as.matrix(predict(f, ca, times = grid))
  c(list(fit = f), .cdr_calib(formula, tr, C[s$tr], ca, Sca, y[s$ca], C[s$ca], grid, alpha, c0, cens))
}

.cdr_calib <- function(formula, tr, Ctr, ca, Sca, yca, Cca, grid, alpha, c0, cens) {
  wm <- if (cens == "covariates") .cens_glm(formula, tr, Ctr >= c0)
  keep <- Cca >= c0
  # step CDF on the grid: F(y) = 1 - S(g_k) for g_k <= y < g_k+1, and 0 before the grid
  k <- findInterval(pmin(yca[keep], c0), grid)
  Fy <- ifelse(k == 0, 0, 1 - Sca[keep, , drop = FALSE][cbind(seq_along(k), pmax(k, 1L))])
  V <- alpha - Fy
  W <- if (is.null(wm)) rep(1, sum(keep)) else
    1 / stats::predict(wm, ca[keep, , drop = FALSE], type = "response")
  o <- order(V)
  list(c0 = c0, wmod = wm, V = V[o], cw = cumsum(W[o]))
}

# L(x) = inf{y : F(y | x) >= alpha - eta(x)} ^ c0, eta(x) the weighted (1 - alpha) quantile of the
# scores with the test point's mass at +Inf
.cdr_lpb <- function(obj, S, newdata) {
  w <- if (is.null(obj$wmod)) rep(1, nrow(S)) else
    1 / stats::predict(obj$wmod, newdata, type = "response")
  thr <- (1 - obj$alpha) * (obj$cw[length(obj$cw)] + w)
  k <- vapply(thr, function(t) which(obj$cw >= t)[1L], 1L)
  a <- obj$alpha - ifelse(is.na(k), Inf, obj$V[k])
  L <- vapply(seq_len(nrow(S)), function(i) {
    if (a[i] <= 0) return(0)
    j <- which(1 - S[i, ] >= a[i])[1L]
    if (is.na(j)) Inf else obj$grid[j]
  }, 0)
  pmin(L, obj$c0)
}

# c0 maximizing the mean lower bound on a 25% holdout of the training set (Candes et al., 3.4)
.cdr_tune <- function(formula, tr, model, spec, y, C, grid, alpha, cens) {
  n <- nrow(tr); idx <- sample.int(n); nh <- round(n / 4); na <- floor((n - nh) / 2)
  h <- idx[seq_len(nh)]; a <- idx[nh + seq_len(na)]; b <- idx[-seq_len(nh + na)]
  f <- fit(formula, tr[a, , drop = FALSE], model, spec)
  Sb <- as.matrix(predict(f, tr[b, , drop = FALSE], times = grid))
  Sh <- as.matrix(predict(f, tr[h, , drop = FALSE], times = grid))
  cand <- unique(stats::quantile(C, seq(0.1, 0.9, 0.1), names = FALSE))
  score <- vapply(cand, function(c0) {
    cal <- .cdr_calib(formula, tr[a, , drop = FALSE], C[a], tr[b, , drop = FALSE], Sb, y[b], C[b],
                      grid, alpha, c0, cens)
    mean(.cdr_lpb(c(cal, list(alpha = alpha, grid = grid)), Sh, tr[h, , drop = FALSE]))
  }, 0)
  cand[which.max(score)]
}

# logistic model of 1{C >= c0} on the model covariates; NULL (weights 1) when it is always 1
.cens_glm <- function(formula, data, z) {
  if (all(z)) return(NULL)
  rhs <- stats::formula(stats::delete.response(stats::terms(formula, data = data)))
  stats::glm(stats::update(rhs, .z ~ .), stats::binomial(), cbind(data, .z = as.numeric(z)))
}

# ---- bootstrap: Qin, Piao, Ning and Shen (2025) ----------------------------------------------

.conformal_boot <- function(formula, data, model, spec, y, d, grid, alpha, cens) {
  f <- fit(formula, data, model, spec)
  fb <- fit(formula, data[sample.int(nrow(data), replace = TRUE), , drop = FALSE], model, spec)
  ev <- d == 1
  U <- .surv_at(as.matrix(predict(fb, data[ev, , drop = FALSE], times = grid)), grid, y[ev])
  w <- 1 / .cens_surv(formula, data, y, d, cens)[ev]
  list(fit = f, L = .wquantile(U, w, alpha / 2), R = .wquantile(U, w, 1 - alpha / 2))
}

.wquantile <- function(x, w, p) {
  o <- order(x)
  x[o][which(cumsum(w[o]) >= p * sum(w))[1L]]
}

# censoring survival G(Y_i- | X_i): Kaplan-Meier, or a Cox model on the model covariates
.cens_surv <- function(formula, data, y, d, cens) {
  if (cens == "marginal") {
    km <- survival::survfit(survival::Surv(y, 1 - d) ~ 1)
    return(stats::stepfun(km$time, c(1, km$surv), right = TRUE)(y))
  }
  rhs <- stats::formula(stats::delete.response(stats::terms(formula, data = data)))
  cf <- survival::coxph(stats::update(rhs, survival::Surv(.y, .c) ~ .),
                        data = cbind(data, .y = y, .c = 1 - d), model = TRUE)
  H <- survival::basehaz(cf, centered = FALSE)
  Hleft <- stats::stepfun(H$time, c(0, H$hazard), right = TRUE)
  exp(-Hleft(y) * exp(stats::predict(cf, type = "lp", reference = "zero")))
}
