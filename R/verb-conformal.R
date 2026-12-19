#' Conformal prediction for survival times
#'
#' Wraps any survalis learner in a conformal calibration step, giving predictions with a
#' distribution-free coverage guarantee: the guarantee holds whether or not the learner is
#' correctly specified. Four methods are available: three give predictive bounds or curves, and
#' `"venn"` gives a calibrated probability \eqn{S(\tau \mid x)}.
#'
#' \describe{
#'   \item{`"csd"`}{Conformalized survival distributions (Qi, Yu and Greiner, 2024). The data are
#'     split into a training and a conformal set. The learner is fitted on the training set and its
#'     predicted survival curves are cut at the survival levels `levels` (the percentile times
#'     \eqn{\hat q(\rho \mid x) = \hat S^{-1}(\rho \mid x)}). On the conformal set the scores are
#'     \eqn{s_j(\rho) = \hat q(\rho \mid x_j) - t_j}. A censored subject's time is drawn from the
#'     Kaplan-Meier "best guess" \eqn{S_{KM}(t \mid t > c_j)}. The percentile times are then shifted
#'     to \eqn{\hat q(\rho \mid x) - \mathrm{Quantile}[\rho; s(\rho)]} and the curve is rebuilt from
#'     the shifted points, starting at \eqn{S(0) = 1}. A shifted time at or below 0 is dropped
#'     rather than set to 0, so the curve puts no mass at time 0; this departs from the paper only
#'     at the top levels of short predicted survival. The result is a calibrated survival curve for each new subject. The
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
#'     fall to \eqn{l} within the observed follow-up. The method was built for Cox-type working
#'     models (`"coxph"`, parametric learners), where its coverage is close to nominal. With a
#'     flexible learner (forest, boosting, neural network) the scores are computed on rows the
#'     bootstrap fit has seen, and the intervals can undercover; for such learners use `"csd"`, or
#'     `"cdr"` when censoring times are known for every subject.}
#'   \item{`"venn"`}{Censoring-aware inductive Venn-Abers calibration (Vovk and Petej, 2014) of the
#'     survival probability at the horizon `tau`. The learner is fitted on the training set and its
#'     score is \eqn{s(x) = \hat S(\tau \mid x)}; the label is \eqn{Z = 1\{T > \tau\}}. For a new
#'     subject, \eqn{(s(x), y)} is added to the calibration scores for \eqn{y = 0} and \eqn{y = 1}
#'     (after any equal score), a weighted increasing isotonic regression of \eqn{Z} on \eqn{s} is
#'     fitted, and its value at the added point gives \eqn{p_0} and \eqn{p_1}. The merged
#'     probability is \eqn{p = p_1 / (1 - p_0 + p_1)}, which lies in \eqn{[p_0, p_1]}. With `ctime`
#'     (Type I censoring, as in `"cdr"`) the calibration set is the units with \eqn{C \ge \tau}, where
#'     \eqn{Z} is always observed, as in the covariate-shift view of Candes, Lei and Ren (2023). With
#'     `cens = "marginal"` the weights are 1, and when censoring is independent of \eqn{(T, X)} the
#'     pair \eqn{(p_0, p_1)} is exactly calibrated in finite samples (Vovk and Petej, 2014, Theorem
#'     1, applied to the \eqn{C \ge \tau} subsample). With `cens = "covariates"` each unit, and the
#'     new subject, is weighted by \eqn{1 / P(C \ge \tau \mid X)}, a logistic regression on the
#'     model covariates fitted on the calibration set. Without `ctime` (general right censoring) the
#'     calibration set is the units whose \eqn{Z} is observed (an event at or before \eqn{\tau}, or a
#'     follow-up past \eqn{\tau}), weighted by \eqn{1 / \hat G(\min(Y, \tau)- \mid X)}, and the new
#'     subject by \eqn{1 / \hat G(\tau \mid x)}; \eqn{\hat G} is a Kaplan-Meier estimate
#'     (`cens = "marginal"`) or a Cox model on the model covariates (`cens = "covariates"`), fitted on
#'     the training set. This variant is calibrated only asymptotically. Scores are clipped to
#'     \eqn{[10^{-4}, 1 - 10^{-4}]}. `alpha` is not used.}
#' }
#'
#' @param formula A survival formula, `Surv(time, status) ~ predictors`.
#' @param data A data frame. Rows with a missing value in a model variable (or in `ctime`) are
#'   dropped with a warning.
#' @param model A learner id (`listlearners()$learner`) or a custom learner (see [fit()]).
#' @param method One of `"csd"` (default), `"cdr"`, `"bootstrap"`, `"venn"`.
#' @param alpha Miscoverage level for `"cdr"` and `"bootstrap"` (default `0.1`).
#' @param spec Engine arguments for the learner (named list).
#' @param times Grid on which the learner's survival curves are computed and inverted. The default
#'   is up to 200 quantiles of the observed times, from the smallest to the largest.
#' @param prop Fraction of rows used to fit the learner in the split methods `"csd"`, `"cdr"` and
#'   `"venn"`;
#'   the rest is the calibration set (default `0.5`).
#' @param ctime For `"cdr"` (required) and `"venn"` (optional): name of the column of censoring
#'   times, known for every row.
#' @param c0 For `"cdr"`: the threshold \eqn{c_0}. `NULL` (default) chooses it on the training set.
#' @param cens How the censoring distribution depends on covariates, for `"cdr"`, `"bootstrap"` and
#'   `"venn"`:
#'   `"marginal"` (default) or `"covariates"`.
#' @param levels For `"csd"`: survival levels \eqn{\rho} at which the curves are calibrated
#'   (default `seq(0.05, 0.95, 0.05)`).
#' @param seed Optional RNG seed for the split and the bootstrap resample.
#' @param tau For `"venn"` (required): the horizon \eqn{\tau} of the calibrated probability
#'   \eqn{S(\tau \mid x)}.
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
#' Vovk, V. and Petej, I. (2014). Venn-Abers predictors. *Proceedings of the 30th Conference on
#' Uncertainty in Artificial Intelligence (UAI 2014)*, 829-838. \doi{10.48550/arXiv.1211.0025}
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
#' va <- conformal(Surv(time, status) ~ age + karno, tr, "fastgbm", method = "venn", tau = 90,
#'                 seed = 1)
#' head(predict(va, te))
#' @export
conformal <- function(formula, data, model, method = c("csd", "cdr", "bootstrap", "venn"),
                      alpha = 0.1, spec = list(), times = NULL, prop = 0.5, ctime = NULL, c0 = NULL,
                      cens = c("marginal", "covariates"), levels = seq(0.05, 0.95, 0.05),
                      seed = NULL, tau = NULL) {
  method <- match.arg(method); cens <- match.arg(cens)
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("`alpha` must be in (0, 1).", call. = FALSE)
  if (method == "cdr" && (is.null(ctime) || !ctime %in% names(data))) {
    stop("method = \"cdr\" needs `ctime`: the column of censoring times known for every row ",
         "(Type I censoring).", call. = FALSE)
  }
  if (method == "venn" && (is.null(tau) || !is.finite(tau) || tau <= 0)) {
    stop("method = \"venn\" needs `tau`: the horizon of S(tau | x), a positive number.", call. = FALSE)
  }
  if (!is.null(ctime) && !ctime %in% names(data)) stop("`ctime` is not a column of `data`.", call. = FALSE)
  data <- .complete_cases_df(data, c(all.vars(formula), ctime), warn = TRUE)
  if (!is.null(seed)) set.seed(as.integer(seed))
  parsed <- .parse_surv_formula(formula, data)
  y <- data[[parsed$time_col]]; d <- .recode_status_vec(parsed, data)
  grid <- if (is.null(times)) default_times(y, NULL, n = 200L, range = c(0, 1)) else .resolve_times(times, y)
  out <- switch(method,
    csd = .conformal_csd(formula, data, model, spec, y, d, grid, prop, levels),
    cdr = .conformal_cdr(formula, data, model, spec, y, data[[ctime]], grid, prop, alpha, c0, cens),
    bootstrap = .conformal_boot(formula, data, model, spec, y, d, grid, alpha, cens),
    venn = .conformal_venn(formula, data, model, spec, y, d, if (!is.null(ctime)) data[[ctime]], prop,
                           tau, cens))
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
#'   with column `lower`. For `"bootstrap"`, a data frame with columns `lower` and `upper`. For
#'   `"venn"`, a data frame with the Venn-Abers pair `p0`, `p1` and the merged probability `p` of
#'   \eqn{T > \tau}, one row per subject.
#' @method predict survalis_conformal
#' @export
predict.survalis_conformal <- function(object, newdata, times = NULL, ...) {
  if (object$method == "venn") return(.venn_predict(object, newdata))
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
           bootstrap = "bootstrap two-sided predictive interval (Qin et al. 2025)",
           venn = "Venn-Abers calibration of S(tau | x) (Vovk and Petej 2014)")
  cat("<survalis_conformal>", lab[[x$method]], "\n")
  cat(sprintf("  model = %s, n = %d", x$fit$model_id, x$n))
  if (x$method == "venn") cat(sprintf(", tau = %g, calibration n = %d", x$tau, length(x$z)))
  if (!x$method %in% c("csd", "venn")) cat(sprintf(", coverage target = %g%%", 100 * (1 - x$alpha)))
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

# Curve through the shifted percentile times, rearranged to be monotone, from S(0) = 1. Points
# shifted to t <= 0 are dropped so the curve starts at 1 (no mass at time 0); past the last point
# the line from (0, 1) continues, or the curve is held if some level is never reached
.csd_curve <- function(q, rho, times) {
  q <- sort(q); fin <- is.finite(q); ok <- fin & q > 0; qf <- q[ok]; rf <- rho[ok]; K <- length(qf)
  if (!K) return(rep(if (any(fin)) min(rho[fin]) else 1, length(times)))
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
.cens_surv <- function(formula, data, y, d, cens) .cens_eval(.cens_fit(formula, data, y, d, cens), data, y)

.cens_fit <- function(formula, data, y, d, cens) {
  if (cens == "marginal") return(survival::survfit(survival::Surv(y, 1 - d) ~ 1))
  rhs <- stats::formula(stats::delete.response(stats::terms(formula, data = data)))
  cf <- survival::coxph(stats::update(rhs, survival::Surv(.y, .c) ~ .),
                        data = cbind(data, .y = y, .c = 1 - d), model = TRUE)
  list(cox = cf, H = survival::basehaz(cf, centered = FALSE))
}

# G(t- | x), or G(t | x) with left = FALSE, from a .cens_fit() model
.cens_eval <- function(cm, nd, t, left = TRUE) {
  if (inherits(cm, "survfit")) return(stats::stepfun(cm$time, c(1, cm$surv), right = left)(t))
  H <- stats::stepfun(cm$H$time, c(0, cm$H$hazard), right = left)(t)
  exp(-H * exp(stats::predict(cm$cox, nd, type = "lp", reference = "zero")))
}

# ---- venn: censoring-aware inductive Venn-Abers (Vovk and Petej 2014) ------------------------

.conformal_venn <- function(formula, data, model, spec, y, d, C, prop, tau, cens) {
  s <- .split_idx(nrow(data), prop)
  tr <- data[s$tr, , drop = FALSE]; ca <- data[s$ca, , drop = FALSE]
  f <- fit(formula, tr, model, spec)
  yc <- y[s$ca]; dc <- d[s$ca]; wm <- cm <- NULL
  if (!is.null(C)) {
    keep <- C[s$ca] >= tau
    if (cens == "covariates") wm <- .cens_glm(formula, ca, keep)
    w <- if (is.null(wm)) rep(1, sum(keep)) else
      1 / stats::predict(wm, ca[keep, , drop = FALSE], type = "response")
  } else {
    # Z observed: an event by tau, or follow-up reaching tau (censored at tau means T > tau)
    keep <- dc == 1 | yc >= tau
    cm <- .cens_fit(formula, tr, y[s$tr], d[s$tr], cens)
    w <- 1 / .cens_eval(cm, ca[keep, , drop = FALSE], pmin(yc[keep], tau))
  }
  z <- as.numeric(yc > tau | (yc == tau & dc == 0))[keep]
  list(fit = f, tau = tau, s = .venn_score(f, ca[keep, , drop = FALSE], tau), z = z, w = w,
       wmod = wm, cmod = cm)
}

.venn_score <- function(f, nd, tau) {
  pmin(pmax(as.numeric(as.matrix(predict(f, nd, times = tau))), 1e-4), 1 - 1e-4)
}

.venn_predict <- function(o, newdata) {
  n <- nrow(newdata)
  wt <- if (!is.null(o$wmod)) 1 / stats::predict(o$wmod, newdata, type = "response") else
    if (!is.null(o$cmod)) 1 / .cens_eval(o$cmod, newdata, rep(o$tau, n), left = FALSE) else rep(1, n)
  P <- .ivap(o$s, o$z, o$w, .venn_score(o$fit, newdata, o$tau), wt)
  data.frame(p0 = P[, 1], p1 = P[, 2], p = P[, 2] / (1 - P[, 1] + P[, 2]))
}

# For each test score st (weight wt) and y = 0, 1: the weighted increasing isotonic fit of z on s with
# (st, y) added, read at the added point. Tied scores are pooled first, and a test score equal to a
# calibration score joins it: the fit then depends on the set of points only, not on their order, as
# the Venn-Abers validity argument needs. The PAVA blocks of every prefix and
# suffix of the sorted calibration set are built once; the isotonic fit restricted to either side is
# a coarsening of that side's own fit, so the added point only pools whole blocks to its left
# (last block of the prefix) or right (first block of the suffix) until no pair is violated
.ivap <- function(s, z, w, st, wt) {
  q <- sort(unique(s)); g <- match(s, q); n <- length(q); k <- findInterval(st, q)
  tie <- k > 0L & q[pmax(k, 1L)] == st
  cz <- c(0, cumsum(rowsum(z * w, g, reorder = TRUE)[, 1L])); cw <- c(0, cumsum(rowsum(w, g)[, 1L]))
  bm <- function(i, j) (cz[j + 1L] - cz[i]) / (cw[j + 1L] - cw[i])
  ls <- re <- seq_len(n)  # start of the last block of z[1..i], end of the first block of z[i..n]
  for (i in seq_len(n)) {
    a <- i; while (a > 1L && bm(ls[a - 1L], a - 1L) > bm(a, i)) a <- ls[a - 1L]; ls[i] <- a
  }
  for (i in rev(seq_len(n))) {
    e <- i; while (e < n && bm(i, e) > bm(e + 1L, re[e + 1L])) e <- re[e + 1L]; re[i] <- e
  }
  at <- function(k, tie, y, wt) {
    a <- k + 1L - tie; b <- k; S <- y * wt + cz[b + 1L] - cz[a]; W <- wt + cw[b + 1L] - cw[a]
    repeat {
      l <- ls[pmax(a - 1L, 1L)]; r <- re[pmin(b + 1L, n)]
      ml <- a > 1L & bm(l, a - 1L) > S / W
      mr <- !ml & b < n & bm(b + 1L, r) < S / W
      if (!any(ml | mr)) return(S / W)
      i <- which(ml); S[i] <- S[i] + cz[a[i]] - cz[l[i]]; W[i] <- W[i] + cw[a[i]] - cw[l[i]]; a[i] <- l[i]
      j <- which(mr); S[j] <- S[j] + cz[r[j] + 1L] - cz[b[j] + 1L]
      W[j] <- W[j] + cw[r[j] + 1L] - cw[b[j] + 1L]; b[j] <- r[j]
    }
  }
  # unweighted test point: the fit depends only on the slot, so each slot is computed once
  one <- all(wt == wt[1L]); id <- 2L * k + tie; u <- if (one) which(!duplicated(id)) else seq_along(k)
  fy <- function(y) { v <- at(k[u], tie[u], y, wt[u]); if (one) v[match(id, id[u])] else v }
  unname(pmin(pmax(cbind(fy(0), fy(1)), 0), 1))  # cumulative sums can overshoot by ~1e-14
}

#' Plot a conformal survival model
#'
#' * `"csd"`, `type = "curves"`: the learner's survival curves (dashed) and their conformal
#'   recalibration (solid) for a few subjects of `newdata`.
#' * `"csd"`, `type = "calibration"`: a probability-probability plot of D-calibration on `newdata`,
#'   which must hold the outcome. The fraction of subjects with \eqn{S(T \mid x) \le \rho} is plotted
#'   against \eqn{\rho}, for the learner and for its recalibration; a censored subject with
#'   \eqn{S(c \mid x) = s} is spread uniformly over \eqn{[0, s]} (Haider et al., 2020).
#' * `"bootstrap"` and `"cdr"`: one interval (or lower bound) per subject, ordered by the learner's
#'   predicted restricted mean survival time. An infinite upper bound is drawn as an arrow. When
#'   `newdata` holds the outcome, observed times are added (events and censored times marked apart)
#'   and the subtitle gives the empirical coverage, weighted by the inverse probability of
#'   censoring so that censored subjects are accounted for.
#'
#' @param x A `survalis_conformal` from [conformal()].
#' @param newdata A data frame of subjects to plot, with the outcome columns for the coverage and
#'   calibration displays.
#' @param type For `"csd"`: `"curves"` (default) or `"calibration"`.
#' @param ids Rows of `newdata` to show: for `"csd"` curves the first 4 by default, for intervals
#'   up to 100 evenly spaced over the ordering.
#' @param times For `"csd"` curves: the time grid (default the learner's grid).
#' @param title Plot title; `NULL` omits it.
#' @param ... Unused.
#' @return A \pkg{ggplot2} object.
#' @references Haider, H., Hoehn, B., Davis, S. and Greiner, R. (2020). Effective ways to build and
#'   evaluate individual survival distributions. *Journal of Machine Learning Research*, 21(85), 1-63.
#' @examples
#' tr <- veteran[1:100, ]; te <- veteran[101:137, ]
#' cs <- conformal(Surv(time, status) ~ age + karno, tr, "fastgbm", method = "csd", seed = 1)
#' plot(cs, te)
#' plot(cs, te, type = "calibration")
#' bt <- conformal(Surv(time, status) ~ age + karno, tr, "densemlp", method = "bootstrap",
#'                 alpha = 0.2, seed = 1)
#' plot(bt, te)
#' @method plot survalis_conformal
#' @export
plot.survalis_conformal <- function(x, newdata, type = c("curves", "calibration"), ids = NULL,
                                    times = NULL, title, ...) {
  type <- match.arg(type)
  if (x$method == "venn") stop("plot() is not available for method = \"venn\"; use predict().", call. = FALSE)
  f <- x$fit
  obs <- all(c(f$time, f$status) %in% names(newdata))
  if (obs) {
    y <- newdata[[f$time]]; d <- .recode_status_vec(attr(f, "surv_parsed"), newdata)
  }
  if (x$method == "csd") {
    tt <- if (is.null(times)) x$grid else .resolve_times(times, f$data[[f$time]])
    if (type == "calibration") {
      if (!obs) stop("type = \"calibration\" needs the outcome columns in `newdata`.", call. = FALSE)
      p <- .conformal_pp(x, newdata, y, d, tt)
      tl <- "Conformal calibration (D-calibration P-P plot)"
    } else {
      ids <- if (is.null(ids)) seq_len(min(4L, nrow(newdata))) else ids
      nd <- newdata[ids, , drop = FALSE]
      S <- function(m, lab) data.frame(id = factor(rep(ids, each = length(tt))), time = rep(tt, length(ids)),
                                       surv = as.vector(t(as.matrix(m))), curve = lab)
      df <- rbind(S(predict(f, nd, times = tt), f$model_id),
                  S(predict(x, nd, times = tt), "conformal"))
      df$curve <- factor(df$curve, c("conformal", f$model_id))
      p <- ggplot2::ggplot(df, ggplot2::aes(time, surv, colour = id, linetype = curve)) +
        ggplot2::geom_line(linewidth = 0.9) + scale_color_survalis() + ggplot2::ylim(0, 1) +
        ggplot2::labs(x = "Time", y = "Survival probability", colour = "Subject", linetype = NULL)
      tl <- "Conformal survival curves"
    }
  } else {
    p <- .conformal_bands(x, newdata, ids, obs, if (obs) y, if (obs) d)
    tl <- if (x$method == "cdr") sprintf("Conformal %g%% lower bound", 100 * (1 - x$alpha)) else
      sprintf("Conformal %g%% predictive intervals", 100 * (1 - x$alpha))
  }
  if (missing(title)) title <- tl
  p <- p + theme_survalis()
  if (!is.null(title)) p <- p + ggplot2::labs(title = title)
  p
}

# observed P(S(T) <= rho), a censored subject spread uniformly over [0, S(c)]
.conformal_pp <- function(x, newdata, y, d, tt) {
  r <- seq(0, 1, 0.01)
  pp <- function(m, lab) {
    s <- .surv_at(as.matrix(m), tt, y)
    data.frame(rho = r, obs = vapply(r, function(v)
      mean(ifelse(d == 1, s <= v, ifelse(s > 0, pmin(v / s, 1), 1))), 0), curve = lab)
  }
  df <- rbind(pp(predict(x$fit, newdata, times = tt), x$fit$model_id),
              pp(predict(x, newdata, times = tt), "conformal"))
  ggplot2::ggplot(df, ggplot2::aes(rho, obs, colour = curve)) +
    ggplot2::geom_abline(linetype = "dashed", colour = "gray50") +
    ggplot2::geom_line(linewidth = 0.9) + scale_color_survalis() + ggplot2::coord_equal() +
    ggplot2::labs(x = "Predicted survival level", y = "Observed proportion S(T) <= level", colour = NULL)
}

.conformal_bands <- function(x, newdata, ids, obs, y, d) {
  b <- predict(x, newdata)
  if (is.null(b$upper)) b$upper <- Inf
  o <- order(predict(x$fit, newdata, times = x$grid, type = "rmst"))
  ids <- if (is.null(ids)) o[unique(round(seq(1, length(o), length.out = min(100L, length(o)))))] else
    o[o %in% ids]
  df <- data.frame(rank = seq_along(ids), lower = b$lower[ids], upper = b$upper[ids])
  top <- max(c(df$lower, df$upper[is.finite(df$upper)], if (obs) y[ids]), na.rm = TRUE) * 1.05
  df$up <- pmin(df$upper, top)
  p <- ggplot2::ggplot(df, ggplot2::aes(rank)) +
    ggplot2::labs(x = "Subjects, ordered by predicted RMST", y = "Time", colour = NULL, shape = NULL)
  p <- if (x$method == "cdr") {
    p + ggplot2::geom_step(ggplot2::aes(y = lower), colour = "gray40", linewidth = 0.8) +
      ggplot2::geom_hline(yintercept = x$c0, linetype = "dashed", colour = "gray60")
  } else {
    p + ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = up), data = df[is.finite(df$upper), ],
                                colour = "gray60", linewidth = 0.7) +
      ggplot2::geom_segment(ggplot2::aes(xend = rank, y = lower, yend = up),
                            data = df[!is.finite(df$upper), ], colour = "gray60", linewidth = 0.7,
                            arrow = ggplot2::arrow(length = ggplot2::unit(0.08, "inches")))
  }
  if (obs) {
    df$y <- y[ids]; df$ev <- factor(ifelse(d[ids] == 1, "event", "censored"), c("event", "censored"))
    # IPCW coverage: events weighted by 1 / G(T-), G the Kaplan-Meier of the censoring times
    w <- ifelse(d == 1, 1 / .cens_surv(NULL, newdata, y, d, "marginal"), 0)
    cov <- sum(w * (y >= b$lower & y <= b$upper)) / sum(w)
    p <- p + ggplot2::geom_point(ggplot2::aes(y = y, shape = ev), data = df, size = 1.6) +
      ggplot2::scale_shape_manual(values = c(event = 16, censored = 1)) +
      ggplot2::labs(subtitle = sprintf("Coverage %.1f%% (IPCW, target %g%%)", 100 * cov, 100 * (1 - x$alpha)))
  }
  p
}
