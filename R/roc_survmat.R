#' Time-Dependent ROC Curve from a Survival-Probability Matrix
#'
#' Computes the full cumulative/dynamic time-dependent ROC curve (sensitivity
#' vs. specificity across risk-score thresholds) at a fixed horizon
#' \code{t_star}, using the same inverse-probability-of-censoring weighted
#' (IPCW) case/control definition as \code{auc_survmat} (Uno et al.
#' 2007; Heagerty and Zheng 2005). Its trapezoidal AUC closely tracks
#' \code{auc_survmat}'s pairwise-concordance AUC (small numerical
#' differences arise from tie handling between the step-function ROC curve
#' and the exact pairwise comparison).
#'
#' @param object A \code{Surv} object of length \eqn{n}.
#' @param predicted An \code{n x k} matrix or data frame of survival
#'   probabilities with columns named \code{"t=<time>"}.
#' @param t_star Numeric time at which to evaluate the ROC curve.
#'
#' @details
#' As in \code{auc_survmat}, cases are subjects with an observed event
#' strictly before \code{t_star} (IPCW-weighted by \eqn{1/\hat G(\tilde T_i)}),
#' and controls are subjects known to survive beyond \code{t_star}. The risk
#' score is \eqn{1 - \hat S(t^\star \mid x)}. Sensitivity and specificity are
#' swept over every observed risk-score value \eqn{c}:
#' \deqn{
#'   \widehat{\mathrm{Se}}(c) = \frac{\sum_{i \in \text{cases}} w_i\, I(\text{risk}_i \ge c)}
#'   {\sum_{i \in \text{cases}} w_i}, \qquad
#'   \widehat{\mathrm{Sp}}(c) = \frac{\sum_{i \in \text{controls}} I(\text{risk}_i < c)}
#'   {|\text{controls}|}.
#' }
#'
#' @return An object of class \code{"roc_survmat"}: a list with \code{curve}
#'   (a data.frame with \code{threshold}, \code{sensitivity},
#'   \code{specificity}), \code{auc}, and \code{t_star}.
#'
#' @seealso `auc_survmat()`, `plot.roc_survmat()`
#'
#' @references
#' Uno H, Cai T, Tian L, Wei LJ (2007). Evaluating prediction rules for
#' t-year survivors with censored regression models. \doi{10.1198/016214507000000149}
#'
#' Heagerty PJ, Zheng Y (2005). Survival model predictive accuracy and ROC
#' curves. \doi{10.1111/j.0006-341X.2005.030814.x}
#'
#' @examples
#' y <- survival::Surv(time = veteran$time, event = veteran$status)
#' sp <- matrix(stats::plogis(scale(veteran$karno)), ncol = 1,
#'             dimnames = list(NULL, "t=100"))
#' r <- roc_survmat(y, predicted = sp, t_star = 100)
#' r$auc
#' head(r$curve)
#' @noRd
roc_survmat <- function(object, predicted, t_star) {
  if (!inherits(object, "Surv")) stop("object must be a survival object (from Surv())")

  time <- object[, 1]
  status <- object[, 2]

  t_name <- paste0("t=", t_star)
  if (!(t_name %in% colnames(predicted))) {
    stop("t_star = ", t_star, " not found in predicted survival matrix.")
  }
  surv_prob <- if (is.matrix(predicted)) predicted[, t_name] else predicted[[t_name]]
  risk_score <- 1 - surv_prob

  cases <- which(time <= t_star & status == 1)
  controls <- which(time > t_star)
  if (!length(cases) || !length(controls)) {
    stop("ROC curve is undefined because no comparable case/control pairs are available.")
  }

  km_fit <- survival::survfit(survival::Surv(time, 1 - status) ~ 1)
  # cases weighted by G(T_i-), as in auc_survmat() and timeROC
  idx <- findInterval(time[cases], km_fit$time, left.open = TRUE)
  G_case <- ifelse(idx > 0, km_fit$surv[pmax(idx, 1L)], 1)
  valid_cases <- which(is.finite(G_case) & G_case > 0)
  if (!length(valid_cases)) stop("ROC curve is undefined because censoring weights are not available.")

  cases <- cases[valid_cases]
  case_weights <- 1 / G_case[valid_cases]
  w_total <- sum(case_weights)

  risk_cases <- risk_score[cases]
  risk_controls <- risk_score[controls]
  n_controls <- length(controls)

  thresholds <- sort(unique(risk_score))

  curve <- basetable::rbindfill(lapply(thresholds, function(c_) {
    sens <- sum(case_weights[risk_cases >= c_]) / w_total
    spec <- sum(risk_controls < c_) / n_controls
    data.frame(threshold = c_, sensitivity = sens, specificity = spec)
  }), fill = TRUE)
  curve <- basetable::orderrows(curve, by = "threshold")
  rownames(curve) <- NULL

  # close the curve at (0, 0) and (1, 1) so the area covers the full range
  fpr <- c(0, 1 - curve$specificity, 1)
  tpr <- c(0, curve$sensitivity, 1)
  ord <- order(fpr, tpr)
  auc_val <- .trapz(fpr[ord], tpr[ord])

  out <- list(curve = curve, auc = auc_val, t_star = t_star)
  class(out) <- "roc_survmat"
  out
}

#' @param x A \code{roc_survmat} object.
#' @param title,subtitle,caption Plot title, subtitle and caption; \code{NULL}
#'   (default) draws none.
#' @param colors Curve colour (default black).
#' @param auc Logical; print the AUC in the panel (default \code{TRUE}).
#' @param ... Additional arguments (unused).
#' @rdname roc_survmat
#' @export
#' @noRd
plot.roc_survmat <- function(x, title = NULL, subtitle = NULL, caption = NULL, colors = "black",
                             auc = TRUE, ...) {
  p <- ggplot2::ggplot(x$curve, ggplot2::aes(x = 1 - specificity, y = sensitivity)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey70", linetype = "dashed") +
    ggplot2::geom_line(colour = colors[1], linewidth = 0.8) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "1 - Specificity", y = "Sensitivity", title = title, subtitle = subtitle,
                  caption = caption) +
    theme_survalis()
  if (isTRUE(auc)) p <- p + ggplot2::annotate("text", x = 0.98, y = 0.04, hjust = 1, size = 3.5,
                                               label = sprintf("AUC = %.3f at t = %s", x$auc, x$t_star))
  p
}

#' @param x A \code{roc_survmat} object.
#' @param ... Additional arguments passed to \code{plot.roc_survmat}.
#' @rdname roc_survmat
#' @noRd
plot_roc <- function(x, ...) {
  plot.roc_survmat(x, ...)
}

# Trapezoidal rule (area under the piecewise-linear curve through (x, y)).
.trapz <- function(x, y) sum(diff(x) * (y[-1L] + y[-length(y)])) / 2
