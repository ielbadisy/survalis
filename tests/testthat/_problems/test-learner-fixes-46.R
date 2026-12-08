# Extracted from test-learner-fixes.R:46

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "survalis", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
lung_complete <- function() {
  d <- survival::lung
  d$status <- as.integer(d$status == 2)
  d <- d[, c("time", "status", "age", "sex", "ph.ecog", "ph.karno", "pat.karno", "meal.cal", "wt.loss")]
  stats::na.omit(d)
}
lung_form <- survival::Surv(time, status) ~ age + sex + ph.ecog + ph.karno + pat.karno + meal.cal + wt.loss
vet_form <- survival::Surv(time, status) ~ karno + age + celltype

# test -------------------------------------------------------------------------
skip_on_cran()
d <- survival::veteran
tr <- d[1:90, ]
te <- d[91:130, ]
t1 <- stats::median(d$time)
for (id in c("flexsurvreg", "bnnsurv", "cforest")) {
    pkg <- c(flexsurvreg = "flexsurv", bnnsurv = "survival", cforest = "partykit")[[id]]
    skip_if_not_installed(pkg)
    fit_fun <- get(paste0("fit_", id))
    pred_fun <- get(paste0("predict_", id))
    mod <- fit_fun(vet_form, tr)
    p1 <- as.matrix(pred_fun(mod, newdata = te, times = t1))
    expect_equal(dim(p1), c(nrow(te), 1L), info = id)
    expect_false(anyNA(p1), info = id)
    # the single-time column equals the corresponding column of a multi-time prediction
    pm <- as.matrix(pred_fun(mod, newdata = te, times = c(t1 / 2, t1, 2 * t1)))
    expect_equal(unname(p1[, 1]), unname(pm[, 2]), tolerance = 1e-6, info = id)
  }
