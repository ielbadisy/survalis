
test_that("fit_flexsurvreg() returns a proper mlsurv_model wrapper", {
  skip_on_cran()
  skip_if_not_installed("survival")

  df <- survival::veteran

  mod <- fit_flexsurvreg(
    survival::Surv(time, status) ~ age + celltype + karno,
    data = df,
    dist = "weibull"
  )

  expect_s3_class(mod, "mlsurv_model")
  expect_identical(mod$learner, "flexsurvreg")
  expect_identical(attr(mod, "engine"), "survalis")
  expect_true(!is.null(mod$model))
})

test_that("predict_flexsurvreg() returns bounded, monotone survival at requested times", {
  skip_on_cran()
  skip_if_not_installed("survival")

  df  <- survival::veteran
  mod <- fit_flexsurvreg(
    survival::Surv(time, status) ~ age + celltype + karno,
    data = df, dist = "weibull"
  )
  times <- c(150, 30, 300, 200)
  newx  <- df[1:6, ]

  pred <- predict_flexsurvreg(mod, newdata = newx, times = times)

  expect_s3_class(pred, "data.frame")
  expect_equal(nrow(pred), nrow(newx))
  expect_equal(ncol(pred), length(times))
  expect_setequal(colnames(pred), paste0("t=", as.character(times)))

  M <- as.matrix(pred)
  expect_true(is.numeric(M))
  expect_true(all(is.finite(M)))
  expect_gte(min(M), -1e-12)
  expect_lte(max(M), 1 + 1e-12)

  ord <- order(times)
  M_ord <- M[, paste0("t=", as.character(times[ord])), drop = FALSE]
  diffs <- t(apply(M_ord, 1, diff))
  expect_true(all(diffs <= 1e-8))
})

test_that("predict_flexsurvreg() errors when newdata lacks required predictors", {
  skip_on_cran()
  skip_if_not_installed("survival")

  df  <- survival::veteran
  mod <- fit_flexsurvreg(
    survival::Surv(time, status) ~ age + celltype + karno,
    data = df, dist = "weibull"
  )

  bad_new <- df[1:3, c("age", "karno")]  
  expect_error(
    predict_flexsurvreg(mod, newdata = bad_new, times = c(50, 100)),
    regexp = paste0(
      "object .* not found|undefined columns|subset.*select|",
      "do not match|variable lengths differ|newdata.*missing|terms|",
      'Value of covariate ".*" not supplied in "newdata"'
    )
  )  
})

test_that("tune_flexsurvreg() returns a tuned grid and refit_best yields a fitted model", {
  skip_on_cran()
  skip_if_not_installed("survival")

  Surv <- survival::Surv

  df <- survival::veteran
  set.seed(2025)

  grid <- c("weibull", "exponential")  

  res <- tune_flexsurvreg(
    formula = Surv(time, status) ~ age + celltype + karno,
    data = df,
    times = c(60, 180, 300),
    param_grid = grid,
    metrics = c("cindex", "ibs"),
    folds = 2,
    seed = 2025,
    refit_best = FALSE
  )

  expect_s3_class(res, "tuned_surv")
  expect_true("dist" %in% names(res))
  expect_true(all(c("cindex", "ibs") %in% names(res)))
  expect_true(nrow(res) >= 1)

  best_mod <- tune_flexsurvreg(
    formula = Surv(time, status) ~ age + celltype + karno,
    data = df,
    times = c(60, 180, 300),
    param_grid = grid,
    metrics = c("cindex", "ibs"),
    folds = 2,
    seed = 2025,
    refit_best = TRUE
  )

  expect_s3_class(best_mod, "mlsurv_model")
  expect_identical(best_mod$learner, "flexsurvreg")
  expect_identical(attr(best_mod, "engine"), "survalis")
  expect_true(!is.null(best_mod$model))
})
test_that("fit_flexsurvreg() reproduces flexsurv::flexsurvreg() for every distribution", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  d <- survival::veteran
  f <- survival::Surv(time, status) ~ age + celltype + karno
  tm <- c(25, 50, 100, 200, 400)
  ref_dist <- c(weibull = "weibull", exponential = "exp", lognormal = "lnorm", loglogistic = "llogis",
                gompertz = "gompertz", gengamma = "gengamma")
  for (dist in names(ref_dist)) {
    m <- fit_flexsurvreg(f, d, dist = dist)
    ref <- flexsurv::flexsurvreg(f, data = d, dist = ref_dist[[dist]])
    expect_equal(m$model$loglik, ref$loglik, tolerance = 1e-5, info = dist)
    S_ref <- do.call(rbind, lapply(predict(ref, newdata = d, type = "survival", times = tm)$.pred,
                                   function(x) x$.pred_survival))
    expect_equal(unname(as.matrix(predict_flexsurvreg(m, d, tm))), S_ref, tolerance = 5e-4, info = dist)
  }
})
