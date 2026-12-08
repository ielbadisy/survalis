test_that("predict_aalen() validates inputs without mocking", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("survival")

  df  <- survival::veteran
  mod <- fit_aalen(survival::Surv(time, status) ~ trt + karno + age, data = df, max.time = 600)

  expect_error(predict_aalen(list(model = mod$model), newdata = df, times = 1:5))

  bad <- mod
  bad$learner <- "coxph"

  expect_error(predict_aalen(bad, newdata = df, times = 1:5))

  bad_new <- subset(df, select = -age)
  
  expect_error(predict_aalen(mod, newdata = bad_new, times = c(50, 100)))

  expect_error(suppressWarnings(predict_aalen(mod, newdata = df[1:5, ], times = c("a", "b"))))
})

test_that("aalen S(t) does not depend on the other requested times", {
  r <- with(survival::rotterdam, data.frame(time = dtime / 365.25, status = death, age, size, grade,
                                            lnodes = log1p(nodes), lpgr = log1p(pgr), ler = log1p(er)))
  m <- fit(Surv(time, status) ~ age + size + grade + lnodes + lpgr + ler, r, model = "aalen")
  a <- predict(m, r[1:20, ], times = c(2, 5, 8))
  b <- predict(m, r[1:20, ], times = 8)
  expect_equal(unclass(a)[, 3], unclass(b)[, 1], tolerance = 1e-10, ignore_attr = TRUE)
  # S(t) = min over model jump times s <= t of exp(-x'B(s))
  mm <- m$model; tt <- stats::delete.response(mm$terms)
  X <- stats::model.matrix(tt, stats::model.frame(tt, r[1:20, ], xlev = mm$xlevels))
  raw <- exp(-sweep(sweep(X, 2, mm$center), 2, mm$scale, "/") %*% t(mm$cum[mm$time <= 8, , drop = FALSE]))
  expect_equal(unclass(b)[, 1], apply(raw, 1, min), tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("fit_aalen() reproduces timereg::aalen() without ties and survival::aareg() with ties", {
  skip_on_cran()
  skip_if_not_installed("timereg")
  Surv <- survival::Surv
  raw <- function(m, nd) {
    mm <- m$model; tt <- stats::delete.response(mm$terms)
    X <- stats::model.matrix(tt, stats::model.frame(tt, nd, xlev = mm$xlevels))
    exp(-sweep(sweep(X, 2, mm$center), 2, mm$scale, "/") %*% t(mm$cum))
  }
  # timereg::aalen() breaks tied event times at random, so compare on untied times; numeric
  # covariates standardized as fit_aalen() does internally
  set.seed(1)
  d <- transform(survival::veteran, time = time + sample(137) / 1e3)
  ds <- transform(d, karno = (karno - mean(karno)) / sd(karno), age = (age - mean(age)) / sd(age))
  f <- Surv(time, status) ~ trt + karno + age + celltype
  m <- fit_aalen(f, d)
  ref <- timereg::aalen(f, ds, n.sim = 0, silent = 1)
  S_ref <- timereg::predict.aalen(ref, newdata = ds, times = m$model$time, se = FALSE, uniform = FALSE)$S0
  expect_equal(unname(raw(m, d)), unname(S_ref), tolerance = 1e-10)
  # tied times: cumulative coefficients equal survival::aareg (rescaled to the raw units)
  f2 <- Surv(time, status) ~ trt + karno + age
  m2 <- fit_aalen(f2, survival::veteran)
  a <- survival::aareg(f2, survival::veteran, nmin = 1)
  keep <- !duplicated(a$times, fromLast = TRUE) & a$nrisk >= 10
  Ba <- apply(a$coefficient, 2, cumsum)[keep, -1]
  Bm <- m2$model$cum[match(a$times[keep], m2$model$time), -1]
  expect_equal(unname(sweep(Ba, 2, m2$model$scale[-1], "*")), unname(Bm), tolerance = 1e-10)
})
