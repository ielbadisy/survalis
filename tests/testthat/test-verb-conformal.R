# Coverage of conformal() checked against simulated true event times
gen <- function(n) {
  x1 <- runif(n); x2 <- rbinom(n, 1, .5)
  T <- rweibull(n, 1.5, 100 * exp(-1.2 * x1 + .5 * x2 + .8 * x1^2)); C <- rexp(n, 1 / 150)
  data.frame(x1, x2, T, C, time = pmin(T, C), status = as.integer(T <= C))
}
FO <- Surv(time, status) ~ x1 + x2
set.seed(11); TR <- gen(800); TE <- gen(4000)
SM <- TR[1:150, ]

test_that("csd calibrates the survival curve (S(T) about uniform)", {
  skip_on_cran()
  cs <- conformal(FO, TR, "fastgbm", "csd", seed = 1)
  P <- predict(cs, TE, times = seq(1, 400, 1))
  expect_s3_class(P, "survmat")
  M <- as.matrix(P)
  expect_true(all(M >= 0 & M <= 1) && all(diff(t(M)) <= 1e-12))
  st <- survalis:::.surv_at(M, attr(P, "times"), TE$T)
  for (r in c(.25, .5, .75)) expect_lt(abs(mean(st <= r) - r), 0.05)
  expect_true(all(as.matrix(predict(cs, TE, times = c(0, 50)))[, 1] == 1))
})

test_that("csd shift equals the Monte Carlo KM sampling of Qi et al.", {
  skip_on_cran()
  set.seed(3); d <- gen(200)
  cs <- conformal(FO, d, "coxph", "csd", levels = c(.25, .5, .75), seed = 2)
  set.seed(2); s <- survalis:::.split_idx(nrow(d), .5); ca <- d[s$ca, ]
  S <- as.matrix(predict(cs$fit, ca, times = cs$grid))
  km <- survival::survfit(Surv(time, status) ~ 1, ca); R <- 1000; m <- nrow(ca)
  draw <- function(cj) {
    u <- runif(R) * summary(km, times = cj, extend = TRUE)$surv
    vapply(u, function(v) { j <- which(km$surv <= v)[1]; if (is.na(j)) Inf else km$time[j] }, 0)
  }
  set.seed(5)
  tt <- t(vapply(seq_len(m), function(j) if (ca$status[j] == 1) rep(ca$time[j], R) else draw(ca$time[j]),
                 numeric(R)))
  mc <- vapply(seq_along(cs$rho), function(k) {
    sc <- sort(as.vector(survalis:::.surv_inv(S, cs$grid, cs$rho[k], extrap = TRUE) - tt))
    sc[ceiling(length(sc) * min(1, ceiling(cs$rho[k] * (m + 1)) / m))]
  }, 0)
  expect_equal(cs$eta, mc, tolerance = 0.05)
})

test_that("cdr lower bound covers at 1 - alpha and stays below c0", {
  skip_on_cran()
  for (cens in c("marginal", "covariates")) {
    cd <- conformal(FO, TR, "fastgbm", "cdr", ctime = "C", cens = cens, seed = 1)
    L <- predict(cd, TE)$lower
    expect_gt(mean(TE$T >= L), 0.87)
    expect_true(all(L <= cd$c0))
  }
  fixed <- conformal(FO, TR, "coxph", "cdr", ctime = "C", c0 = 100, seed = 1)
  expect_equal(fixed$c0, 100)
})

test_that("bootstrap interval covers at about 1 - alpha", {
  skip_on_cran()
  b <- predict(conformal(FO, TR, "coxph", "bootstrap", alpha = 0.1, seed = 1), TE)
  expect_true(all(b$lower <= b$upper))
  expect_gt(mean(TE$T >= b$lower & TE$T <= b$upper), 0.86)
  cv <- predict(conformal(FO, TR, "coxph", "bootstrap", cens = "covariates", seed = 1), TE)
  expect_gt(mean(TE$T >= cv$lower & TE$T <= cv$upper), 0.86)
})

test_that("venn isotonic step matches the reference Venn-Abers fit", {
  s <- c(0.99, 0.4, 0.12, 0.07, 0.24, 0.79, 0.34, 0.97); z <- c(0, 1, 0, 1, 1, 0, 1, 1)
  w <- c(1.33, 1.92, 1.34, 1.46, 2.55, 1.19, 1.91, 1.17); st <- c(0.12, 0.35, 0.8)
  # p0, p1 from the max-min formula on the augmented calibration set (tied scores pooled)
  pw <- matrix(c(0.33953488372093021, 0.62551781275890639, 0.66992014196983141,
                 0.68837209302325586, 0.79121789560894773, 0.77639751552795033), 3)
  p1 <- matrix(c(1 / 3, 4 / 7, 4 / 7, 2 / 3, 5 / 7, 5 / 7), 3)
  expect_equal(survalis:::.ivap(s, z, w, st, c(1.5, 2, 1.2)), pw, tolerance = 1e-12)
  expect_equal(survalis:::.ivap(s, z, rep(1, 8), st, rep(1, 3)), p1, tolerance = 1e-12)
})

test_that("venn fit with tied scores does not depend on the row order", {
  s <- c(.2, .2, .2, .5, .5, .9); z <- c(1, 0, 0, 1, 0, 1); w <- c(1, 2, 1, 3, 1, 1); st <- c(.2, .5, .6)
  P <- survalis:::.ivap(s, z, w, st, c(1, 2, 1)); i <- c(3, 1, 2, 5, 4, 6)
  expect_equal(survalis:::.ivap(s[i], z[i], w[i], st, c(1, 2, 1)), P, tolerance = 1e-12)
  expect_equal(P[1, ], c(1 / 5, 2 / 5), tolerance = 1e-12)  # the test point joins the tied group
})

test_that("venn gives ordered probabilities close to the true S(tau)", {
  skip_on_cran()
  tau <- 60
  St <- with(TE, mean(exp(-(tau / (100 * exp(-1.2 * x1 + .5 * x2 + .8 * x1^2)))^1.5)))
  for (a in list(list(ctime = "C", cens = "marginal"), list(ctime = "C", cens = "covariates"),
                 list(ctime = NULL, cens = "marginal"), list(ctime = NULL, cens = "covariates"))) {
    va <- conformal(FO, TR, "fastgbm", "venn", tau = tau, ctime = a$ctime, cens = a$cens, seed = 1)
    P <- predict(va, TE)
    expect_named(P, c("p0", "p1", "p")); expect_equal(nrow(P), nrow(TE))
    expect_true(all(0 <= P$p0 & P$p0 <= P$p & P$p <= P$p1 & P$p1 <= 1))
    expect_lt(abs(mean(P$p) - St), 0.05)
  }
  expect_identical(predict(conformal(FO, SM, "coxph", "venn", tau = tau, seed = 3), TE[1:20, ]),
                   predict(conformal(FO, SM, "coxph", "venn", tau = tau, seed = 3), TE[1:20, ]))
})

test_that("conformal() input errors and print", {
  expect_error(conformal(FO, SM, "coxph", "cdr"), "ctime")
  expect_error(conformal(FO, SM, "coxph", alpha = 1), "alpha")
  expect_output(print(conformal(FO, SM, "coxph", "cdr", ctime = "C", c0 = 100, seed = 1)), "c0 = 100")
  expect_error(conformal(FO, SM, "coxph", "venn"), "tau")
  expect_error(conformal(FO, SM, "coxph", "venn", tau = 60, ctime = "nope"), "ctime")
  va <- conformal(FO, SM, "coxph", "venn", tau = 60, seed = 1)
  expect_output(print(va), "tau = 60")
  expect_error(plot(va, TE), "predict")
})

test_that("plot() draws every conformal method", {
  te <- TE[1:300, ]
  cs <- conformal(FO, SM, "coxph", "csd", seed = 1)
  expect_s3_class(plot(cs, te), "ggplot")
  expect_s3_class(plot(cs, te, type = "calibration"), "ggplot")
  expect_error(plot(cs, te[, c("x1", "x2")], type = "calibration"), "outcome")
  bt <- plot(conformal(FO, SM, "coxph", "bootstrap", seed = 1), te)
  expect_match(bt$labels$subtitle, "IPCW")
  cd <- conformal(FO, SM, "coxph", "cdr", ctime = "C", c0 = 100, seed = 1)
  expect_s3_class(plot(cd, te[, c("x1", "x2")]), "ggplot")
})
