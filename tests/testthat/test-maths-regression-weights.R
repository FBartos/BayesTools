test_that("a weighted Gaussian score retains the precision determinant", {
  skip_if_not_installed("rjags")
  y <- c(.1, -.4, .7)
  w <- c(2, 1, .75) # Omitting the normalizer shifts log density by log(1.5)/2.
  design <- bt_design(~ 1, data.frame(y = y))
  model <- bt_regression(design, character(), list(),
    list(intercept = prior("point", list(.2)), sigma = prior("point", list(.7))),
    gaussian = list(likelihood = bt_gaussian(design, y, weights = w)))
  fit <- bt_fit(model, chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 3L)
  expected <- sum(stats::dnorm(y, .2, .7 / sqrt(w), log = TRUE))
  expect_equal(bt_bridge(fit)$logml, expected, tolerance = 1e-12)
})

test_that("a shared gate selects rows even when both branches give zero", {
  skip_if_not_installed("rjags")
  zero <- prior("point", list(0))
  model <- bt_model("model { y ~ dnorm(a + b, 1) }", list(y = 0),
    list(a = zero, b = zero), groups = c("pair", "pair"),
    nulls = list(a = zero, b = zero))
  fit <- bt_fit(model, chains = 1L, sample = 100L, burnin = 10L, adapt = 0L, seed = 8L)
  open <- fit$execution$chains[[1L]][, model$gates[["pair"]]] == 1
  expect_true(any(open) && any(!open))
  contrast <- bt_project(fit, rbind(c(a = 1, b = -1)), conditional = TRUE)
  expect_identical(contrast$event, unname(open))
})
