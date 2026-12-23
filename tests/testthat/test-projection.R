test_that("a level comparison resolves its own population before evaluating the prior", {
  m <- bt_model("model { y ~ dnorm(a + b, 4) }", list(y = 0),
    list(a = prior("normal", list(0, .5)), b = prior("normal", list(0, .25))),
    nulls = list(a = prior("point", list(0)), b = prior("point", list(0))))
  diff <- c(a = 0, b = -2)
  expect_equal(bt_linear_law(m, diff)$sd, .5)
  level <- bt_linear_law(m, c(a = 1, b = -1))
  expect_equal(level$probability, rep(1 / 3, 3))
  expect_equal(sort(level$sd), sort(c(.5, .25, sqrt(.25 + .0625))))
  fit <- bt_fit(m, chains = 2L, sample = 500L, adapt = 500L, burnin = 250L, seed = 41L)
  result <- bt_test(fit, diff, "=")
  expect_identical(result$event, unname(fit$events[, "b"]))
  draws <- -2 * as.matrix(fit$population)[result$event, "b"]
  expect_equal(result$log_bf, -log(bt_density_ratio(draws, 0, prior("normal", list(0, .5)))))
  expect_error(bt_test(fit, diff, "=", conditional = FALSE), class = "BayesTools_linear_target_unavailable")
  expect_error(bt_project(fit, rbind(c(a=1,b=0),c(a=0,b=1)), conditional=TRUE), class="bt_invalid_model")
  expect_error(fit$source <- "changed")
})

test_that("newdata uses the same realized basis and explicit coefficient identities", {
  d <- data.frame(x = c(1,2,3))
  design <- bt_design(~x, d)
  p <- prior("normal", list(0, 1))
  model <- bt_regression(design, "for(i in 1:N){y[i] ~ dnorm(eta[i],4)}",
    list(y = c(0,1,1)), list(mu_intercept = p, mu_x = p))
  fit <- bt_fit(model, chains = 2L, sample = 200L, burnin = 100L, adapt = 500L, seed = 1L)
  values <- as.matrix(fit$population)
  X <- data.frame(x = c(4, 1))
  observed <- bt_formula_at(fit, X, values[, 2:1])
  expected <- values[, 1L] + outer(values[, 2L], c(2, -1))
  expect_lt(max(abs(observed - expected)), 1e-5)
  expect_error(bt_formula_at(fit, X, values[, 1L, drop = FALSE]), class = "bt_invalid_model")
  restored <- unserialize(serialize(fit, NULL))
  extended <- bt_refit(restored, 20L, 50L)
  expect_equal(as.matrix(extended$population), as.matrix(bt_refit(fit, 20L, 50L)$population))
  expect_false(identical(extended$source, fit$source))
  expect_equal(nrow(values), 400L)
})
