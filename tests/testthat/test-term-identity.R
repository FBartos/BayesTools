test_that("group coding and gate identity are structural properties", {
  d <- bt_design(~ g, data.frame(g = factor(c("a", "b", "b"))))
  priors <- list(mu_intercept = prior("point", list(0)),
                 mu_g = prior_factor("point", list(.2), contrast = "treatment"))
  expect_error(bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
                             list(y = rep(.1, 3)), priors), class = "bt_invalid_model")
  slab <- prior("normal", list(0, 1))
  zero <- prior("point", list(0))
  model <- bt_model("model{ y ~ dnorm(a + b, 4) }", list(y = 0), list(a = slab, b = slab),
                    nulls = list(a = zero, b = zero))
  law <- bt_linear_law(model, c(a = 1, b = 2), event = "a")
  expect_equal(sort(law$sd), c(1, sqrt(5)))
  expect_equal(law$probability, c(.5, .5))
})
