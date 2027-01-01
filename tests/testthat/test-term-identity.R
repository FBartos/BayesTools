test_that("group coding and gate identity are structural properties", {
  d <- bt_design(~ g, data.frame(g = factor(c("a", "b", "b"))))
  priors <- list(mu_intercept = prior("point", list(0)),
                 mu_g = prior_factor("point", list(.2), contrast = "treatment"))
  expect_error(bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
                             list(y = rep(.1, 3)), priors), class = "BayesTools_contrast_prior")
  slab <- prior("normal", list(0, 1))
  zero <- prior("point", list(0))
  model <- bt_model("model{ y ~ dnorm(a + b, 4) }", list(y = 0), list(a = slab, b = slab),
                    nulls = list(a = zero, b = zero))
  law <- bt_linear_law(model, c(a = 1, b = 2), event = "a")
  expect_equal(sort(law$sd), c(1, sqrt(5)))
  expect_equal(law$probability, c(.5, .5))
  # One of several named groups, of which one is not in the contrast
  half <- function(...) { law <- bt_linear_law(model, ...); as.vector(tapply(law$probability, round(law$sd, 8), sum)) }
  expect_equal(half(c(a = 1, b = 2), event = c("a", "b")), half(c(a = 1, b = 2)))
  expect_equal(half(c(a = 1), event = c("a", "b")), c(1, 2) / 3)
  expect_equal(half(c(a = 1), event = "b"), c(.5, .5))
  expect_error(bt_linear_law(model, c(a = 1), event = c("a", "other")), "Unknown inclusion event", class = "bt_error")
  # An interaction that needs its main effect adds no state without this effect.
  design <- bt_design(~ x * z, data.frame(x = c(-1, 1, -1, 1), z = c(-1, -1, 1, 1)), scale = FALSE)
  ids <- design$ids
  strong <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }", list(y = 1:4), stats::setNames(rep(list(slab), 4), ids),
                          stats::setNames(list(zero, zero), ids[c(2, 4)]), gate_prior = bt_gate_prior(c(x = .5, "x:z" = .5), weight = function(open) {
                            ifelse(open[, "x:z"] & !open[, "x"], -Inf, 0)
                          }))
  law <- bt_linear_law(strong, stats::setNames(1, ids[2]), event = c("x", "x:z"))
  expect_equal(law$sd, rep(1, length(law$sd)))
  # A constant without a gate is no condition, and a continuous term is in every model.
  model <- bt_model("model{ y ~ dnorm(a + b + k, 4) }", list(y = 0), list(a = slab, b = slab, k = prior("point", list(.3))), nulls = list(a = zero))
  expect_equal(bt_linear_law(model, c(a = 1, k = 1), event = c("a", "k")), bt_linear_law(model, c(a = 1, k = 1)))
  expect_equal(half(c(a = 1), event = "k"), c(.5, .5))
  expect_equal(half(c(a = 1), event = c("a", "b")), c(.5, .5))
})


test_that("the design averages nuisance contrasts before resolving gate dependencies", {
  d <- data.frame(g = factor(letters[1:5]), x = 1:5)
  for (coding in c("meandif", "orthonormal")) {
    plan <- bt_design(~x*g, d, contrast = coding)
    X <- bt_design_at(plan, d, average = "g")
    columns <- plan$columns[, "g"] != 0
    expect_true(all(X[, columns] == 0))
    expect_equal(unname(X[, !columns]), unname(plan$matrix[, !columns]))
    expect_error(bt_design_at(plan, d, average = "x"), class = "BayesTools_design_error")
  }
})

test_that("linear support respects negative scales, atoms and separated slabs", {
  interval <- function(a,b) prior("normal", list(0, 1), list(a, b))
  model <- function(null) bt_model("model{ y ~ dnorm(x,1) }", list(y = 0),
                                   list(x = interval(.1,.4)), nulls = list(x = null))
  m <- model(prior("point", list(0)))
  expect_equal(bt_continuous_support(m, c(x = -2)), c(-.8,-.2))
  d <- model(interval(-.5, -.1))
  expect_error(bt_continuous_support(d, c(x = 1)), "disconnected")
  expect_equal(bt_continuous_support(d, c(x = 1), conditional = TRUE), c(.1,.4))
  expect_equal(bt_continuous_support(d, c(x = 1), at = .1), c(.1,.4))
  expect_equal(bt_continuous_support(d, c(x = 1), at = -.3), c(-.5,-.1))
  expect_error(bt_continuous_support(d, c(x = 1), at = 0), "outside")
  # A rounded bound contains its point.
  short <- bt_model("model{ y ~ dnorm(x,1) }", list(y = 0), list(x = prior("uniform", list(0, .3))))
  expect_identical(bt_continuous_support(short, c(x = 3), at = .9), c(0, .9))
  expect_identical(bt_continuous_support(short, c(x = -3), at = -.9), c(-.9, 0))
})
