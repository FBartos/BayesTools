skip_if_not_test_profile("unit")

test_that("a level contrast cancels the shared intercept before resolving the event", {
  x <- cbind(a = c(1, 0, 0, 1), b = c(0, 3, 0, 2),
             ga = c(2, 1, 1, 2), gb = c(1, 2, 1, 2))
  s <- bt_samples(bt_population(x, 1L), colnames(x))
  a <- quantity_source("a", gate = list(id = "ga", domain = 1:2, open = 2L))
  b <- quantity_source("b", gate = list(id = "gb", domain = 1:2, open = 2L))
  first <- quantity_linear(list(a, b), c(1, 1))
  second <- quantity_linear(list(a, b), c(1, -1))
  contrast <- quantity_linear(list(first, second), c(1, -1))
  level <- quantity_evaluate(first, s)
  expect_identical(level$included, c(TRUE, TRUE, FALSE, TRUE))
  sub <- bt_samples(s, c("b", "gb"))
  diff <- quantity_evaluate(contrast, sub)
  expect_equal(diff$values, c(0, 6, 0, 4))
  expect_identical(diff$included, c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(diff$rows, bt_sample_info(s))
  both <- quantity_linear(list(a, b), c(1, 1), event = "all")
  expect_identical(quantity_evaluate(both, s)$included, c(FALSE, FALSE, FALSE, TRUE))
  constant <- quantity_linear(list(first, first), c(1, -1), offset = 2)
  exact <- quantity_evaluate(constant, sub)
  expect_identical(exact$values, rep(2, 4))
  expect_true(all(exact$atom))
  expect_true(all(is.na(exact$included)))
})

test_that("predictor basis acts on contributions before the intercept shift", {
  x <- cbind(a = c(5, 5), b = c(3, -1), m = c(2, -3))
  s <- bt_samples(bt_population(x, "fit"), colnames(x))
  terms <- list(a = quantity_source("a"), b = quantity_source("b", "m"))
  basis <- rbind(a = c(b = -10/4, a = 1), b = c(b = 1/4, a = 0))
  plans <- quantity_basis(terms, basis)
  expect_error(quantity_evaluate(plans$a, s), class = "BayesTools_quantity_unavailable")
  intercept <- quantity_evaluate(plans$a, s, units = "applied")
  slope <- quantity_evaluate(plans$b, s, units = "applied")
  expect_equal(intercept$values, c(-10, -2.5))
  expect_equal(slope$values, c(1.5, .75))
  for (value in c(-3, 10, 21)) {
    expected <- x[, "a"] + x[, "m"]*x[, "b"]*(value-10)/4
    expect_equal(intercept$values + slope$values*value, expected)
  }
  expect_error(quantity_evaluate(terms$b, slope), class = "BayesTools_quantity_invalid")
  expect_error(quantity_evaluate(terms$b, bt_samples(s, "b"), "applied"),
               class = "BayesTools_quantity_unavailable")
  expect_equal(quantity_evaluate(terms$b, bt_samples(s, "b"))$values, x[, "b"])
})

test_that("a shifted term keeps its own gate while other terms determine atoms", {
  x <- cbind(z = c(0, 0, 1, 1), interaction = c(0, 1, 0, 1),
             m = rep(2, 4), main = c(0, 0, 1, 1))
  atom <- x == 0
  atom[, "m"] <- FALSE
  s <- bt_samples(bt_population(x, "fit", atom = atom), colnames(x))
  terms <- list(z = quantity_source("z", "m", "main"), interaction = quantity_source("interaction"))
  plan <- quantity_basis(terms, rbind(z = c(z = 1, interaction = -2)), joint = "continuous")$z
  result <- quantity_evaluate(plan, s, "applied")
  expect_equal(result$values, c(0, -2, 2, 0))
  expect_identical(result$included, c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(result$atom, c(TRUE, FALSE, FALSE, FALSE))
  expect_true(all(result$defined))
  # A numeric cancellation on row four does not certify a point mass.
  plain <- quantity_evaluate(quantity_basis(terms, rbind(z = c(z = 1, interaction = -2)))$z, s, "applied")
  expect_true(is.na(plain$atom[4]))
})

test_that("unknown events, undefined draws and point membership remain distinct", {
  x <- cbind(x = c(0, NA, 1), y = c(0, 2, 3), m = c(2, 3, 4))
  atom <- cbind(x = c(TRUE, NA, TRUE), y = c(FALSE, TRUE, TRUE), m = rep(FALSE, 3))
  included <- cbind(x = c(TRUE, FALSE, NA), y = c(NA, NA, FALSE), m = rep(NA, 3))
  pop <- bt_population(x, 1L, atom = atom, defined = !is.na(x), included = included)
  s <- bt_samples(pop, colnames(x))
  result <- quantity_evaluate(quantity_source("x", "m"), s, "applied")
  expect_equal(result$values, c(0, NA, 4))
  expect_identical(result$defined, c(TRUE, FALSE, TRUE))
  expect_identical(result$atom, c(TRUE, NA, FALSE))
  expect_identical(result$included, c(TRUE, FALSE, NA))
  sum <- quantity_linear(c("x", "y"), c(y = 3, x = 1))
  expect_identical(quantity_evaluate(sum, s)$included, c(TRUE, NA, NA))
  expect_equal(quantity_evaluate(sum, s)$values, c(0, NA, 10))
  exact <- quantity_linear(c("x", "x", "y"), c(1, -1, 1))
  expect_true(all(quantity_evaluate(exact, s)$defined))
  expect_identical(quantity_evaluate(exact, s)$atom, atom[, "y"])
})

test_that("joint resampling preserves stochastic products and ordered maps", {
  x <- cbind(x = c(-1, 2), m = c(2, .5))
  atom <- cbind(x = c(TRUE, FALSE), m = c(TRUE, TRUE))
  s <- bt_samples(bt_population(x, 2, atom = atom), colnames(x), n = 30, seed = 12)
  plan <- quantity_source("x", "m")
  mapped <- quantity_transform(plan, "exp")
  result <- quantity_evaluate(mapped, s, "applied")
  truth <- as.matrix(s)[, "x"] * as.matrix(s)[, "m"]
  expect_equal(result$values, exp(truth))
  expect_equal(result$log_abs_jacobian, truth)
  expect_identical(result$atom, bt_sample_masks(s)$atom[, "x"])
  inverse <- quantity_evaluate(quantity_transform(mapped, "log"), s, "applied")
  expect_equal(inverse$values, truth)
  expect_equal(inverse$log_abs_jacobian, rep(0, 30))
  expect_error(quantity_linear(list(mapped), 1), class = "BayesTools_quantity_invalid")
  expect_error(quantity_evaluate(quantity_transform(plan, "log"), s),
               class = "BayesTools_quantity_numeric")
})

test_that("unsupported or ambiguous declarations never silently change target", {
  x <- cbind(beta = c(1, 2), m = c(0, 2), bad = c(0, 2))
  s <- bt_samples(bt_population(x, 1), colnames(x))
  expect_error(quantity_evaluate(quantity_source("beta", gate = "bad"), s),
               class = "BayesTools_quantity_invalid")
  expect_error(quantity_evaluate(quantity_source("beta", "m", modifier_law = "gated"), s, "applied"),
               class = "BayesTools_quantity_unavailable")
  expect_error(quantity_evaluate(quantity_source("beta", "m", modifier_law = "nonzero"), s, "applied"),
               class = "BayesTools_quantity_invalid")
  expect_error(quantity_evaluate(quantity_source("beta", .Machine$double.xmax), s, "applied"),
               class = "BayesTools_quantity_numeric")
  expect_error(quantity_linear(list(quantity_source("beta"), quantity_source("beta", 2)), c(1, 1)),
               class = "BayesTools_quantity_invalid")
  expect_error(quantity_linear("beta", NaN), class = "BayesTools_quantity_invalid")
  expect_error(quantity_basis(c("beta", "m"), rbind(beta = c(beta = 1, wrong = 0))),
               class = "BayesTools_quantity_invalid")
  plan <- quantity_source("beta")
  plan$expression$offset <- 4
  expect_error(quantity_evaluate(plan, s), class = "BayesTools_quantity_invalid")
})

test_that("a composite basis retains the applied unit requirement", {
  x <- cbind(a = c(1, 2), b = c(3, 5))
  p <- bt_samples(bt_population(x, 1L), colnames(x))
  terms <- list(a = quantity_source("a"), b = quantity_source("b", 2))
  basis <- rbind(a = c(a = 1, b = -1), b = c(a = 0, b = 1))
  plan <- quantity_linear(quantity_basis(terms, basis), c(1, -1))
  expect_error(quantity_evaluate(plan, p), class = "BayesTools_quantity_unavailable")
  expect_equal(quantity_evaluate(plan, p, "applied")$values, c(-11, -18))
  expect_error(quantity_evaluate(quantity_transform(quantity_source("b", 300), "exp"),
                                 p, "applied"), class = "BayesTools_quantity_numeric")
})

test_that("a nonzero law is checked on the joint defined rows in either term order", {
  x <- cbind(a = c(2, 3, 4), m = c(0, 2, 3), b = c(NA, 1, 1), g = c(1, 1, 2))
  s <- bt_samples(bt_population(x, 1, defined = !is.na(x)), colnames(x))
  a <- quantity_source("a", "m", modifier_law = "nonzero")
  b <- quantity_source("b")
  event <- list(gate = list(id = "g", domain = 1:2, open = 1))
  for (terms in list(list(a, b), list(b, a))) {
    plan <- quantity_linear(terms, c(1, 1), event = event)
    result <- quantity_evaluate(plan, s, "applied")
    expect_identical(result$defined, c(FALSE, TRUE, TRUE))
    expect_identical(result$included, c(TRUE, TRUE, FALSE))
    expect_equal(result$values, c(NA, 7, 13))
    expect_equal(result$log_abs_jacobian, c(NA, 0, 0))
    expect_identical(result$rows, bt_sample_info(s))
    expect_equal(quantity_evaluate(plan, s)$values, c(NA, 4, 5))
  }
  # Cancellation removes the missing term. The zero multiplier is now relevant.
  cancel <- quantity_linear(list(a, b, b), c(1, 1, -1))
  expect_error(quantity_evaluate(cancel, s, "applied"), "nonzero",
               class = "BayesTools_quantity_invalid")
  # A second applied multiplier can also make the joint result undefined.
  plan <- quantity_linear(list(a, quantity_source("g", "b")), c(1, 1))
  expect_equal(quantity_evaluate(plan, s, "applied")$values, c(NA, 7, 14))
  expect_equal(quantity_evaluate(plan, s)$values, c(3, 4, 6))
})

test_that("numeric checks and output maps run only on jointly defined draws", {
  x <- cbind(a = c(Inf, .Machine$double.xmax, 2), b = c(NA, NA, 3), m = c(2, 2, 2))
  source <- bt_population(x, 1, defined = !is.na(x), positive_infinite = "a")
  s <- bt_samples(source, colnames(x))
  for (plan in list(quantity_linear(c("a", "b"), c(2, 1)),
                    quantity_linear(list(quantity_source("a", "m"), quantity_source("b")), c(1, 1)))) {
    result <- quantity_evaluate(quantity_transform(plan, "log"), s, "applied")
    expect_equal(result$values, c(NA, NA, log(7)))
    expect_equal(result$log_abs_jacobian, c(NA, NA, -log(7)))
    expect_identical(result$defined, c(FALSE, FALSE, TRUE))
    expect_true(all(is.na(result$atom[1:2])))
    # Both the infinity and the overflowing product must fail on defined rows.
    for (i in 1:2) {
      complete <- x[i, , drop = FALSE]
      complete[, "b"] <- 1
      one <- bt_samples(bt_population(complete, i, positive_infinite = "a"), colnames(x))
      expect_error(quantity_evaluate(plan, one, "applied"), class = "BayesTools_quantity_numeric")
    }
  }
  none <- bt_samples(source, colnames(x), rows = 1:2)
  absent <- quantity_evaluate(quantity_transform(quantity_source("b", 2), "log"), none, "applied")
  expect_identical(absent$values, rep(NA_real_, 2))
  expect_identical(absent$atom, rep(NA, 2))
  expect_identical(absent$defined, c(FALSE, FALSE))
  gated <- quantity_source("b", "m", modifier_law = "gated")
  expect_error(quantity_evaluate(gated, none, "applied"), class = "BayesTools_quantity_unavailable")
})

test_that("gates use declared states independently of coefficient values", {
  x <- cbind(beta = c(1, 0, 2, NA), g = c(1, 2, NA, 1), mix = c(4, 2, 1, 3))
  s <- bt_samples(bt_population(x, 1, defined = !is.na(x)), colnames(x))
  first <- quantity_source("beta", gate = list(id = "g", domain = 1:2, open = 1))
  result <- quantity_evaluate(first, s)
  expect_identical(result$included, c(TRUE, FALSE, NA, TRUE))
  expect_identical(result$defined, c(TRUE, TRUE, TRUE, FALSE))
  gate <- list(id = "mix", domain = 1:4, open = c(2, 4))
  subset <- quantity_source("beta", gate = gate)
  basis <- quantity_basis(list(beta = subset), rbind(beta = c(beta = 2)))
  expect_identical(quantity_evaluate(basis$beta, s)$included, c(TRUE, TRUE, FALSE, FALSE))
  event <- quantity_linear("beta", 1, event = list(gate = gate))
  expect_identical(quantity_evaluate(event, s)$included, c(TRUE, TRUE, FALSE, FALSE))
  # Even when the current sample lacks a branch, the declared domain stays fixed.
  unseen <- bt_samples(s, colnames(x), rows = 2:3)
  expect_identical(quantity_evaluate(subset, unseen)$included, c(TRUE, FALSE))
  for (bad in list(list(id = "g", open = 1), list(id = "g", domain = 1:2, open = 0),
                   list(id = "g", domain = c(1, 1), open = 1),
                   list(id = "g", domain = 1:2, open = c(1, 1)),
                   list(id = "g", domain = c(1, NA), open = 1),
                   list(id = "g", domain = c(1, 1.5), open = 1),
                   list(id = "g", domain = 1:2, open = integer()))) {
    expect_error(quantity_source("beta", gate = bad), class = "BayesTools_quantity_invalid")
  }
  invalid <- quantity_source("beta", gate = list(id = "mix", domain = c(1, 2, 4), open = 1))
  expect_error(quantity_evaluate(invalid, s), "mix", class = "BayesTools_quantity_invalid")
})
