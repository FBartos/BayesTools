smooth_data <- function(n = 60L) {
  set.seed(1)
  data.frame(x = stats::rexp(n), z = stats::rnorm(n), f = factor(rep_len(c("a", "b", "c"), n)))
}

test_that("s() is a linear part and a sample of normal coefficients that has the penalty of mgcv", {
  skip_if_not_installed("mgcv")
  d <- smooth_data()
  new <- data.frame(x = c(.3, 1, 2 * max(d$x)), z = c(-1, 0, 3))
  for (formula in list(~ s(x), ~ s(x, k = 5, bs = "cr"), ~ s(log(x), bs = "bs"), ~ s(x, z, k = 12), ~ s(x, bs = "ps"))) for (parsing in c("declared", "R")) {
    design <- bt_design(formula, d, scale = FALSE, formula_parsing = parsing)
    call <- formula[[2L]]
    expect_identical(unique(design$terms), c("intercept", paste0(c("linear(", "smooth("), deparse1(call), ")")))
    X <- design$matrix[, -1L]
    linear <- startsWith(design$terms[-1L], "linear")
    # the same functions in the coordinates of mgcv
    reference <- mgcv::smoothCon(eval(call, list(s = mgcv::s)), d, absorb.cons = TRUE)[[1L]]
    map <- qr.solve(reference$X, X)
    expect_lt(max(abs(reference$X %*% map - X)), 1e-8)
    expect_lt(max(abs(mgcv::PredictMat(reference, new) %*% map - bt_design_at(design, new)[, -1L])), 1e-7)
    penalty <- t(map) %*% reference$S[[1L]] %*% map
    expect_lt(max(abs(penalty - diag(1 * !linear))), 1e-6)
    # smooth(s(x)) has no straight line of its own, unlike the columns of mgcv
    line <- max(abs(crossprod(cbind(1, X[, linear]), X[, !linear])))
    if (parsing == "declared") expect_lt(line, 1e-8) else expect_gt(line, 1)
  }
})

test_that("both parts of a smooth can be written, standardized and reported", {
  skip_if_not_installed("mgcv")
  d <- smooth_data()
  expect_identical(bt_expand_smooths(y ~ z + (s(x, k = 5) + f) - 1), y ~ z + (linear(s(x, k = 5)) + smooth(s(x, k = 5)) + f) - 1)
  expect_identical(bt_expand_smooths(~ s + s:z), ~ s + s:z)
  expect_identical(unique(bt_design(~ x + smooth(s(x)), d)$terms), c("intercept", "x", "smooth(s(x))"))
  # a smooth that shrinks its straight line has no part without a penalty
  expect_identical(unique(bt_design(~ smooth(s(x, bs = "ts")), d)$terms), c("intercept", "smooth(s(x, bs = \"ts\"))"))
  for (parsing in c("declared", "R")) {
    design <- bt_design(~ s(x) + f, d, formula_parsing = parsing)
    raw <- bt_design(~ s(x) + f, d, scale = FALSE, formula_parsing = parsing)
    smooth <- design$terms == "smooth(s(x))"
    expect_equal(design$matrix[, smooth], raw$matrix[, smooth])
    expect_equal(stats::sd(design$matrix[, "mu_linear(s(x))"]), 1)
    original <- bt_original_design(design, d)
    expect_equal(unname(original$design$matrix %*% original$basis), unname(design$matrix))
  }
  axes <- bt_formula_axes(~ smooth(s(x, z, k = 12)), d)
  expect_identical(axes[[1L]][c("sources", "columns")], list(sources = c("x", "z"), columns = 9L))
})

test_that("unavailable smooths are refused with classed errors", {
  skip_if_not_installed("mgcv")
  d <- smooth_data()
  for (formula in list(~ s(x):f, ~ I(s(x)^2), ~ s(x, by = f), ~ s(x, sp = 1), ~ s(f), ~ s(x, k = z), ~ s(x, 5), ~ s(x, k = 100),
                       ~ s(x, bs = "ts"), ~ s(x, bs = "ad"), ~ s(x, bs = "none"), ~ smooth(x), ~ linear(s(x), z), ~ s())) {
    expect_error(suppressWarnings(bt_design(formula, d)), class = "BayesTools_design_error")
  }
  expect_error(bt_design(~ 1 + smooth(s(x)), d, random = TRUE), "random-effect", class = "BayesTools_design_error")
})

test_that("the curved part is orthogonal to the straight line under frequency weights", {
  skip_if_not_installed("mgcv")
  d <- data.frame(x = c(1, 2, 4, 5, 7, 8, 11, 12, 13, 20))
  weights <- c(30, 2, 5, 1, 8, 0, 3, 12, 2, 40)
  design <- bt_design(~ s(x, k = 5), d, scale = FALSE, weights = weights)
  linear <- design$terms != "smooth(s(x, k = 5))"
  X <- design$matrix
  expect_lt(max(abs(crossprod(X[, linear], weights * X[, !linear]))), 1e-8)
  expect_gt(max(abs(crossprod(X[, linear], X[, !linear]))), .1)
  expect_equal(bt_design_at(design, d[3:4, , drop = FALSE]), X[3:4, ], ignore_attr = TRUE)
})
