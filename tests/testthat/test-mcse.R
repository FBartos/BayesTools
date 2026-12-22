test_that("mean error keeps chronological order and independent chains separate", {
  x <- rep(c(-1, 1), each = 200)
  expect_gt(bt_mean_mcse(x), 5 * stats::sd(x) / sqrt(length(x)))
  expect_equal(bt_mean_mcse(rep(c(-1, 1), 200)), stats::sd(x) / sqrt(length(x)))
  chain <- rep(c("one", "two"), each = 200)
  expect_equal(bt_mean_mcse(x, chain), 1)
  expect_equal(bt_mean_mcse(x * 1e-200, chain) / 1e-200, 1)
  expect_equal(bt_mean_mcse(x, factor(chain, levels = c("one", "two", "three"))), 1)
  expect_equal(bt_mean_mcse(rep(4, 10)), 0)
  expect_true(is.na(bt_mean_mcse(1:4, c(1, 1, 1, 2))))
  expect_error(bt_mean_mcse(x, 1:4), class = "bt_samples_error")
  expect_error(bt_mean_mcse(c(0, NA)), class = "bt_samples_error")
  expect_error(bt_mean_mcse(1:2, c(1, Inf)), class = "bt_samples_error")
})

test_that("ragged chains and disagreeing ordinate estimates retain uncertainty", {
  sizes <- c(100, 300)
  x <- rep(c(0, 1), sizes)
  chain <- rep(1:2, sizes)
  expect_equal(bt_mean_mcse(x, chain), sqrt(.25 * .75))
  precision <- .ordinate_precision(x, chain, 1:2)
  expect_equal(unname(precision["relative"]), sqrt(.25 * .75) / .75)
  expect_lt(unname(precision["ess"]), 2)
})

test_that("a mean ESS cap keeps the contribution variance in its original units", {
  # Two chains with different means but identical batch means within each
  # chain. The between-chain variance of the mean is (.1 / 2)^2.
  x <- c(rep(c(0, 1, 0, 0, 0), 80), rep(c(0, .5, 0, 0, 0), 80))
  chain <- rep(1:2, each = 400)
  p <- .ordinate_precision(x, chain, 1:2)
  expect_equal(unname(p["relative"]), .05 / .15)
  expect_equal(unname(p["ess"]), stats::var(x) / .05^2)
  p12 <- .ordinate_precision(x * 12, chain, 1:2)
  expect_equal(p12[c("relative", "ess")], p[c("relative", "ess")])
  expect_equal(p12[c("batch_var", "between_var")], p[c("batch_var", "between_var")] * 12^2)
})
