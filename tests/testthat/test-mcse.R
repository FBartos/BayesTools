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

test_that("chain statistics agree with their definitions", {
  set.seed(2)
  x <- cbind(a = c(stats::arima.sim(list(ar = .8), 2000)), b = 1, c = stats::rnorm(2000), d = c(NA, stats::rnorm(1999)))
  chain <- rep(1:2, each = 1000)
  result <- bt_chain_stats(x, chain)
  expect_identical(result$parameter, colnames(x))
  expect_true(all(is.na(result[c(2, 4), -1])))
  expect_true(is.na(bt_chain_stats(cbind(1:6), rep(1:2, 3))$ESS))
  # The effective size of a first-order autoregression is n (1 - r) / (1 + r).
  expect_equal(result$ESS[c(1, 3)], c(2000 / 9, 2000), tolerance = .25)
  expect_equal(result$MCMC_error, unname(apply(x, 2, stats::sd)) * result$MCMC_SD_error)
  expect_equal(result$R_hat[3], 1, tolerance = .01)
  shifted <- bt_chain_stats(x[, "c", drop = FALSE] + 3 * (chain == 2), chain)
  expect_gt(shifted$R_hat, 2)
  expect_identical(bt_chain_stats(cbind(as.numeric(chain)), chain)[c("ESS", "R_hat")], data.frame(ESS = 0, R_hat = Inf))
  expect_true(is.na(bt_chain_stats(x[, "c", drop = FALSE])$R_hat))
  expect_error(bt_chain_stats(x, chain[-1]), class = "bt_samples_error")
  expect_error(bt_chain_stats(x, as.list(chain)), class = "bt_samples_error")
  expect_error(bt_chain_stats(x, replace(as.numeric(chain), 1, Inf)), class = "bt_samples_error")
  expect_error(bt_chain_stats(x, rep(1:2, c(500, 1500))), "same length")
})

test_that("chain statistics equal those of coda", {
  set.seed(1)
  chain <- rep(1:3, each = 200L)
  draws <- cbind(a = stats::rnorm(600L), b = cumsum(stats::rnorm(600L)), c = stats::rbinom(600L, 1L, .05))
  for (chains in list(1L, 1:3)) {
    use <- chain %in% chains
    series <- coda::mcmc.list(lapply(split.data.frame(draws[use, ], chain[use]), coda::mcmc))
    error <- summary(series)$statistics[, "Time-series SE"]
    r_hat <- if (length(chains) > 1L) coda::gelman.diag(series, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1L] else rep(NA_real_, 3L)
    # An indicator has no correction for the degrees of freedom.
    if (length(chains) > 1L) {
      parts <- matrix(draws[, "c"], 200L)
      r_hat[3L] <- sqrt(199 / 200 + 4 / 3 * stats::var(colMeans(parts)) / mean(apply(parts, 2L, stats::var)))
    }
    expect_equal(bt_chain_stats(draws[use, ], chain[use]),
                 data.frame(parameter = colnames(draws), MCMC_error = error, MCMC_SD_error = error / apply(draws[use, ], 2L, stats::sd),
                            ESS = coda::effectiveSize(series), R_hat = r_hat, row.names = NULL), tolerance = 1e-12)
  }
})
