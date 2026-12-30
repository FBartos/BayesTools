# Extracted from test-density-ratio.R:45

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "BayesTools", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
bt_draws_height <- function(x, at) exp(bt_draws_log_density(x, at))

# test -------------------------------------------------------------------------
set.seed(5)
draws <- abs(stats::rnorm(1e5, 0, 0.4))
half  <- prior("normal", list(0, 1), list(0, Inf))
expect_equal(bt_density_ratio(draws, 0, half), 2.5, tolerance = 0.03)
expect_equal(bt_density_ratio(draws, 0, function(x) 2 * stats::dnorm(x) * (x >= 0)), bt_density_ratio(draws, 0, half), tolerance = 1e-3)
expect_equal(bt_density_ratio(draws, 0.05, half), exp(-0.05^2 / 2 * (1 / 0.16 - 1)) * 2.5, tolerance = 0.03)
draws <- stats::runif(1e5)
for (at in c(0, 0.02, 0.5, 1)) expect_equal(bt_density_ratio(draws, at, prior("uniform", list(0, 1))), 1, tolerance = 0.03)
parts <- bt_mixture(list(prior("uniform", list(-2, -1)), prior("uniform", list(1, 2))))
draws <- c(-1, 1) * (1 + stats::runif(1e5))
for (at in c(-2, -1.9, -1, 1, 1.5, 2)) expect_equal(bt_density_ratio(draws, at, parts), 1, tolerance = 0.03)
expect_error(bt_density_ratio(draws, 1, parts, "normal"), "bound", class = "bt_ordinate_error")
gap <- bt_mixture(list(prior("uniform", list(-1, -.01), weight = 3), prior("uniform", list(.01, 1))))
