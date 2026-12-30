# Extracted from test-density-ratio.R:34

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
expect_equal(bt_density_ratio(draws, 0, function(x) 2 * stats::dnorm(x) * (x >= 0)), bt_density_ratio(draws, 0, half))
