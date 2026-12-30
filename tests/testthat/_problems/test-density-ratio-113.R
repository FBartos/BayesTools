# Extracted from test-density-ratio.R:113

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "BayesTools", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
bt_draws_height <- function(x, at) exp(bt_draws_log_density(x, at))

# test -------------------------------------------------------------------------
total <- prior("uniform", list(.2, .5))
share <- prior("beta", list(1, 1))
half  <- prior("uniform", list(.2, .6))
for (shares in list(list(share), list(half), list(share, half), list(share, share, half))) {
    top <- .5 * prod(vapply(shares, function(law) law$upper, 0))
    out <- lapply(top * c(.5, 1.001, 1.5), function(at) bt_r2_probability(total, at, shares))
    expect_gt(out[[1L]]$density, 0)
    for (one in out[-1L]) expect_equal(unlist(one[c("density", "below", "above")], use.names = FALSE), c(0, 1, 0))
    # The search finds the end.
    draws <- top * stats::ppoints(500)
    law   <- function(at) bt_r2_probability(total, at, shares)$density
    ends  <- .density_interval(law, .9 * top, .3 * top)
    expect_equal(ends, c(-Inf, top), tolerance = 1e-4)
  }
